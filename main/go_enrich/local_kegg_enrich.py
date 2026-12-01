# agent/multi_agents/go_enrich/local_kegg_enrich.py
#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
本地 KEGG 富集分析（薄封装），调用 enrich_core。
KEGG 通路无本体层级 → 不做真实路径规则、不做 highlight。
依赖：pandas, scipy, statsmodels
"""

import os
from typing import List, Optional, Union

import pandas as pd

from go_enrich.enrich_core import enrich

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
CACHE_DIR = os.path.join(HERE, "cache")


def prepare_kegg_pathway_csv(go_kegg_csv: str, output_path: str) -> str:
    """
    从 species/go-kegg/{species_id}.csv 提取 KEGG pathway 映射，
    生成 (pathway_id, gene_id) 两列 CSV（按 ',' 拆 kegg_pathway，取 protein 列）。
    保留以兼容旧调用方；推荐使用 gokegg_adapter.to_kegg_pathway_csv 产物。
    """
    df = pd.read_csv(go_kegg_csv, low_memory=False)
    records = []
    for _, row in df.iterrows():
        protein = str(row.get("protein", "")).strip()
        pathway_str = str(row.get("kegg_pathway", "")).strip()
        if not protein or protein == "nan" or not pathway_str or pathway_str == "nan":
            continue
        for pw in pathway_str.split(","):
            pw = pw.strip()
            if pw:
                records.append({"pathway_id": pw, "gene_id": protein})
    pd.DataFrame(records).to_csv(output_path, index=False)
    return output_path


def local_kegg_enrichment(
    gene_list: List[Union[str, int]],
    kegg_pathway_csv: str,
    pval_threshold: float = 0.05,
    significance_threshold_method: str = "fdr",
    correction_method: str = "fdr_bh",
    all_results: bool = False,
    # —— 新增 ——
    gscs_method: str = "analytical",
    gscs_num_simulations: int = 2000,
    gscs_seed: int = 0,
    use_cache: bool = True,
) -> pd.DataFrame:
    """
    本地 KEGG 富集分析。significance_threshold_method ∈ {fdr, bonferroni, g_SCS}。
    返回列：pathway_id, p_value, p_adjusted, term_size, query_size, intersection_size,
           enrichment_ratio, intersections, significant。
    """
    pathway_df = pd.read_csv(kegg_pathway_csv)
    pathway_df.columns = ["pathway_id", "gene_id"]
    pathway_df["gene_id"] = pathway_df["gene_id"].astype(str).str.strip()
    pathway_df = pathway_df[(pathway_df["gene_id"] != "") & (pathway_df["gene_id"] != "nan")]

    input_genes = {str(g).strip() for g in gene_list}
    background_genes = set(pathway_df["gene_id"].unique())
    query_genes = input_genes & background_genes
    if not query_genes:
        print("[KEGG] 输入基因在背景中无匹配")
        return pd.DataFrame(columns=[
            "pathway_id", "p_value", "p_adjusted", "term_size", "query_size",
            "intersection_size", "enrichment_ratio", "intersections", "significant",
        ])

    # pathway -> 直接注释基因（无本体，不做传播）
    term_to_genes = defaultdict_set_from_df(pathway_df)

    method = significance_threshold_method
    if isinstance(correction_method, str) and correction_method.strip().lower() not in ("", "fdr_bh"):
        method = correction_method.strip().lower()

    df = enrich(
        query_genes=query_genes,
        background_genes=background_genes,
        term_to_genes=term_to_genes,
        correction_method=method,
        pval_threshold=pval_threshold,
        all_results=all_results,
        gscs_method=gscs_method,
        gscs_num_simulations=gscs_num_simulations,
        gscs_seed=gscs_seed,
        scs_alpha_cache_dir=CACHE_DIR if use_cache else None,
    )
    df = df.rename(columns={"term": "pathway_id"})
    col_order = ["pathway_id", "p_value", "p_adjusted", "term_size", "query_size",
                 "intersection_size", "enrichment_ratio", "intersections", "significant"]
    df = df[[c for c in col_order if c in df.columns]]
    return df


def defaultdict_set_from_df(df):
    from collections import defaultdict
    m = defaultdict(set)
    for term, gid in zip(df["pathway_id"], df["gene_id"]):
        m[term].add(gid)
    return dict(m)
