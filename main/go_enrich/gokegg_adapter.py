#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
gokegg 适配器（双 schema 感知）
================================
把 species/gokegg 下的宽表展开为本地富集分析所需的 2 列长表：

- local_go_enrichment  需要：[go_id, gene_id]
- local_kegg_enrichment 需要：[pathway_id, gene_id]

支持两种 schema（自动探测）：
  1) 聚合/NCBI 宽表：gene_id, go_terms, kegg_pathway （GO/KEGG 以 ';' 拼接）
  2) 分参考基因组宽表：protein_id, gene_id, GO, KEGG, KEGG_Pathway
     （GO 以 ',' 拼接且字段已加引号；通路用 KEGG_Pathway 列，以 ',' 拼接）

并提供多文件合并版（to_*_csv_multi）：把「分基因组 + NCBI」两份 gokegg 展开后
concat 成一张长表，供混合命名空间（部分基因走分基因组、部分走 NCBI 兜底）的富集使用。

第 3 个位置参数 cache_key（旧调用方传的是 species_id，作为缓存文件名前缀）保持兼容。
"""

import os
from typing import List, Optional

import pandas as pd


def _split_terms(value, sep: str = ";") -> List[str]:
    s = "" if pd.isna(value) else str(value).strip()
    if not s or s == "nan":
        return []
    return [t.strip() for t in s.split(sep) if t.strip()]


def _detect_schema(df: pd.DataFrame):
    """返回 (go_col, go_sep, kegg_col, kegg_sep)；列不存在则为 None。"""
    cols = {str(c).strip() for c in df.columns}
    if "GO" in cols:
        go_col, go_sep = "GO", ","
    elif "go_terms" in cols:
        go_col, go_sep = "go_terms", ";"
    else:
        go_col, go_sep = None, ";"
    if "KEGG_Pathway" in cols:
        kegg_col, kegg_sep = "KEGG_Pathway", ","
    elif "kegg_pathway" in cols:
        kegg_col, kegg_sep = "kegg_pathway", ";"
    else:
        kegg_col, kegg_sep = None, ";"
    return go_col, go_sep, kegg_col, kegg_sep


def _read_gokegg(gokegg_csv: str) -> pd.DataFrame:
    df = pd.read_csv(gokegg_csv, low_memory=False, encoding='utf-8-sig')
    df.columns = [str(c).strip() for c in df.columns]
    return df


def explode_gokegg_to_gene_go(gokegg_csv: str) -> pd.DataFrame:
    """gene_id,GO/go_terms → [go_id, gene_id] 长表（自动探测列名与分隔符）。"""
    df = _read_gokegg(gokegg_csv)
    go_col, go_sep, _, _ = _detect_schema(df)
    records = []
    if go_col:
        for _, row in df.iterrows():
            gene = str(row.get("gene_id", "")).strip()
            if not gene or gene == "nan":
                continue
            for go in _split_terms(row.get(go_col), go_sep):
                records.append({"go_id": go, "gene_id": gene})
    return pd.DataFrame(records, columns=["go_id", "gene_id"])


def explode_gokegg_to_kegg(gokegg_csv: str) -> pd.DataFrame:
    """gene_id,KEGG_Pathway/kegg_pathway → [pathway_id, gene_id] 长表。"""
    df = _read_gokegg(gokegg_csv)
    _, _, kegg_col, kegg_sep = _detect_schema(df)
    records = []
    if kegg_col:
        for _, row in df.iterrows():
            gene = str(row.get("gene_id", "")).strip()
            if not gene or gene == "nan":
                continue
            for pw in _split_terms(row.get(kegg_col), kegg_sep):
                records.append({"pathway_id": pw, "gene_id": gene})
    return pd.DataFrame(records, columns=["pathway_id", "gene_id"])


def _cache_is_fresh(cache_path: str, source_path: str) -> bool:
    """缓存存在且 mtime 不早于源 gokegg 文件时返回 True（可直接复用）。"""
    return (os.path.exists(cache_path)
            and os.path.exists(source_path)
            and os.path.getmtime(cache_path) >= os.path.getmtime(source_path))


def _resolve_key(cache_key: Optional[str], gokegg_csv: str) -> str:
    if cache_key:
        return cache_key
    return os.path.splitext(os.path.basename(gokegg_csv))[0]


def to_gene_go_csv(gokegg_csv: str, out_dir: str, cache_key: Optional[str] = None) -> str:
    """展开单个 gokegg 文件的 GO 注释为 2 列 CSV 并落盘，返回路径。

    cache_key 作为缓存文件名前缀（旧调用方传 species_id，等价于缓存键）。
    """
    os.makedirs(out_dir, exist_ok=True)
    key = _resolve_key(cache_key, gokegg_csv)
    out_path = os.path.join(out_dir, f"{key}_gene_go_from_gokegg.csv")
    if _cache_is_fresh(out_path, gokegg_csv):
        return out_path
    df = explode_gokegg_to_gene_go(gokegg_csv)
    df.to_csv(out_path, index=False)
    return out_path


def to_kegg_pathway_csv(gokegg_csv: str, out_dir: str, cache_key: Optional[str] = None) -> str:
    """展开单个 gokegg 文件的 KEGG 通路为 2 列 CSV 并落盘，返回路径。"""
    os.makedirs(out_dir, exist_ok=True)
    key = _resolve_key(cache_key, gokegg_csv)
    out_path = os.path.join(out_dir, f"{key}_kegg_from_gokegg.csv")
    if _cache_is_fresh(out_path, gokegg_csv):
        return out_path
    df = explode_gokegg_to_kegg(gokegg_csv)
    df.to_csv(out_path, index=False)
    return out_path


def to_gene_go_csv_multi(gokegg_csv_list: List[str], out_dir: str, cache_key: str) -> str:
    """多个 gokegg 文件（如 分基因组 + NCBI）展开后 concat 为一张 GO 长表并缓存。"""
    os.makedirs(out_dir, exist_ok=True)
    out_path = os.path.join(out_dir, f"{cache_key}_gene_go_from_gokegg.csv")
    sources = [p for p in gokegg_csv_list if p and os.path.exists(p)]
    newest = max((os.path.getmtime(p) for p in sources), default=0)
    if sources and os.path.exists(out_path) and os.path.getmtime(out_path) >= newest:
        return out_path
    frames = [f for f in (explode_gokegg_to_gene_go(p) for p in sources) if not f.empty]
    if not frames:
        pd.DataFrame(columns=["go_id", "gene_id"]).to_csv(out_path, index=False)
    else:
        pd.concat(frames, ignore_index=True).to_csv(out_path, index=False)
    return out_path


def to_kegg_pathway_csv_multi(gokegg_csv_list: List[str], out_dir: str, cache_key: str) -> str:
    """多个 gokegg 文件展开后 concat 为一张 KEGG 长表并缓存。"""
    os.makedirs(out_dir, exist_ok=True)
    out_path = os.path.join(out_dir, f"{cache_key}_kegg_from_gokegg.csv")
    sources = [p for p in gokegg_csv_list if p and os.path.exists(p)]
    newest = max((os.path.getmtime(p) for p in sources), default=0)
    if sources and os.path.exists(out_path) and os.path.getmtime(out_path) >= newest:
        return out_path
    frames = [f for f in (explode_gokegg_to_kegg(p) for p in sources) if not f.empty]
    if not frames:
        pd.DataFrame(columns=["pathway_id", "gene_id"]).to_csv(out_path, index=False)
    else:
        pd.concat(frames, ignore_index=True).to_csv(out_path, index=False)
    return out_path
