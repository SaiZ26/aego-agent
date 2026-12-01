# agent/multi_agents/go_enrich/local_go_enrich.py
#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
本地 GO 富集分析（薄封装），调用 enrich_core 的可复用算法。

依据 multi_agents_md/gokegg.txt 与 highlight.txt：
  - 真实路径规则：注释沿本体(is_a+part_of)向上传播
  - 累积超几何检验 P(X>=k)
  - 多重校正：fdr / bonferroni / g_SCS(解析/经验)
  - 两阶段驱动术语过滤（highlight）

依赖：pandas, scipy, statsmodels, networkx
"""

import hashlib
import os
import pickle
import sys
from collections import defaultdict
from typing import List, Optional, Union

import pandas as pd

# 允许直接以脚本方式运行（python local_go_enrich.py）：把 agent/ 注入 sys.path，
# 使包级导入 from multi_agents.go_enrich.enrich_core 生效。作为包被导入时此插入无副作用。
_HERE = os.path.dirname(os.path.abspath(__file__))
_AGENT_DIR = os.path.abspath(os.path.join(_HERE, "..", ".."))
if _AGENT_DIR not in sys.path:
    sys.path.insert(0, _AGENT_DIR)

from go_enrich.enrich_core import (
    GODriverTermFilter,
    apply_true_path_rule,
    enrich,
)


# ---------------------------------------------------------------------------
# 路径常量
# ---------------------------------------------------------------------------
HERE = os.path.dirname(os.path.abspath(__file__))          # multi_agents/go_enrich/
ROOT = os.path.dirname(HERE)                                # main/
GO_DATABASE_DIR = os.path.join(ROOT, "go_database")
GO_GRAPH_PKL = os.path.join(ROOT, "go_graph", "go_graph.pkl")
GO_OBO_PATH = os.path.join(ROOT, "go_graph", "go-basic.obo")
CACHE_DIR = os.path.join(HERE, "cache")
DEFAULT_GENE_ID_CSV = None

# 真实路径规则传播的关系类型（GO 标准：is_a + part_of；regulates 家族不传播）
PROPAGATE_RELS = {"is_a", "part_of"}

SOURCE_TO_NS = {
    "GO:BP": "biological_process",
    "GO:MF": "molecular_function",
    "GO:CC": "cellular_component",
}


def get_gene_go_csv(species_id: str) -> str:
    """根据 species_id 返回 {species_id}_gene_go.csv 路径（go_database/ 下）。"""
    filename = f"{species_id}_gene_go.csv"
    filepath = os.path.join(GO_DATABASE_DIR, filename)
    if not os.path.exists(filepath):
        raise FileNotFoundError(
            f"物种 {species_id} 的 GO 注释背景文件不存在: {filepath}\n"
            f"请将文件放置到 {GO_DATABASE_DIR}/ 目录下，命名为 {filename}"
        )
    return filepath


# ---------------------------------------------------------------------------
# GO 图谱加载与本体父子图构造
# ---------------------------------------------------------------------------
def _load_go_graph():
    """加载 GO DAG（networkx DiGraph），优先 pickle 缓存。"""
    if os.path.exists(GO_GRAPH_PKL):
        with open(GO_GRAPH_PKL, "rb") as f:
            return pickle.load(f)
    import sys
    sys.path.insert(0, os.path.join(ROOT, "go_graph"))
    from build_go_graph import build_go_graph
    return build_go_graph(GO_OBO_PATH, use_cache=True)


def _build_alt_id_map(obo_path: str = GO_OBO_PATH, use_cache: bool = True) -> dict:
    """解析 go-basic.obo 的 alt_id 行，返回 {alt_id: {"namespace":..., "name":...}}。

    alt_id（被合并/弃用的旧 ID）在 obo 中不作为独立 [Term] 存在，故不在 go_graph.pkl 中。
    注释文件里可能仍用这些旧 ID；本映射用于为它们补全 namespace/name，使其 source 能归类到
    BP/MF/CC，而不是落到 "GO" 兜底。结果按 obo mtime 缓存到 CACHE_DIR。
    """
    cache_path = os.path.join(CACHE_DIR, "alt_id_map.pkl")
    if use_cache and os.path.exists(cache_path):
        try:
            if os.path.getmtime(cache_path) >= os.path.getmtime(obo_path):
                with open(cache_path, "rb") as f:
                    return pickle.load(f)
        except OSError:
            pass

    alt_map = {}
    cur = {"id": None, "namespace": "", "name": "", "alt_ids": []}

    def _flush():
        if cur.get("id"):
            for aid in cur["alt_ids"]:
                alt_map[aid] = {"namespace": cur["namespace"], "name": cur["name"]}

    in_term = False
    with open(obo_path, "r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if line == "[Term]":
                _flush()
                cur = {"id": None, "namespace": "", "name": "", "alt_ids": []}
                in_term = True
                continue
            if line.startswith("[") and line.endswith("]"):  # [Typedef] 等其它块
                _flush()
                cur = {"id": None, "namespace": "", "name": "", "alt_ids": []}
                in_term = False
                continue
            if not in_term:
                continue
            if line.startswith("id:") and cur["id"] is None:
                cur["id"] = line.split("id:", 1)[1].strip()
            elif line.startswith("namespace:"):
                cur["namespace"] = line.split("namespace:", 1)[1].strip()
            elif line.startswith("name:"):
                cur["name"] = line.split("name:", 1)[1].strip()
            elif line.startswith("alt_id:"):
                aid = line.split("alt_id:", 1)[1].strip()
                if aid:
                    cur["alt_ids"].append(aid)
    _flush()

    if use_cache:
        os.makedirs(CACHE_DIR, exist_ok=True)
        with open(cache_path, "wb") as f:
            pickle.dump(alt_map, f, protocol=pickle.HIGHEST_PROTOCOL)
    return alt_map


def _build_parent_children_maps(G, propagate_rels=PROPAGATE_RELS):
    """
    从 GO DAG 构造 term_to_parents / term_to_children，仅保留 propagate_rels 关系。
    DAG 边方向：child -> parent（rel_type 标注）。
    """
    term_to_parents = defaultdict(set)
    term_to_children = defaultdict(set)
    for child, parent, data in G.edges(data=True):
        if data.get("rel_type") in propagate_rels:
            term_to_parents[child].add(parent)
            term_to_children[parent].add(child)
    return dict(term_to_parents), dict(term_to_children)


def _detect_single_column_gene_id(gene_id_csv: str) -> bool:
    """检测 gene_id_csv 是否为单列基因ID列表（无表头）。"""
    with open(gene_id_csv, "r", encoding="utf-8") as f:
        first_line = f.readline().strip()
    if "," not in first_line and "ncbi_gene_id" not in first_line.lower():
        return True
    if "," not in first_line:
        return True
    return False


def _map_input_genes(input_genes, gene_go_gene_ids, gene_id_csv):
    """
    返回 (mapped_genes, all_known_genes_or_None)。
    mapped_genes 为已映射到 gene_go 中 gene_id 口径的集合。
    """
    if gene_id_csv is None:
        all_known = set(gene_go_gene_ids)
        mapped = {g for g in input_genes if g in all_known}
        return mapped, all_known

    if _detect_single_column_gene_id(gene_id_csv):
        gid_list = pd.read_csv(gene_id_csv, header=None, names=["gene_id"])
        gid_list["gene_id"] = gid_list["gene_id"].astype(str).str.strip()
        all_known = set(gid_list["gene_id"].unique())
        mapped = {g for g in input_genes if g in all_known}
        return mapped, all_known

    # 多列映射：任意 ID -> 主键（第一列）
    df = pd.read_csv(gene_id_csv)
    primary_col = df.columns[0]
    df[primary_col] = df[primary_col].astype(str).str.strip()
    other_cols = [c for c in df.columns if c != primary_col]
    for c in other_cols:
        df[c] = df[c].astype(str).str.strip()
    id_to_primary = {}
    for _, row in df.iterrows():
        pk = row[primary_col]
        id_to_primary[pk] = pk
        for c in other_cols:
            v = row[c]
            if v not in ("nan", "", "None"):
                id_to_primary[v] = pk
    mapped = {id_to_primary[g] for g in input_genes if g in id_to_primary}
    return mapped, None


def _propagate_with_cache(gene_to_terms, term_to_parents, gene_go_csv, use_cache):
    """真实路径规则传播，结果按背景文件+mtime+关系集缓存到 CACHE_DIR。"""
    if not use_cache:
        return apply_true_path_rule(gene_to_terms, term_to_parents)
    os.makedirs(CACHE_DIR, exist_ok=True)
    try:
        mtime = os.path.getmtime(gene_go_csv)
    except OSError:
        mtime = 0
    key_raw = f"{os.path.abspath(gene_go_csv)}|{mtime}|{sorted((t, sorted(ps)) for t, ps in term_to_parents.items())}"
    key = hashlib.md5(key_raw.encode("utf-8")).hexdigest()
    cache_path = os.path.join(CACHE_DIR, f"tp_{key}.pkl")
    if os.path.exists(cache_path):
        with open(cache_path, "rb") as f:
            return pickle.load(f)
    term_to_genes = apply_true_path_rule(gene_to_terms, term_to_parents)
    with open(cache_path, "wb") as f:
        pickle.dump(term_to_genes, f, protocol=pickle.HIGHEST_PROTOCOL)
    return term_to_genes


# ---------------------------------------------------------------------------
# 主入口
# ---------------------------------------------------------------------------
def local_go_enrichment(
    gene_list: List[Union[str, int]],
    gene_go_csv: str = None,
    gene_id_csv: str = DEFAULT_GENE_ID_CSV,
    sources: Optional[List[str]] = None,
    pval_threshold: float = 0.05,
    significance_threshold_method: str = "fdr",
    correction_method: str = "fdr_bh",
    highlight: bool = True,
    all_results: bool = False,
    # —— 新增 ——
    apply_true_path: bool = True,
    gscs_method: str = "analytical",
    gscs_num_simulations: int = 2000,
    gscs_seed: int = 0,
    use_cache: bool = True,
) -> pd.DataFrame:
    """
    本地 GO 富集分析（模拟 g:Profiler gost/profile）。

    参数说明见模块 docstring 与 spec。significance_threshold_method ∈
    {fdr, bonferroni, g_SCS}；g_SCS 时 gscs_method ∈ {analytical, empirical}。
    返回列：go_id, go_name, namespace, p_value, p_adjusted, term_size, query_size,
           intersection_size, enrichment_ratio, highlighted, intersections, significant。
    """
    # ---- 1. 加载 GO 注释 ----
    gene_go = pd.read_csv(gene_go_csv)
    gene_go.columns = ["go_id", "gene_id"]
    gene_go["gene_id"] = gene_go["gene_id"].astype(str).str.strip()
    gene_go = gene_go[(gene_go["gene_id"] != "") & (gene_go["gene_id"] != "nan")]
    print(f"[信息] GO 注释数据加载完成，有效行数: {len(gene_go)}")

    gene_go_gene_ids = set(gene_go["gene_id"].unique())

    # ---- 2. 输入基因映射 ----
    input_genes = [str(g).strip() for g in gene_list]
    mapped_genes, _ = _map_input_genes(input_genes, gene_go_gene_ids, gene_id_csv)
    if not mapped_genes:
        print("[错误] 没有任何基因成功映射，请检查输入基因 ID 格式。")
        return pd.DataFrame(columns=[
            "go_id", "go_name", "namespace", "p_value", "p_adjusted",
            "term_size", "query_size", "intersection_size",
            "enrichment_ratio", "highlighted", "intersections", "significant",
        ])

    background_genes = gene_go_gene_ids
    query_genes = mapped_genes & background_genes
    if not query_genes:
        print("[错误] 输入基因在 GO 注释背景中无匹配。")
        return pd.DataFrame(columns=[
            "go_id", "go_name", "namespace", "p_value", "p_adjusted",
            "term_size", "query_size", "intersection_size",
            "enrichment_ratio", "highlighted", "intersections", "significant",
        ])
    print(f"输入基因: {len(input_genes)}, 成功映射: {len(mapped_genes)}, "
          f"在背景中: {len(query_genes)}, 背景总数: {len(background_genes)}")

    # ---- 3. 加载 GO DAG，构造父子图（is_a + part_of）----
    G = None
    term_to_parents, term_to_children = {}, {}
    term_namespace = {}
    term_name = {}
    try:
        G = _load_go_graph()
        term_to_parents, term_to_children = _build_parent_children_maps(G)
        for nid, data in G.nodes(data=True):
            term_namespace[nid] = data.get("namespace", "")
            term_name[nid] = data.get("name", "")
        # alt_id 补全：注释中可能含已合并的 alt_id（不在图中），用 obo 的 alt_id->主term
        # 映射补全其 namespace/name，保证后续 source 可归类到 BP/MF/CC
        try:
            alt_map = _build_alt_id_map(use_cache=use_cache)
        except Exception as e:
            alt_map = {}
            print(f"[警告] 加载 alt_id 映射失败，部分残留 term 可能归类为 GO: {e}")
        for aid, info in alt_map.items():
            if aid not in term_namespace:
                term_namespace[aid] = info.get("namespace", "")
                term_name[aid] = info.get("name", "")
    except Exception as e:
        print(f"[警告] 无法加载 GO 图谱: {e}。namespace 过滤与 highlight 将不可用。")

    # ---- 4. 构造 gene_to_terms（全背景），真实路径传播 ----
    gene_to_terms = defaultdict(set)
    for go_id, gid in zip(gene_go["go_id"], gene_go["gene_id"]):
        gene_to_terms[gid].add(go_id)
    gene_to_terms = dict(gene_to_terms)

    if apply_true_path:
        term_to_genes = _propagate_with_cache(
            gene_to_terms, term_to_parents, gene_go_csv, use_cache)
    else:
        # 关闭传播：term -> 直接注释基因
        term_to_genes = defaultdict(set)
        for gid, terms in gene_to_terms.items():
            for t in terms:
                term_to_genes[t].add(gid)
        term_to_genes = dict(term_to_genes)

    # ---- 5. namespace 过滤 ----
    if sources and G is not None:
        allowed_ns = {SOURCE_TO_NS[s] for s in sources if s in SOURCE_TO_NS}
        if allowed_ns:
            term_to_genes = {
                t: g for t, g in term_to_genes.items()
                if term_namespace.get(t, "") == "" or term_namespace.get(t, "") in allowed_ns
            }

    # ---- 6. 富集（超几何 + 多重校正）----
    method = significance_threshold_method
    if isinstance(correction_method, str) and correction_method.strip().lower() not in ("", "fdr_bh"):
        method = correction_method.strip().lower()  # 向后兼容旧参数

    df = enrich(
        query_genes=query_genes,
        background_genes=background_genes,
        term_to_genes=term_to_genes,
        correction_method=method,
        pval_threshold=pval_threshold,
        all_results=True,  # highlight 需要全部结果以标注
        gscs_method=gscs_method,
        gscs_num_simulations=gscs_num_simulations,
        gscs_seed=gscs_seed,
        scs_alpha_cache_dir=CACHE_DIR if use_cache else None,
    )
    if df.empty:
        # 不提前 return：让下面的 rename/元信息/highlight/列选择照常执行，
        # 保证即便无交集也返回带完整列契约（go_id 等）的空 DataFrame。
        print("[信息] 没有任何 GO term 有交集。")

    # ---- 7. 整理 GO 元信息列 ----
    df = df.rename(columns={"term": "go_id"})
    df["go_name"] = df["go_id"].map(lambda t: term_name.get(t, ""))
    df["namespace"] = df["go_id"].map(lambda t: term_namespace.get(t, ""))

    # ---- 8. 两阶段 highlight ----
    df["highlighted"] = False
    if highlight and G is not None:
        sig_terms = set(df.loc[df["significant"], "go_id"].tolist())
        if sig_terms:
            filt = GODriverTermFilter(term_to_parents, term_to_children)
            term_pvalues = dict(zip(
                df.loc[df["significant"], "go_id"],
                df.loc[df["significant"], "p_adjusted"],
            ))
            results = filt.run(
                significant_terms=sig_terms,
                term_pvalues=term_pvalues,
                term_genes=term_to_genes,
                query_genes=query_genes,
                all_genes=background_genes,
                alpha=pval_threshold,
            )
            drivers = set(filt.get_all_driver_terms(results))
            df["highlighted"] = df["go_id"].isin(drivers)

    # ---- 9. 过滤 + 排序 ----
    if not all_results:
        df = df[df["significant"]].copy()
    if not df.empty:
        # 平局按 go_id 裁决, 保证输出行序跨进程可复现 (set 迭代序不确定)
        df = df.sort_values(["p_adjusted", "go_id"], kind="mergesort").reset_index(drop=True)

    # ---- 10. 输出列顺序 ----
    col_order = [
        "go_id", "go_name", "namespace", "p_value", "p_adjusted",
        "term_size", "query_size", "intersection_size",
        "enrichment_ratio", "highlighted", "intersections", "significant",
    ]
    df = df[[c for c in col_order if c in df.columns]]
    return df


if __name__ == "__main__":
    import sys

    species = sys.argv[1] if len(sys.argv) > 1 else "4565"
    if species == "4565":
        go_csv = os.path.join(ROOT, "species", "gokegg", "cache", "4565_gene_go_from_gokegg.csv")
        sample = pd.read_csv(go_csv)
        sample.columns = ["go_id", "gene_id"]
        sample["gene_id"] = sample["gene_id"].astype(str).str.strip()
        sample_genes = sample["gene_id"].drop_duplicates().sample(100, random_state=42).tolist()
        print("=" * 60)
        print("本地 GO 富集分析测试 - 小麦 (4565)")
        print("=" * 60)
        result = local_go_enrichment(
            gene_list=sample_genes, gene_go_csv=go_csv,
            pval_threshold=0.05, highlight=True, all_results=False)
        if not result.empty:
            print(f"\n显著 GO term 数: {len(result)}")
            print(f"其中 highlighted(driver) 数: {int(result['highlighted'].sum())}")
            print(result.head(20).to_string(index=False))
        else:
            print("无显著结果。")
    else:
        print("用法: python local_go_enrich.py [4565]")
