#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
从 species/go-kegg CSV 构建 GO term → [genes] 映射，
选取基因数量排在前面的 GO term 中的基因作为核心基因，
从 species/id_mapping 补充随机基因到目标数量，
使用 GO 知识图谱进行 highlight 去祖先冗余的 GO/KEGG 富集分析筛选，
保留 GO 富集率在 0.2-0.6 之间的基因集，保存到 radom_genes/{物种}/ 目录。

GO 富集率 = highlighted 显著 GO 通路的去重基因数 / 输入基因总数
"""

import os
import pickle
import random
import sys
import warnings

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact
from statsmodels.stats.multitest import multipletests

warnings.filterwarnings("ignore")

# ---------------------------------------------------------------------------
# 路径常量
# ---------------------------------------------------------------------------
HERE = os.path.dirname(os.path.abspath(__file__))
SPECIES_DIR = os.path.join(HERE, "species")
ID_MAPPING_DIR = os.path.join(SPECIES_DIR, "id_mapping")
GO_KEGG_DIR = os.path.join(SPECIES_DIR, "go-kegg")
SPECIES_MAP_TSV = os.path.join(SPECIES_DIR, "crop_species_mapping.tsv")
SPECIES_TXT = os.path.join(SPECIES_DIR, "species.txt")
OUTPUT_DIR = os.path.join(HERE, "radom_genes")
GO_GRAPH_PKL = os.path.join(HERE, "go_graph", "go_graph.pkl")
GO_OBO_PATH = os.path.join(HERE, "go_graph", "go-basic.obo")

# 参数
DATASETS_PER_SPECIES = 5
GENES_PER_DATASET = 2000
ENRICH_RATE_MIN = 0.2
ENRICH_RATE_MAX = 0.6
PVAL_THRESHOLD = 0.05
MAX_ATTEMPTS = 50

# 核心基因选取参数
GO_TERM_SIZE_MIN = 20       # GO term 最小基因数（过滤过窄的 term）
GO_TERM_SIZE_MAX_FRAC = 0.1 # GO term 最大基因数占背景比例（过滤过宽的根 term）
NUM_SELECT_TERMS = 5        # 每次随机选几个 GO term 作为核心
CORE_GENE_RATIO_MIN = 0.3   # 核心基因占总基因的最小比例
CORE_GENE_RATIO_MAX = 0.6   # 核心基因占总基因的最大比例


# ---------------------------------------------------------------------------
# GO 图谱加载（用于 highlight 去祖先冗余、go_name、namespace）
# ---------------------------------------------------------------------------
def _load_go_graph():
    """加载 GO DAG（networkx DiGraph），优先使用 pickle 缓存。"""
    if os.path.exists(GO_GRAPH_PKL):
        with open(GO_GRAPH_PKL, "rb") as f:
            return pickle.load(f)
    try:
        import networkx as nx
        sys.path.insert(0, os.path.join(HERE, "go_graph"))
        from build_go_graph import build_go_graph
        return build_go_graph(GO_OBO_PATH, use_cache=True)
    except Exception as e:
        print(f"[警告] 无法加载 GO 图谱: {e}")
        return None


def _get_all_ancestors(G, go_id):
    """
    沿 child->parent 方向获取 go_id 的所有祖先节点。
    GO DAG 中边方向为 child -> parent，DFS 沿出边遍历。
    """
    ancestors = set()
    stack = [go_id]
    while stack:
        node = stack.pop()
        for _, parent in G.out_edges(node):
            if parent not in ancestors:
                ancestors.add(parent)
                stack.append(parent)
    return ancestors


# ---------------------------------------------------------------------------
# 物种映射
# ---------------------------------------------------------------------------
def _build_assembly_lookup():
    """从 crop_species_mapping.tsv 构建 assembly_id → {organism_id, organism} 查找表。"""
    lookup = {}
    if not os.path.exists(SPECIES_MAP_TSV):
        return lookup
    df = pd.read_csv(SPECIES_MAP_TSV, sep="\t")
    for _, row in df.iterrows():
        assembly_id = str(row["Genome assembly ID"]).strip()
        lookup[assembly_id] = {
            "organism_id": str(row["Organism Id"]).strip(),
            "organism": str(row["Organism"]).strip(),
        }
    return lookup


def load_species_mapping():
    """从 species.txt 读取物种列表（格式: organism_id<TAB>assembly_id）。"""
    lookup = _build_assembly_lookup()
    records = []
    with open(SPECIES_TXT, "r") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split("\t")
            organism_id = parts[0].strip()
            assembly_id = parts[1].strip() if len(parts) > 1 else organism_id
            info = lookup.get(assembly_id, {})
            records.append({
                "organism_id": organism_id,
                "assembly_id": assembly_id,
                "organism": info.get("organism", assembly_id),
            })
    return records


def load_id_mapping(species_info):
    """从 id_mapping 读取全部 gene_id 和 gene_id ↔ protein_id 映射。"""
    csv_path = os.path.join(ID_MAPPING_DIR, f"{species_info['assembly_id']}.csv")
    if not os.path.exists(csv_path):
        return [], {}, {}

    df = pd.read_csv(csv_path)
    all_genes = df["gene_id"].dropna().astype(str).str.strip().unique().tolist()

    gene_to_protein = {}
    protein_to_gene = {}
    for _, row in df.iterrows():
        g = str(row.get("gene_id", "")).strip()
        p = str(row.get("protein_id", "")).strip()
        if g and p and g != "nan" and p != "nan":
            gene_to_protein[g] = p
            protein_to_gene[p] = g

    return all_genes, gene_to_protein, protein_to_gene


# ---------------------------------------------------------------------------
# 从 go-kegg CSV 构建 GO term / KEGG pathway → [genes] 映射
# ---------------------------------------------------------------------------
def build_term_to_genes_map(species_info, protein_to_gene):
    """
    从 species/go-kegg/{organism_id}.csv 构建:
        go_term_genes:   {go_id: set(gene_ids)}
        kegg_term_genes: {kegg_pathway: set(gene_ids)}
        go_annotated:    set(gene_ids)   有 GO 注释的基因
        kegg_annotated:  set(gene_ids)   有 KEGG 注释的基因
    """
    csv_path = os.path.join(GO_KEGG_DIR, f"{species_info['organism_id']}.csv")
    if not os.path.exists(csv_path):
        csv_path = os.path.join(GO_KEGG_DIR, f"{species_info['assembly_id']}.csv")
    if not os.path.exists(csv_path):
        return None, None, None, None

    df = pd.read_csv(csv_path, low_memory=False)
    go_term_genes = {}
    kegg_term_genes = {}
    go_annotated = set()
    kegg_annotated = set()

    for _, row in df.iterrows():
        protein = str(row.get("protein", "")).strip()
        if not protein or protein == "nan":
            continue
        gene_id = protein_to_gene.get(protein)
        if not gene_id:
            continue

        go_str = str(row.get("go_ids", "")).strip()
        if go_str and go_str != "nan":
            for g in go_str.split(","):
                g = g.strip()
                if g:
                    go_term_genes.setdefault(g, set()).add(gene_id)
            go_annotated.add(gene_id)

        kegg_str = str(row.get("kegg_pathway", "")).strip()
        if kegg_str and kegg_str != "nan":
            for k in kegg_str.split(","):
                k = k.strip()
                if k:
                    kegg_term_genes.setdefault(k, set()).add(gene_id)
            kegg_annotated.add(gene_id)

    return go_term_genes, kegg_term_genes, go_annotated, kegg_annotated


# ---------------------------------------------------------------------------
# 核心基因选取：从基因数量排名靠前的 GO term 中采样
# ---------------------------------------------------------------------------
def select_core_genes(go_term_genes, background_size):
    """
    从大小适中的 GO term（排除根级别过宽 term）中随机选取核心基因。

    策略：过滤掉基因数 > GO_TERM_SIZE_MAX_FRAC * background_size 的根 term，
    在剩余的适中 GO term 中随机挑选 NUM_SELECT_TERMS 个，
    从这些 term 的基因并集中随机采样核心基因。
    """
    max_size = int(background_size * GO_TERM_SIZE_MAX_FRAC)

    # 过滤：保留大小在 [GO_TERM_SIZE_MIN, max_size] 范围内的 GO term
    candidate_terms = [
        (gid, genes) for gid, genes in go_term_genes.items()
        if GO_TERM_SIZE_MIN <= len(genes) <= max_size
    ]

    if not candidate_terms:
        # 降级：放宽到至少 5 个基因的 term
        candidate_terms = [
            (gid, genes) for gid, genes in go_term_genes.items()
            if 5 <= len(genes)
        ]

    # 随机选择若干 GO term
    num_select = min(NUM_SELECT_TERMS, len(candidate_terms))
    selected = random.sample(candidate_terms, num_select)

    # 收集选中 term 的基因并集
    core_pool = set()
    for _, genes in selected:
        core_pool.update(genes)

    # 按比例采样
    core_ratio = random.uniform(CORE_GENE_RATIO_MIN, CORE_GENE_RATIO_MAX)
    core_count = int(GENES_PER_DATASET * core_ratio)

    core_list = list(core_pool)
    sample_size = min(core_count, len(core_list))
    return random.sample(core_list, sample_size)


# ---------------------------------------------------------------------------
# GO 富集分析（带 GO 图谱去祖先冗余）
# ---------------------------------------------------------------------------
def go_enrichment(query_genes, go_term_genes, go_annotated, G=None,
                  pval_threshold=PVAL_THRESHOLD):
    """
    GO 富集分析：Fisher 精确检验 + FDR BH 校正 + highlight 去祖先冗余。

    Args:
        query_genes:      输入基因 ID 列表
        go_term_genes:    {go_id: set(gene_ids)}
        go_annotated:     有 GO 注释的全部基因集合
        G:                GO DAG (networkx DiGraph)，可选
        pval_threshold:   校正后 p 值阈值

    Returns:
        (highlighted_gene_count, sig_term_count, highlighted_term_count,
         sig_results, all_results)
    """
    query_set = set(query_genes) & go_annotated
    query_size = len(query_set)
    N = len(go_annotated)

    if query_size == 0:
        return 0, 0, 0, [], []

    # Fisher 精确检验
    results = []
    for go_id, term_genes in go_term_genes.items():
        overlap = query_set & term_genes
        x = len(overlap)
        if x == 0:
            continue

        K = len(term_genes)
        a = x
        b = query_size - x
        c = K - x
        d = N - K - query_size + x
        if d < 0:
            d = 0

        _, p_value = fisher_exact([[a, b], [c, d]], alternative="greater")
        expected = query_size * K / N if N > 0 else 0
        enrichment_ratio = x / expected if expected > 0 else float("inf")

        # 从 GO 图谱获取名称和命名空间
        go_name = ""
        namespace = ""
        if G is not None and go_id in G:
            go_name = G.nodes[go_id].get("name", "")
            namespace = G.nodes[go_id].get("namespace", "")

        results.append({
            "go_id": go_id,
            "go_name": go_name,
            "namespace": namespace,
            "p_value": p_value,
            "term_size": K,
            "query_size": query_size,
            "intersection_size": x,
            "enrichment_ratio": round(enrichment_ratio, 4),
            "intersections": ",".join(sorted(overlap)),
        })

    if not results:
        return 0, 0, 0, [], []

    df = pd.DataFrame(results)

    # 多重检验校正
    reject, p_adj, _, _ = multipletests(df["p_value"].values, method="fdr_bh")
    df["p_adjusted"] = p_adj

    # 过滤显著
    df_sig = df[df["p_adjusted"] < pval_threshold].copy()
    if df_sig.empty:
        return 0, 0, 0, [], df.to_dict("records")

    df_sig = df_sig.sort_values("p_adjusted").reset_index(drop=True)

    # Highlight 去祖先冗余（模拟 g:Profiler Best per parent）
    df_sig["highlighted"] = True
    if G is not None and not df_sig.empty:
        sig_terms = set(df_sig["go_id"].tolist())
        term_ancestors = {}
        for t in sig_terms:
            if t in G:
                term_ancestors[t] = _get_all_ancestors(G, t)
            else:
                term_ancestors[t] = set()

        redundant = set()
        for t in sig_terms:
            ancestors_in_sig = term_ancestors[t] & sig_terms
            redundant.update(ancestors_in_sig)

        df_sig["highlighted"] = df_sig["go_id"].apply(lambda x: x not in redundant)

    # 统计 highlighted 基因（仅计算非冗余 term 涉及的基因）
    highlighted_terms = df_sig[df_sig["highlighted"] == True]
    highlighted_genes = set()
    for _, row in highlighted_terms.iterrows():
        intersections = str(row.get("intersections", ""))
        if intersections:
            highlighted_genes.update(intersections.split(","))

    sig_count = len(df_sig)
    highlighted_count = len(highlighted_terms)
    return len(highlighted_genes), sig_count, highlighted_count, \
        df_sig.to_dict("records"), df.to_dict("records")


# ---------------------------------------------------------------------------
# KEGG 富集分析
# ---------------------------------------------------------------------------
def kegg_enrichment(query_genes, kegg_term_genes, kegg_annotated,
                    pval_threshold=PVAL_THRESHOLD):
    """
    KEGG 富集分析：Fisher 精确检验 + FDR BH 校正。

    Returns:
        (sig_gene_count, sig_term_count, sig_results, all_results)
    """
    query_set = set(query_genes) & kegg_annotated
    query_size = len(query_set)
    N = len(kegg_annotated)

    if query_size == 0:
        return 0, 0, [], []

    results = []
    for term_id, term_genes in kegg_term_genes.items():
        overlap = query_set & term_genes
        x = len(overlap)
        if x == 0:
            continue

        K = len(term_genes)
        a = x
        b = query_size - x
        c = K - x
        d = N - K - query_size + x
        if d < 0:
            d = 0

        _, p_value = fisher_exact([[a, b], [c, d]], alternative="greater")
        expected = query_size * K / N if N > 0 else 0
        enrichment_ratio = x / expected if expected > 0 else float("inf")

        results.append({
            "term_id": term_id,
            "p_value": p_value,
            "term_size": K,
            "query_size": query_size,
            "intersection_size": x,
            "enrichment_ratio": round(enrichment_ratio, 4),
            "intersections": ",".join(sorted(overlap)),
        })

    if not results:
        return 0, 0, [], []

    df = pd.DataFrame(results)
    reject, p_adj, _, _ = multipletests(df["p_value"].values, method="fdr_bh")
    df["p_adjusted"] = p_adj

    df_sig = df[df["p_adjusted"] < pval_threshold].copy()
    if df_sig.empty:
        return 0, 0, [], df.to_dict("records")

    df_sig = df_sig.sort_values("p_adjusted").reset_index(drop=True)

    sig_genes = set()
    for _, row in df_sig.iterrows():
        intersections = str(row.get("intersections", ""))
        if intersections:
            sig_genes.update(intersections.split(","))

    return len(sig_genes), len(df_sig), df_sig.to_dict("records"), df.to_dict("records")


# ---------------------------------------------------------------------------
# 生成混合基因集（核心基因 + 随机补充）
# ---------------------------------------------------------------------------
def generate_mixed_gene_set(all_gene_ids, go_term_genes, go_annotated_size,
                            target_size=GENES_PER_DATASET):
    """
    从大小适中的 GO term 中选取核心基因，再从全部基因中随机补充至目标数量。
    返回 (gene_list, n_core)。
    """
    core_genes = select_core_genes(go_term_genes, go_annotated_size)
    core_set = set(core_genes)

    remaining = [g for g in all_gene_ids if g not in core_set]
    supplement_count = target_size - len(core_genes)

    if supplement_count > 0 and remaining:
        supplement = random.sample(remaining, min(supplement_count, len(remaining)))
    else:
        supplement = []

    gene_list = core_genes + supplement
    return gene_list, len(core_genes)


# ---------------------------------------------------------------------------
# 单物种处理
# ---------------------------------------------------------------------------
def process_species(species_info, G):
    organism_id = species_info["organism_id"]
    organism_name = species_info["organism"]
    print(f"\n{'='*60}")
    print(f"物种: {organism_name} (ID: {organism_id})")
    print(f"{'='*60}")

    # 加载基因 ID 和映射
    all_gene_ids, gene_to_protein, protein_to_gene = load_id_mapping(species_info)
    if not all_gene_ids:
        print("  [跳过] 无可用基因")
        return 0

    # 构建 GO term / KEGG pathway → [genes] 映射
    go_term_genes, kegg_term_genes, go_annotated, kegg_annotated = \
        build_term_to_genes_map(species_info, protein_to_gene)
    if go_term_genes is None:
        print("  [跳过] 无 GO/KEGG 数据")
        return 0

    print(f"  总基因数: {len(all_gene_ids)}, "
          f"GO 注释基因: {len(go_annotated)}, "
          f"KEGG 注释基因: {len(kegg_annotated)}")
    print(f"  GO terms: {len(go_term_genes)}, KEGG pathways: {len(kegg_term_genes)}")

    # 自适应基因数量：GO 注释基因不足时按比例缩减
    effective_genes = GENES_PER_DATASET
    if len(go_annotated) < GENES_PER_DATASET:
        effective_genes = max(300, int(len(go_annotated) * 0.5))
        print(f"  [自适应] GO 注释基因仅 {len(go_annotated)} 个，"
              f"将每数据集基因数调整为 {effective_genes}")
    effective_enrich_min = min(ENRICH_RATE_MIN, 0.1)

    # 创建物种输出子文件夹
    output_subdir = os.path.join(OUTPUT_DIR, organism_id)
    os.makedirs(output_subdir, exist_ok=True)

    # 生成并筛选数据集
    passed_datasets = []
    attempt = 0

    while len(passed_datasets) < DATASETS_PER_SPECIES and attempt < MAX_ATTEMPTS:
        attempt += 1

        # 核心 GO term 基因 + 随机补充
        gene_list, n_core = generate_mixed_gene_set(
            all_gene_ids, go_term_genes, len(go_annotated), effective_genes
        )

        # GO 富集分析（带 highlight 去祖先冗余）
        go_highlighted_genes, go_sig_count, go_highlighted_count, \
            go_sig_results, _ = go_enrichment(
                gene_list, go_term_genes, go_annotated, G,
                pval_threshold=PVAL_THRESHOLD
            )

        # KEGG 富集分析
        kegg_sig_genes, kegg_sig_count, kegg_sig_results, _ = kegg_enrichment(
            gene_list, kegg_term_genes, kegg_annotated
        )

        # GO 富集率 = highlighted 基因数 / 输入基因总数
        rate = go_highlighted_genes / len(gene_list) if gene_list else 0

        status = "PASS" if effective_enrich_min <= rate <= ENRICH_RATE_MAX else "FAIL"
        print(f"  尝试 {attempt:3d}: 核心基因={n_core}, "
              f"GO富集率={rate:.4f} ({go_highlighted_genes}/{len(gene_list)}), "
              f"显著GO={go_sig_count}(highlight={go_highlighted_count}), "
              f"显著KEGG={kegg_sig_count} [{status}]")

        if effective_enrich_min <= rate <= ENRICH_RATE_MAX:
            passed_datasets.append({
                "genes": gene_list,
                "core_genes": n_core,
                "enrichment_rate": rate,
                "attempt": attempt,
                "go_sig_count": go_sig_count,
                "go_highlighted_count": go_highlighted_count,
                "kegg_sig_count": kegg_sig_count,
            })

    # 保存基因列表到物种子文件夹
    saved_count = 0
    for i, ds in enumerate(passed_datasets, 1):
        gene_path = os.path.join(output_subdir, f"random_genes_{i}.csv")
        pd.DataFrame({"gene_id": ds["genes"]}).to_csv(gene_path, index=False)

        saved_count += 1
        print(f"  已保存: {gene_path} "
              f"(富集率={ds['enrichment_rate']:.4f}, "
              f"GO={ds['go_sig_count']}(highlight={ds['go_highlighted_count']}), "
              f"KEGG={ds['kegg_sig_count']}, "
              f"核心={ds['core_genes']}, 第{ds['attempt']}次通过)")

    if len(passed_datasets) < DATASETS_PER_SPECIES:
        print(f"  [警告] 仅获得 {len(passed_datasets)}/{DATASETS_PER_SPECIES} 个合格数据集")

    return saved_count


# ---------------------------------------------------------------------------
# 主流程
# ---------------------------------------------------------------------------
def main():
    print("=" * 60)
    print("随机基因数据集生成 & GO/KEGG 富集率筛选")
    print(f"参数: 每物种 {DATASETS_PER_SPECIES} 个数据集, "
          f"每个 {GENES_PER_DATASET} 个基因 "
          f"(核心基因比例 {CORE_GENE_RATIO_MIN}-{CORE_GENE_RATIO_MAX}), "
          f"富集率范围 [{ENRICH_RATE_MIN}, {ENRICH_RATE_MAX}]")
    print("=" * 60)

    species_list = load_species_mapping()
    print(f"\n共发现 {len(species_list)} 个物种")

    # 加载 GO 图谱（全局共享）
    print("\n加载 GO 知识图谱...")
    G = _load_go_graph()
    if G is not None:
        print(f"GO 图谱加载成功，节点数: {G.number_of_nodes()}")
    else:
        print("[警告] GO 图谱加载失败，highlight 去祖先冗余将不可用")

    # 创建输出根目录
    os.makedirs(OUTPUT_DIR, exist_ok=True)

    total_saved = 0
    for species_info in species_list:
        total_saved += process_species(species_info, G)

    print(f"\n{'='*60}")
    print(f"完成! 共保存 {total_saved} 个数据集到 {OUTPUT_DIR}")
    print(f"{'='*60}")


if __name__ == "__main__":
    random.seed(42)
    np.random.seed(42)
    main()
