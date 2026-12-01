# agent/multi_agents/go_enrich/enrich_core.py
#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
本地 GO/KEGG 富集分析核心算法。

对外组件：
  apply_true_path_rule      真实路径规则：注释沿本体向上传播
  hypergeometric_enrichment 累积超几何检验 P(X>=k)
  g_scs_threshold           g:SCS 解析二分搜索法
  empirical_scs_threshold   g:SCS 经验模拟法
  correct_pvalues           统一多重校正入口（fdr / bonferroni / g_SCS）
  enrich                    富集主流程（超几何 + 校正 + 过滤）
  GODriverTermFilter        两阶段驱动术语过滤
"""

import hashlib
import os
import pickle
from collections import defaultdict
from typing import Dict, Iterable, List, Optional, Set

import numpy as np
import pandas as pd
from scipy.stats import hypergeom


# ---------------------------------------------------------------------------
# 算法一：真实路径规则 + 累积超几何检验
# ---------------------------------------------------------------------------
def apply_true_path_rule(
    gene_to_terms: Dict[str, Iterable[str]],
    term_to_parents: Dict[str, Iterable[str]],
) -> Dict[str, Set[str]]:
    """
    真实路径规则：把每个基因的注释沿本体向上传播到所有祖先 term。

    Args:
        gene_to_terms: gene -> 其直接注释的 term 集合/列表。
        term_to_parents: term -> 父级 term 集合/列表（关系类型过滤由调用方完成）。

    Returns:
        term -> set(gene)：每个 term 含直接注释 + 所有后代注释传播上来的基因。
    """
    term_to_genes: Dict[str, Set[str]] = defaultdict(set)
    ancestor_cache: Dict[str, Set[str]] = {}

    def ancestors_of(term: str) -> Set[str]:
        if term in ancestor_cache:
            return ancestor_cache[term]
        seen: Set[str] = set()
        stack = [term]
        while stack:
            cur = stack.pop()
            for parent in term_to_parents.get(cur, ()):
                if parent not in seen:
                    seen.add(parent)
                    stack.append(parent)
        ancestor_cache[term] = seen
        return seen

    for gene, terms in gene_to_terms.items():
        for term in terms:
            term_to_genes[term].add(gene)
            for anc in ancestors_of(term):
                term_to_genes[anc].add(gene)

    return dict(term_to_genes)


def hypergeometric_enrichment(
    query_genes: Set[str],
    background_genes: Set[str],
    term_to_genes: Dict[str, Set[str]],
) -> pd.DataFrame:
    """
    累积超几何检验：对每个 term 计算 P(X>=k) = hypergeom.sf(k-1, N, n_term, K_query)。

    k==0（无交集）的 term 不输出。
    """
    N = len(background_genes)
    K = len(query_genes)
    rows = []
    for term, genes in term_to_genes.items():
        overlap = query_genes & genes
        k = len(overlap)
        if k == 0:
            continue
        n = len(genes)
        p_value = float(hypergeom.sf(k - 1, N, n, K)) if N > 0 else 1.0
        expected = (K * n / N) if N > 0 else 0.0
        enrichment_ratio = (k / expected) if expected > 0 else float("inf")
        rows.append({
            "term": term,
            "term_size": n,
            "query_size": K,
            "intersection_size": k,
            "p_value": p_value,
            "enrichment_ratio": round(enrichment_ratio, 4),
            "intersections": ",".join(sorted(overlap)),
        })
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# 算法二：g:SCS 多重检验校正
# ---------------------------------------------------------------------------
def _term_psig_prob(alpha: float, N: int, K: int, n: int) -> float:
    """
    随机查询在大小为 n 的 term 上产生 p_value <= alpha 的概率。
    找最小 k_min 使 P(X>=k_min) <= alpha，返回 P(X>=k_min)。
    """
    if N <= 0 or K <= 0 or n <= 0 or alpha <= 0:
        return 0.0
    k_vals = np.arange(0, min(K, n) + 1)
    sf_vals = hypergeom.sf(k_vals - 1, N, n, K)
    valid = k_vals[sf_vals <= alpha]
    if len(valid) == 0:
        return 0.0
    k_min = int(valid[0])
    return float(hypergeom.sf(k_min - 1, N, n, K))


def g_scs_threshold(N: int, K: int, term_sizes: List[int], precision: float = 1e-6) -> float:
    """
    g:SCS 解析法：二分搜索 α∈(0,1)，使随机查询"无任何显著结果"的概率 ≈ 0.95。
    即 ∏_terms (1 - p_sig(term, α)) ≈ 0.95。
    """
    if N <= 0 or K <= 0 or not term_sizes:
        return 1.0
    sizes = [int(s) for s in term_sizes if s > 0]
    if not sizes:
        return 1.0
    low, high = 0.0, 1.0
    while high - low > precision:
        mid = (low + high) / 2.0
        prob_no_sig = 1.0
        for n in sizes:
            prob_no_sig *= (1.0 - _term_psig_prob(mid, N, K, n))
        if prob_no_sig > 0.95:
            low = mid          # α 太严，可放宽
        else:
            high = mid         # α 太松，需收紧
    return (low + high) / 2.0


def empirical_scs_threshold(
    N: int,
    K: int,
    term_to_genes: Dict[str, Set[str]],
    background_genes: Set[str],
    num_simulations: int = 2000,
    seed: int = 0,
) -> float:
    """
    g:SCS 经验法：生成 num_simulations 个大小为 K 的随机查询（无放回采样自 background），
    每次取所有 term 的最小 p_value，最终返回该 min-p 分布的 5% 分位数。
    使用 np.random.default_rng(seed) 保证可复现；单次模拟内对所有 term 向量化计算。
    """
    if N <= 0 or K <= 0 or not term_to_genes:
        return 1.0
    background_list = list(background_genes)
    bg_n = len(background_list)
    if bg_n == 0:
        return 1.0
    K = min(K, bg_n)
    gene_index = {g: i for i, g in enumerate(background_list)}

    term_gene_idx = []
    for genes in term_to_genes.values():
        idxs = [gene_index[g] for g in genes if g in gene_index]
        if idxs:
            term_gene_idx.append(np.array(idxs, dtype=np.int64))
    if not term_gene_idx:
        return 1.0
    n_per_term = np.array([len(a) for a in term_gene_idx], dtype=np.int64)

    rng = np.random.default_rng(seed)
    min_p_values = np.empty(num_simulations, dtype=np.float64)
    for s in range(num_simulations):
        qidx = rng.choice(bg_n, size=K, replace=False)
        mask = np.zeros(bg_n, dtype=bool)
        mask[qidx] = True
        k_overlap = np.array([int(mask[a].sum()) for a in term_gene_idx], dtype=np.int64)
        sf = hypergeom.sf(k_overlap - 1, N, n_per_term, K)
        sf = np.where(k_overlap > 0, sf, 1.0)
        min_p_values[s] = float(sf.min())

    return float(np.quantile(min_p_values, 0.05))


def correct_pvalues(
    df: pd.DataFrame,
    method: str,
    pval_threshold: float = 0.05,
    gscs_method: str = "analytical",
    gscs_num_simulations: int = 2000,
    gscs_seed: int = 0,
    scs_context: Optional[dict] = None,
) -> pd.DataFrame:
    """
    统一多重校正入口。method ∈ {fdr, bonferroni, g_SCS}。

    输出两列：
      - significant : 方法相关的显著性判定（g_SCS ⇒ p_value <= α_scs）。
      - p_adjusted  : fdr/bonferroni 为真实校正 p；g_SCS 为缩放桥接
                      min(1, p_value/α_scs*pval_threshold)，使 p_adjusted < pval_threshold
                      近似等价于 p_value <= α_scs（边界点 p=α_scs 测度为零，可忽略）。
    g_SCS 时把原始阈值写入 df.attrs["scs_alpha"]。
    """
    from statsmodels.stats.multitest import multipletests

    df = df.copy()
    m = (method or "fdr").strip().lower()

    if df.empty:
        df["p_adjusted"] = pd.Series(dtype=float)
        df["significant"] = pd.Series(dtype=bool)
        return df

    if m in ("fdr", "fdr_bh", "bh"):
        _, p_adj, _, _ = multipletests(df["p_value"].values, method="fdr_bh")
        df["p_adjusted"] = p_adj
        df["significant"] = df["p_adjusted"] < pval_threshold
    elif m == "bonferroni":
        _, p_adj, _, _ = multipletests(df["p_value"].values, method="bonferroni")
        df["p_adjusted"] = p_adj
        df["significant"] = df["p_adjusted"] < pval_threshold
    elif m in ("g_scs", "g-scs", "scs"):
        if scs_context is None:
            raise ValueError("g_SCS 校正需要 scs_context (N, K, term_sizes/term_to_genes, background)")
        # 优先用外部预算好的 α（enrich 可能已带缓存）
        alpha = scs_context.get("alpha")
        if alpha is None:
            if gscs_method == "empirical":
                alpha = empirical_scs_threshold(
                    scs_context["N"], scs_context["K"],
                    scs_context["term_to_genes"], scs_context["background"],
                    num_simulations=gscs_num_simulations, seed=gscs_seed,
                )
            else:
                alpha = g_scs_threshold(scs_context["N"], scs_context["K"], scs_context["term_sizes"])
        df.attrs["scs_alpha"] = float(alpha)
        df["significant"] = df["p_value"].to_numpy() < alpha
        if alpha > 0:
            scaled = np.clip(df["p_value"].to_numpy() / alpha * pval_threshold, 0.0, 1.0)
        else:
            scaled = np.ones(len(df))
        df["p_adjusted"] = scaled
    else:
        raise ValueError(f"未知校正方法: {method}")

    return df


def _scs_cache_key(N: int, K: int, term_to_genes: Dict[str, Set[str]],
                   num_simulations: int, seed: int, method: str) -> str:
    sig = sorted((t, len(g)) for t, g in term_to_genes.items())
    raw = repr((method, N, K, sig, num_simulations, seed))
    return hashlib.md5(raw.encode("utf-8")).hexdigest()


def enrich(
    query_genes: Set[str],
    background_genes: Set[str],
    term_to_genes: Dict[str, Set[str]],
    correction_method: str = "fdr",
    pval_threshold: float = 0.05,
    all_results: bool = False,
    gscs_method: str = "analytical",
    gscs_num_simulations: int = 2000,
    gscs_seed: int = 0,
    scs_alpha_cache_dir: Optional[str] = None,
) -> pd.DataFrame:
    """
    富集主流程：超几何检验 → 多重校正 → 过滤。

    g_SCS 时，若提供 scs_alpha_cache_dir，则按 (N,K,term 结构,方法,模拟数,seed)
    缓存 α_scs（经验法尤其受益）。
    """
    df = hypergeometric_enrichment(query_genes, background_genes, term_to_genes)
    if df.empty:
        # 保持列契约：即便无任何交集，也返回带完整列的空 DataFrame，避免下游 KeyError。
        return pd.DataFrame(columns=[
            "term", "term_size", "query_size", "intersection_size",
            "p_value", "enrichment_ratio", "intersections", "p_adjusted", "significant",
        ])

    method = (correction_method or "fdr").strip().lower()
    scs_context = None
    if method in ("g_scs", "g-scs", "scs"):
        N = len(background_genes)
        K = len(query_genes)
        scs_context = {
            "N": N, "K": K,
            "term_sizes": [len(g) for g in term_to_genes.values()],
            "term_to_genes": term_to_genes,
            "background": background_genes,
        }
        # 计算并缓存 α
        cache_path = None
        if scs_alpha_cache_dir:
            os.makedirs(scs_alpha_cache_dir, exist_ok=True)
            cache_path = os.path.join(
                scs_alpha_cache_dir,
                _scs_cache_key(N, K, term_to_genes, gscs_num_simulations, gscs_seed, gscs_method) + ".pkl",
            )
        alpha = None
        if cache_path and os.path.exists(cache_path):
            with open(cache_path, "rb") as f:
                alpha = pickle.load(f)
        if alpha is None:
            if gscs_method == "empirical":
                alpha = empirical_scs_threshold(
                    N, K, term_to_genes, background_genes,
                    num_simulations=gscs_num_simulations, seed=gscs_seed,
                )
            else:
                alpha = g_scs_threshold(N, K, scs_context["term_sizes"])
            if cache_path:
                with open(cache_path, "wb") as f:
                    pickle.dump(float(alpha), f, protocol=pickle.HIGHEST_PROTOCOL)
        scs_context["alpha"] = float(alpha)

    df = correct_pvalues(
        df, method=method, pval_threshold=pval_threshold,
        gscs_method=gscs_method, gscs_num_simulations=gscs_num_simulations,
        gscs_seed=gscs_seed, scs_context=scs_context,
    )

    if not all_results:
        df = df[df["significant"]].copy()

    if not df.empty:
        # p 值打平按 term_id 裁决: term_to_genes 的 dict 顺序受上游 set 迭代
        # (PYTHONHASHSEED) 影响, 不稳定排序会把进程内任意顺序固化到输出。
        df = df.sort_values(["p_value", "term"], kind="mergesort").reset_index(drop=True)
    return df


# ---------------------------------------------------------------------------
# 两阶段驱动术语过滤（highlight，依据 highlight.txt）
# ---------------------------------------------------------------------------
class GODriverTermFilter:
    """
    g:Profiler 2023 两阶段算法，识别非冗余"驱动术语"。

    阶段1：显著 term 基于本体父子关系组织成连通分量。
    阶段2：每个分量内贪婪搜索——从最小 p 值 term 起，排除已见基因后重算
           超几何 p 值，若仍显著（或为该分量首个 term）则标记为 driver，
           并排除其在分量内的子节点与祖先节点。
    """

    def __init__(self, term_to_parents, term_to_children):
        self.term_to_parents = {k: set(v) for k, v in term_to_parents.items()}
        self.term_to_children = {k: set(v) for k, v in term_to_children.items()}
        self._anc_cache: Dict[str, Set[str]] = {}
        self._desc_cache: Dict[str, Set[str]] = {}

    def _get_ancestors(self, term: str) -> Set[str]:
        if term in self._anc_cache:
            return self._anc_cache[term]
        seen: Set[str] = set()
        stack = [term]
        while stack:
            cur = stack.pop()
            for p in self.term_to_parents.get(cur, ()):
                if p not in seen:
                    seen.add(p)
                    stack.append(p)
        self._anc_cache[term] = seen
        return seen

    def _get_descendants(self, term: str) -> Set[str]:
        if term in self._desc_cache:
            return self._desc_cache[term]
        seen: Set[str] = set()
        stack = [term]
        while stack:
            cur = stack.pop()
            for c in self.term_to_children.get(cur, ()):
                if c not in seen:
                    seen.add(c)
                    stack.append(c)
        self._desc_cache[term] = seen
        return seen

    def stage1_build_connected_components(self, significant_terms) -> List[Set[str]]:
        import networkx as nx
        sig = set(significant_terms)
        G = nx.Graph()
        for t in sig:
            G.add_node(t)
        for t in sig:
            for p in self.term_to_parents.get(t, ()):
                if p in sig:
                    G.add_edge(t, p)
            for c in self.term_to_children.get(t, ()):
                if c in sig:
                    G.add_edge(t, c)
        return [set(c) for c in nx.connected_components(G)]

    def _recalculate_pvalue(self, term, term_genes, query_genes, all_genes, seen_genes) -> float:
        cur = set(term_genes.get(term, set()))
        new_all = all_genes - seen_genes
        new_query = query_genes - seen_genes
        new_term = cur - seen_genes
        new_N = len(new_all)
        new_K = len(new_query)
        new_n = len(new_term)
        new_k = len(new_query & new_term)
        if new_k == 0 or new_K == 0 or new_n == 0 or new_N == 0:
            return 1.0
        return float(hypergeom.sf(new_k - 1, new_N, new_n, new_K))

    def stage2_greedy_search(self, component, term_pvalues, term_genes,
                             query_genes, all_genes, alpha=0.05) -> List[str]:
        comp = set(component)
        seen_genes: Set[str] = set()
        excluded: Set[str] = set()
        drivers: List[str] = []
        sorted_terms = sorted(comp, key=lambda t: (term_pvalues.get(t, 1.0), t))
        for term in sorted_terms:
            if term in excluded:
                continue
            new_pv = self._recalculate_pvalue(term, term_genes, query_genes, all_genes, seen_genes)
            is_driver = (new_pv <= alpha) or (len(drivers) == 0)
            if is_driver:
                drivers.append(term)
                seen_genes.update(term_genes.get(term, set()))
            excluded.add(term)
            excluded.update(self._get_descendants(term) & comp)
            excluded.update(self._get_ancestors(term) & comp)
        return drivers

    def run(self, significant_terms, term_pvalues, term_genes,
            query_genes, all_genes, alpha=0.05, parallel=False, n_workers=None) -> Dict[int, List[str]]:
        """
        执行完整两阶段过滤。parallel/n_workers 预留参数；当前环境（Windows + 该 pipeline）
        默认串行执行，避免多进程序列化开销。
        """
        components = self.stage1_build_connected_components(significant_terms)
        results: Dict[int, List[str]] = {}
        for i, comp in enumerate(components):
            results[i] = self.stage2_greedy_search(
                comp, term_pvalues, term_genes, query_genes, all_genes, alpha)
        return results

    @staticmethod
    def get_all_driver_terms(results: Dict[int, List[str]]) -> List[str]:
        flat: List[str] = []
        for drivers in results.values():
            flat.extend(drivers)
        return flat
