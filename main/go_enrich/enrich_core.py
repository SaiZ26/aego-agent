# agent/multi_agents/go_enrich/enrich_core.py
#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
Core algorithms for local GO/KEGG enrichment analysis.

Exported components:
  apply_true_path_rule      True path rule: annotations propagate upward along the ontology
  hypergeometric_enrichment Cumulative hypergeometric test P(X>=k)
  g_scs_threshold           g:SCS analytical bisection method
  empirical_scs_threshold   g:SCS empirical simulation method
  correct_pvalues           Unified multiple-testing correction entry (fdr / bonferroni / g_SCS)
  enrich                    Main enrichment flow (hypergeometric + correction + filtering)
  GODriverTermFilter        Two-stage driver term filter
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
# Algorithm 1: True path rule + cumulative hypergeometric test
# ---------------------------------------------------------------------------
def apply_true_path_rule(
    gene_to_terms: Dict[str, Iterable[str]],
    term_to_parents: Dict[str, Iterable[str]],
) -> Dict[str, Set[str]]:
    """
    True path rule: propagate each gene's annotations upward along the ontology to all ancestor terms.

    Args:
        gene_to_terms: gene -> the set/list of terms directly annotated to it.
        term_to_parents: term -> set/list of parent terms (relation-type filtering is done by the caller).

    Returns:
        term -> set(gene): each term contains its directly annotated genes plus genes propagated
        from all descendants' annotations.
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
    Cumulative hypergeometric test: for each term compute P(X>=k) = hypergeom.sf(k-1, N, n_term, K_query).

    Terms with k==0 (no intersection) are not emitted.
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
# Algorithm 2: g:SCS multiple-testing correction
# ---------------------------------------------------------------------------
def _term_psig_prob(alpha: float, N: int, K: int, n: int) -> float:
    """
    Probability that a random query yields p_value <= alpha on a term of size n.
    Finds the smallest k_min with P(X>=k_min) <= alpha and returns P(X>=k_min).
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
    g:SCS analytical method: binary-search α∈(0,1) such that a random query's probability of
    "having no significant result" is ≈ 0.95, i.e. ∏_terms (1 - p_sig(term, α)) ≈ 0.95.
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
            low = mid          # α too strict, relax it
        else:
            high = mid         # α too loose, tighten it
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
    g:SCS empirical method: generate num_simulations random queries of size K (sampled without
    replacement from the background), take the minimum p_value across all terms each time, and
    finally return the 5% quantile of that min-p distribution.
    Uses np.random.default_rng(seed) for reproducibility; all terms are vectorized within a single simulation.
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
    Unified multiple-testing correction entry. method ∈ {fdr, bonferroni, g_SCS}.

    Outputs two columns:
      - significant : method-dependent significance criterion (g_SCS ⇒ p_value <= α_scs).
      - p_adjusted  : for fdr/bonferroni, the true adjusted p; for g_SCS, the scaled bridge
                      min(1, p_value/α_scs*pval_threshold), making p_adjusted < pval_threshold
                      approximately equivalent to p_value <= α_scs (the boundary point p=α_scs has measure zero, negligible).
    For g_SCS, the raw threshold is written to df.attrs["scs_alpha"].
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
            raise ValueError("g_SCS correction requires scs_context (N, K, term_sizes/term_to_genes, background)")
        # Prefer an externally pre-computed α (enrich may already have it cached)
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
        raise ValueError(f"Unknown correction method: {method}")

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
    Main enrichment flow: hypergeometric test → multiple-testing correction → filtering.

    For g_SCS, if scs_alpha_cache_dir is provided, α_scs is cached by (N,K,term structure,method,
    simulation count,seed) (the empirical method benefits most).
    """
    df = hypergeometric_enrichment(query_genes, background_genes, term_to_genes)
    if df.empty:
        # Preserve the column contract: even with no intersection, return an empty DataFrame with
        # complete columns to avoid downstream KeyError.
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
        # Compute and cache α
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
        # p-value ties are decided by term_id: the dict order of term_to_genes is affected by upstream
        # set iteration (PYTHONHASHSEED); without stable sorting, an arbitrary in-process order would
        # be frozen into the output.
        df = df.sort_values(["p_value", "term"], kind="mergesort").reset_index(drop=True)
    return df


# ---------------------------------------------------------------------------
# Two-stage driver term filtering (highlight, per highlight.txt)
# ---------------------------------------------------------------------------
class GODriverTermFilter:
    """
    g:Profiler 2023 two-stage algorithm for identifying non-redundant "driver terms".

    Stage 1: organize significant terms into connected components based on ontology parent-child relations.
    Stage 2: greedy search within each component — starting from the smallest-p term, recompute the
             hypergeometric p-value after excluding already-seen genes; if still significant (or the
             first term of the component), mark it as a driver and exclude its children and ancestors within the component.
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
        Run the full two-stage filtering. parallel/n_workers are reserved parameters; the current
        environment (Windows + this pipeline) defaults to serial execution, avoiding multiprocessing
        serialization overhead.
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
