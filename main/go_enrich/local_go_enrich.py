# agent/multi_agents/go_enrich/local_go_enrich.py
#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
Local GO enrichment analysis (thin wrapper), calling the reusable algorithms in enrich_core.

Per multi_agents_md/gokegg.txt and highlight.txt:
  - True path rule: annotations propagate upward along the ontology (is_a + part_of)
  - Cumulative hypergeometric test P(X>=k)
  - Multiple-testing corrections: fdr / bonferroni / g_SCS (analytical/empirical)
  - Two-stage driver term filtering (highlight)

Dependencies: pandas, scipy, statsmodels, networkx
"""

import hashlib
import os
import pickle
import sys
from collections import defaultdict
from typing import List, Optional, Union

import pandas as pd

# Allow running directly as a script (python local_go_enrich.py): inject agent/ into sys.path
# so the package-level import `from multi_agents.go_enrich.enrich_core` works. This insertion
# is a no-op when imported as a package.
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
# Path constants
# ---------------------------------------------------------------------------
HERE = os.path.dirname(os.path.abspath(__file__))          # multi_agents/go_enrich/
ROOT = os.path.dirname(HERE)                                # main/
GO_DATABASE_DIR = os.path.join(ROOT, "go_database")
GO_GRAPH_PKL = os.path.join(ROOT, "go_graph", "go_graph.pkl")
GO_OBO_PATH = os.path.join(ROOT, "go_graph", "go-basic.obo")
CACHE_DIR = os.path.join(HERE, "cache")
DEFAULT_GENE_ID_CSV = None

# Relation types propagated by the true path rule (GO standard: is_a + part_of; the regulates family does not propagate)
PROPAGATE_RELS = {"is_a", "part_of"}

SOURCE_TO_NS = {
    "GO:BP": "biological_process",
    "GO:MF": "molecular_function",
    "GO:CC": "cellular_component",
}


def get_gene_go_csv(species_id: str) -> str:
    """Return the {species_id}_gene_go.csv path (under go_database/) for a given species_id."""
    filename = f"{species_id}_gene_go.csv"
    filepath = os.path.join(GO_DATABASE_DIR, filename)
    if not os.path.exists(filepath):
        raise FileNotFoundError(
            f"GO annotation background file for species {species_id} not found: {filepath}\n"
            f"Please place the file under {GO_DATABASE_DIR}/ and name it {filename}"
        )
    return filepath


# ---------------------------------------------------------------------------
# GO graph loading and ontology parent/child graph construction
# ---------------------------------------------------------------------------
def _load_go_graph():
    """Load the GO DAG (networkx DiGraph), preferring the pickle cache."""
    if os.path.exists(GO_GRAPH_PKL):
        with open(GO_GRAPH_PKL, "rb") as f:
            return pickle.load(f)
    import sys
    sys.path.insert(0, os.path.join(ROOT, "go_graph"))
    from build_go_graph import build_go_graph
    return build_go_graph(GO_OBO_PATH, use_cache=True)


def _build_alt_id_map(obo_path: str = GO_OBO_PATH, use_cache: bool = True) -> dict:
    """Parse the alt_id lines of go-basic.obo, returning {alt_id: {"namespace":..., "name":...}}.

    alt_id entries (merged/obsolete old IDs) do not exist in the obo as standalone [Term] blocks,
    hence are absent from go_graph.pkl. Annotation files may still use these old IDs; this map
    fills in their namespace/name so their sources can be classified into BP/MF/CC instead of
    falling back to "GO". Results are cached in CACHE_DIR keyed by the obo mtime.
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
            if line.startswith("[") and line.endswith("]"):  # other blocks such as [Typedef]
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
    Build term_to_parents / term_to_children from the GO DAG, keeping only propagate_rels relations.
    DAG edge direction: child -> parent (labeled by rel_type).
    """
    term_to_parents = defaultdict(set)
    term_to_children = defaultdict(set)
    for child, parent, data in G.edges(data=True):
        if data.get("rel_type") in propagate_rels:
            term_to_parents[child].add(parent)
            term_to_children[parent].add(child)
    return dict(term_to_parents), dict(term_to_children)


def _detect_single_column_gene_id(gene_id_csv: str) -> bool:
    """Detect whether gene_id_csv is a single-column gene ID list (no header)."""
    with open(gene_id_csv, "r", encoding="utf-8") as f:
        first_line = f.readline().strip()
    if "," not in first_line and "ncbi_gene_id" not in first_line.lower():
        return True
    if "," not in first_line:
        return True
    return False


def _map_input_genes(input_genes, gene_go_gene_ids, gene_id_csv):
    """
    Return (mapped_genes, all_known_genes_or_None).
    mapped_genes is the set already mapped to the gene_id scope of gene_go.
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

    # Multi-column mapping: any ID -> primary key (first column)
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
    """True path rule propagation; results cached in CACHE_DIR keyed by background file+mtime+relation set."""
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
# Main entry point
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
    # —— new ——
    apply_true_path: bool = True,
    gscs_method: str = "analytical",
    gscs_num_simulations: int = 2000,
    gscs_seed: int = 0,
    use_cache: bool = True,
) -> pd.DataFrame:
    """
    Local GO enrichment analysis (mimics g:Profiler gost/profile).

    See the module docstring and spec for parameter details. significance_threshold_method ∈
    {fdr, bonferroni, g_SCS}; for g_SCS, gscs_method ∈ {analytical, empirical}.
    Returned columns: go_id, go_name, namespace, p_value, p_adjusted, term_size, query_size,
           intersection_size, enrichment_ratio, highlighted, intersections, significant.
    """
    # ---- 1. Load GO annotations ----
    gene_go = pd.read_csv(gene_go_csv)
    gene_go.columns = ["go_id", "gene_id"]
    gene_go["gene_id"] = gene_go["gene_id"].astype(str).str.strip()
    gene_go = gene_go[(gene_go["gene_id"] != "") & (gene_go["gene_id"] != "nan")]
    print(f"[info] GO annotation data loaded, valid rows: {len(gene_go)}")

    gene_go_gene_ids = set(gene_go["gene_id"].unique())

    # ---- 2. Map input genes ----
    input_genes = [str(g).strip() for g in gene_list]
    mapped_genes, _ = _map_input_genes(input_genes, gene_go_gene_ids, gene_id_csv)
    if not mapped_genes:
        print("[error] No gene was successfully mapped; please check the input gene ID format.")
        return pd.DataFrame(columns=[
            "go_id", "go_name", "namespace", "p_value", "p_adjusted",
            "term_size", "query_size", "intersection_size",
            "enrichment_ratio", "highlighted", "intersections", "significant",
        ])

    background_genes = gene_go_gene_ids
    query_genes = mapped_genes & background_genes
    if not query_genes:
        print("[error] No input gene matched the GO annotation background.")
        return pd.DataFrame(columns=[
            "go_id", "go_name", "namespace", "p_value", "p_adjusted",
            "term_size", "query_size", "intersection_size",
            "enrichment_ratio", "highlighted", "intersections", "significant",
        ])
    print(f"Input genes: {len(input_genes)}, successfully mapped: {len(mapped_genes)}, "
          f"in background: {len(query_genes)}, total background: {len(background_genes)}")

    # ---- 3. Load GO DAG, build parent/child graph (is_a + part_of) ----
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
        # alt_id completion: annotations may contain merged alt_ids (absent from the graph);
        # fill their namespace/name from the obo alt_id->primary-term map so their sources
        # can later be classified into BP/MF/CC
        try:
            alt_map = _build_alt_id_map(use_cache=use_cache)
        except Exception as e:
            alt_map = {}
            print(f"[warning] Failed to load alt_id map; some leftover terms may be classified as GO: {e}")
        for aid, info in alt_map.items():
            if aid not in term_namespace:
                term_namespace[aid] = info.get("namespace", "")
                term_name[aid] = info.get("name", "")
    except Exception as e:
        print(f"[warning] Could not load the GO graph: {e}. Namespace filtering and highlight will be unavailable.")

    # ---- 4. Build gene_to_terms (full background), true-path propagation ----
    gene_to_terms = defaultdict(set)
    for go_id, gid in zip(gene_go["go_id"], gene_go["gene_id"]):
        gene_to_terms[gid].add(go_id)
    gene_to_terms = dict(gene_to_terms)

    if apply_true_path:
        term_to_genes = _propagate_with_cache(
            gene_to_terms, term_to_parents, gene_go_csv, use_cache)
    else:
        # Propagation disabled: term -> directly annotated genes
        term_to_genes = defaultdict(set)
        for gid, terms in gene_to_terms.items():
            for t in terms:
                term_to_genes[t].add(gid)
        term_to_genes = dict(term_to_genes)

    # ---- 5. Namespace filtering ----
    if sources and G is not None:
        allowed_ns = {SOURCE_TO_NS[s] for s in sources if s in SOURCE_TO_NS}
        if allowed_ns:
            term_to_genes = {
                t: g for t, g in term_to_genes.items()
                if term_namespace.get(t, "") == "" or term_namespace.get(t, "") in allowed_ns
            }

    # ---- 6. Enrichment (hypergeometric + multiple-testing correction) ----
    method = significance_threshold_method
    if isinstance(correction_method, str) and correction_method.strip().lower() not in ("", "fdr_bh"):
        method = correction_method.strip().lower()  # backward compatibility with the old parameter

    df = enrich(
        query_genes=query_genes,
        background_genes=background_genes,
        term_to_genes=term_to_genes,
        correction_method=method,
        pval_threshold=pval_threshold,
        all_results=True,  # highlight needs all results for annotation
        gscs_method=gscs_method,
        gscs_num_simulations=gscs_num_simulations,
        gscs_seed=gscs_seed,
        scs_alpha_cache_dir=CACHE_DIR if use_cache else None,
    )
    if df.empty:
        # Do not return early: let the rename/metadata/highlight/column selection below run as usual,
        # so even with no intersection an empty DataFrame with the full column contract (go_id etc.) is returned.
        print("[info] No GO term has an intersection.")

    # ---- 7. Assemble GO metadata columns ----
    df = df.rename(columns={"term": "go_id"})
    df["go_name"] = df["go_id"].map(lambda t: term_name.get(t, ""))
    df["namespace"] = df["go_id"].map(lambda t: term_namespace.get(t, ""))

    # ---- 8. Two-stage highlight ----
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

    # ---- 9. Filtering + sorting ----
    if not all_results:
        df = df[df["significant"]].copy()
    if not df.empty:
        # Ties are decided by go_id, keeping output row order reproducible across processes (set iteration order is nondeterministic)
        df = df.sort_values(["p_adjusted", "go_id"], kind="mergesort").reset_index(drop=True)

    # ---- 10. Output column order ----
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
        print("Local GO enrichment test - wheat (4565)")
        print("=" * 60)
        result = local_go_enrichment(
            gene_list=sample_genes, gene_go_csv=go_csv,
            pval_threshold=0.05, highlight=True, all_results=False)
        if not result.empty:
            print(f"\nNumber of significant GO terms: {len(result)}")
            print(f"Of which highlighted(driver) count: {int(result['highlighted'].sum())}")
            print(result.head(20).to_string(index=False))
        else:
            print("No significant results.")
    else:
        print("Usage: python local_go_enrich.py [4565]")
