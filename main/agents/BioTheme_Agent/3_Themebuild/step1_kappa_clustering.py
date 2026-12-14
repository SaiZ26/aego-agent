#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Step 1 | Cohen's kappa clustering of GO + KEGG terms (scheme 1A)
================================================================
Input: gprofiler2-style JSON (containing both significant and rescued terms)
Output:
    results/01_term_table.csv        per-term metadata + module assignment
    results/01_module_summary.csv    module-level summary
    results/01_kappa_matrix.csv.gz   kappa similarity matrix (reused by step2)
    results/01_not_clustered_terms.csv  terms not clustered, assigned to M00, with reasons
    results/01_resolution_scan.csv   Louvain resolution stability scan
    results/01_kappa_heatmap.png     kappa heatmap ordered by module

Design notes
------------
1. Both significant and non-significant (rescued) terms participate in clustering.
   Non-significant terms provide "bridges" that connect otherwise scattered
   significant terms into modules; however, they cannot serve as core terms in step2.
2. kappa only measures gene overlap and does not depend on the GO DAG, so GO and
   KEGG can go into the same matrix and be clustered directly — the core reason for
   choosing kappa over semantic similarity.
3. Ultra-broad terms (binding, cellular anatomical structure) overlap heavily with
   almost all terms and would glue the whole graph into one blob; they must be
   excluded before computing kappa.
4. The number of clusters is chosen by Louvain modularity optimization, not the
   silhouette coefficient: on a sparse kappa graph silhouette increases monotonically
   with k (measured: still rising at k=80), giving no elbow. Louvain lets the graph
   structure decide the granularity, and RESOLUTION_SCAN reports stability.
"""

import gzip
import json
import warnings
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import networkx as nx
import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")

# ============================== CONFIG ==============================
# Input/output anchored to the Evidencemap/res workspace: reads sig+rescued
# enrichment terms from enrich_agent/rescue_filter, writes results to
# Evidencemap/res/thememiner_agent for Evidence Agent.py to consume.
_RES = Path(__file__).resolve().parent.parent / "Evidencemap" / "res"
IN_FILES = {
    "GO":   _RES / "enrich_agent" / "rescue_filter" / "go_sig_merged.json",
    "KEGG": _RES / "enrich_agent" / "rescue_filter" / "kegg_sig_merged.json",
}
OUTDIR = _RES / "thememiner_agent"

MIN_INTERSECTION = 3      # minimum number of genes hit per term; <3 is statistically unreliable
MAX_TERM_SIZE    = 2000   # cap on term background size, excludes ultra-broad terms near the root
KAPPA_EDGE       = 0.30   # edge-building threshold (DAVID 0.35 / Metascape 0.30 convention)
RESOLUTION       = 1.0    # Louvain resolution; higher gives more clusters
RESOLUTION_SCAN  = [0.6, 0.8, 1.0, 1.2, 1.5, 2.0]
MIN_MODULE_SIZE  = 3      # clusters smaller than this are merged into the unassigned pool M00
UNASSIGNED_LABEL = "M00_unassigned"
SEED             = 0

# --- Recursive refinement: only split modules that still have significant internal structure ---
SPLIT_REFINE       = True
MIN_SPLIT_SIZE     = 6     # modules smaller than this are not split further
Q_SPLIT_THRESHOLD  = 0.35  # a subgraph modularity above this means "internal structure remains"
MAX_SPLIT_DEPTH    = 3     # recursion depth cap
# ====================================================================


def load_terms():
    """Read the JSON files, flatten the rescue fields, and unify into one table."""
    rows = []
    for tag, path in IN_FILES.items():
        for r in json.load(open(path)):
            rescue = r.get("rescue") or {}
            rows.append({
                "term_id":     r["native"],
                "description": r["description"],
                "source":      r["source"],           # BP / MF / CC / KEGG
                "category":    tag,
                "term_size":   r["term_size"],
                "n_gene":      r["intersection_size"],
                "p_value":     r["p_value"],
                "p_adjusted":  r["p_adjusted"],
                "significant": bool(r.get("significant", False)),
                "rescued":     bool(r.get("rescued", False)),
                "rescue_anchor": rescue.get("anchor_native", ""),
                "rescue_kappa":  rescue.get("kappa", np.nan),
                "genes":       sorted(set(r["genes"])),
            })
    df = pd.DataFrame(rows)
    # Deterministic tie-breaking: terms with equal p-values are sorted by term_id. The
    # row order from upstream enrich is affected by set/dict iteration order
    # (PYTHONHASHSEED); unstable sorting would carry that arbitrary order into the
    # kappa matrix column order. Louvain (fixed seed) is sensitive to node order →
    # the module partition would not be reproducible.
    df = (df.sort_values(["p_adjusted", "term_id"], kind="mergesort")
            .drop_duplicates("term_id", keep="first"))
    return df.reset_index(drop=True)


def qc_filter(df):
    """
    Annotate which terms participate in clustering.

    Terms that are too broad (large term_size) or too small (too few genes) do not
    participate in kappa clustering: the former overlap heavily with almost all terms
    and would glue the whole graph into one blob, the latter yield extremely unstable
    kappa. But they are real enrichment results and are **not discarded** — after
    clustering they are uniformly assigned to M00_unassigned; they just do not
    participate in module partitioning or theme naming.

    Returns (clustered, not clustered).
    """
    reason = pd.Series("", index=df.index)
    reason[df["n_gene"] < MIN_INTERSECTION] = f"n_gene<{MIN_INTERSECTION}"
    big = df["term_size"] > MAX_TERM_SIZE
    reason[big & (reason == "")] = f"term_size>{MAX_TERM_SIZE}"
    keep = reason == ""
    return (df[keep].reset_index(drop=True),
            df[~keep].reset_index(drop=True).assign(exclusion_reason=reason[~keep].values))


def kappa_matrix(gene_lists):
    """
    Cohen's kappa similarity matrix (fully vectorized).

    The background N is the gene union of all retained terms, i.e. the "studied gene
    pool", consistent with DAVID's practice of using the user gene list length as the
    background.

        a = |Gi n Gj|,  b = |Gi| - a,  c = |Gj| - a,  d = N - a - b - c
        Po    = (a + d) / N
        Pe    = [(a+b)(a+c) + (c+d)(b+d)] / N^2
        kappa = (Po - Pe) / (1 - Pe)
    """
    universe = sorted({g for gs in gene_lists for g in gs})
    idx = {g: i for i, g in enumerate(universe)}
    N = len(universe)

    M = np.zeros((len(gene_lists), N), dtype=np.int8)
    for i, gs in enumerate(gene_lists):
        M[i, [idx[g] for g in gs]] = 1

    a = (M.astype(np.int32) @ M.T.astype(np.int32)).astype(np.float64)
    size = np.diag(a).copy()
    b = size[:, None] - a
    c = size[None, :] - a
    d = N - a - b - c

    Po = (a + d) / N
    Pe = ((a + b) * (a + c) + (c + d) * (b + d)) / (N ** 2)
    with np.errstate(divide="ignore", invalid="ignore"):
        K = (Po - Pe) / (1 - Pe)
    K[~np.isfinite(K)] = 0.0          # degenerate case Pe==1
    np.fill_diagonal(K, 1.0)
    return (K + K.T) / 2              # remove floating-point asymmetry


def refine(nodes, G, Ksub, depth, log, root):
    """
    Recursive refinement: re-run Louvain on a community; if the subgraph modularity
    Q_sub is still high, the community bundles several independent signals, so accept
    the split and recurse.

    Why not just raise the global resolution: Louvain applies the same resolution to
    all communities, which is unfair to modules of different density. In practice,
    raising the resolution first shatters already-compact modules (kappa≈0.9) while
    large sparse modules still won't split. Q_sub is a per-module local criterion that
    only moves the few modules that need it.

    Fragments smaller than MIN_MODULE_SIZE are not discarded; they are merged into the
    nearest subcluster by mean kappa.
    """
    n = len(nodes)
    H = G.subgraph(nodes)
    if n < MIN_SPLIT_SIZE or depth >= MAX_SPLIT_DEPTH or H.number_of_edges() == 0:
        return [nodes]

    cs = nx.community.louvain_communities(H, weight="weight",
                                          resolution=RESOLUTION, seed=SEED)
    Q = nx.community.modularity(H, cs, weight="weight", resolution=RESOLUTION)
    big = [set(c) for c in cs if len(c) >= MIN_MODULE_SIZE]
    accept = (Q >= Q_SPLIT_THRESHOLD) and (len(big) >= 2)
    log.append({"root_cluster": root, "depth": depth, "n_term": n,
                "Q_sub": round(float(Q), 4), "n_subcluster_ge3": len(big),
                "accepted": accept})
    if not accept:
        return [nodes]

    for f in set(nodes) - set().union(*big):          # merge fragments into the nearest cluster
        big[int(np.argmax([Ksub[f, list(b)].mean() for b in big]))].add(f)

    out = []
    for b in big:
        out += refine(sorted(b), G, Ksub, depth + 1, log, root)
    return out


def run(outdir, go_path=None, kegg_path=None, resolution=None, kappa_edge=None,
        q_split_threshold=None, min_intersection=None, max_term_size=None):
    """Pipeline entry point: override the default Evidencemap/res workspace with
    ``outdir`` and read the GO/KEGG sig-merged JSON from the given paths.
    Any of the clustering knobs (Louvain resolution, kappa edge threshold,
    recursive-split Q threshold, term-size/n_gene gates) that are not None
    override the module defaults for this run. ``main()`` (no-arg) is untouched
    and still usable for standalone runs."""
    global OUTDIR, IN_FILES
    global RESOLUTION, KAPPA_EDGE, Q_SPLIT_THRESHOLD, MIN_INTERSECTION, MAX_TERM_SIZE
    OUTDIR = Path(outdir)
    files = {}
    if go_path and Path(go_path).is_file():
        files["GO"] = Path(go_path)
    if kegg_path and Path(kegg_path).is_file():
        files["KEGG"] = Path(kegg_path)
    if files:
        IN_FILES = files
    if resolution is not None:
        RESOLUTION = resolution
    if kappa_edge is not None:
        KAPPA_EDGE = kappa_edge
    if q_split_threshold is not None:
        Q_SPLIT_THRESHOLD = q_split_threshold
    if min_intersection is not None:
        MIN_INTERSECTION = min_intersection
    if max_term_size is not None:
        MAX_TERM_SIZE = max_term_size
    main()


def main():
    OUTDIR.mkdir(parents=True, exist_ok=True)

    # ---------- 1. Load + annotate ----------
    raw = load_terms()
    df, excluded = qc_filter(raw)
    # Guard: too few clustered terms (<2) cannot build a kappa matrix -> write _NO_THEMES
    # and skip thememiner and downstream stages (gene set too small / no significant terms;
    # run_pipeline and rerun_stages detect _NO_THEMES and skip evidence and beyond)
    if len(df) < 2:
        (OUTDIR / "_NO_THEMES").write_text(
            f"kappa clustering skipped: only {len(df)} terms eligible for clustering (<2), "
            f"cannot build kappa matrix; gene set too small or no significant terms.\n", encoding="utf-8")
        print(f"[skip] only {len(df)} terms eligible for clustering (<2), cannot run kappa clustering -> "
              f"_NO_THEMES written; skipping the rest of thememiner + evidence/geneprioritizer/mechanism")
        return
    print(f"[1] read {len(raw)} terms -> {len(df)} eligible for clustering, "
          f"{len(excluded)} excluded (assigned to M00 later)")
    print(f"    clustered: significant {df['significant'].sum()} / rescued {df['rescued'].sum()}")
    print("    exclusion reasons: " + ", ".join(
        f"{k}: {v}" for k, v in excluded["exclusion_reason"].value_counts().items()))

    # ---------- 2. kappa ----------
    K = kappa_matrix(df["genes"].tolist())
    off = K[np.triu_indices_from(K, k=1)]
    print(f"[2] kappa matrix {K.shape}; term pairs with kappa>={KAPPA_EDGE}: "
          f"{np.mean(off >= KAPPA_EDGE):.2%}")

    # ---------- 3. Build graph (isolated nodes go to M00) ----------
    Koff = K.copy()
    np.fill_diagonal(Koff, -np.inf)
    conn = Koff.max(axis=1) >= KAPPA_EDGE
    # Guard: >=2 clustered terms but all pairwise kappa below the edge threshold -> all
    # isolated; 0 nodes after graph building would make louvain return empty communities
    # (sz[0] IndexError). Treated the same as the <2-term case: write _NO_THEMES and skip
    # thememiner and downstream stages.
    if not conn.any():
        (OUTDIR / "_NO_THEMES").write_text(
            f"kappa clustering skipped: all {len(df)} terms pairwise kappa below "
            f"{KAPPA_EDGE}, no edges to build.\n", encoding="utf-8")
        print(f"[skip] all {len(df)} terms isolated (kappa edge threshold {KAPPA_EDGE}) "
              f"-> _NO_THEMES written; skipping the rest of thememiner + evidence/geneprioritizer/mechanism")
        return
    Ksub = K[np.ix_(conn, conn)]
    A = np.where(Ksub >= KAPPA_EDGE, Ksub, 0.0)
    np.fill_diagonal(A, 0.0)
    G = nx.from_numpy_array(A)
    print(f"[3] graph: {G.number_of_nodes()} nodes / {G.number_of_edges()} edges; "
          f"{(~conn).sum()} isolated terms go to M00")

    # ---------- 4. Louvain + resolution stability ----------
    scan = []
    for res in RESOLUTION_SCAN:
        cs = nx.community.louvain_communities(G, weight="weight",
                                              resolution=res, seed=SEED)
        sz = sorted((len(c) for c in cs), reverse=True)
        scan.append({"resolution": res, "n_cluster": len(sz),
                     "n_cluster_ge3": sum(s >= MIN_MODULE_SIZE for s in sz),
                     "n_term_covered": sum(s for s in sz if s >= MIN_MODULE_SIZE),
                     "max_size": sz[0],
                     "modularity": nx.community.modularity(
                         G, cs, weight="weight", resolution=res)})
    pd.DataFrame(scan).to_csv(OUTDIR / "01_resolution_scan.csv", index=False)

    comms = nx.community.louvain_communities(G, weight="weight",
                                             resolution=RESOLUTION, seed=SEED)
    Q = nx.community.modularity(G, comms, weight="weight", resolution=RESOLUTION)
    print(f"[4] Louvain res={RESOLUTION}: {len(comms)} clusters, modularity Q={Q:.3f}")
    print("    resolution stability " + " | ".join(
        f"res{r['resolution']}:{r['n_cluster_ge3']} clusters" for r in scan))

    # ---------- 4b. Recursive refinement ----------
    split_log = []
    if SPLIT_REFINE:
        final_comms = []
        for ri, c in enumerate(sorted(comms, key=len, reverse=True), start=1):
            final_comms += refine(sorted(c), G, Ksub, 0, split_log, f"L0_{ri}")
        n_split = sum(1 for r in split_log if r["accepted"])
        print(f"[4b] recursive refinement: {len(comms)} -> {len(final_comms)} clusters"
              f" ({n_split} splits accepted, Q_sub threshold {Q_SPLIT_THRESHOLD})")
        for r in split_log:
            if r["accepted"]:
                print(f"     split {r['root_cluster']} depth{r['depth']} "
                      f"n={r['n_term']} Q_sub={r['Q_sub']} -> {r['n_subcluster_ge3']} subclusters")
        comms = final_comms
        pd.DataFrame(split_log).to_csv(OUTDIR / "01_split_log.csv", index=False)

    lab = np.zeros(len(df), dtype=int)
    pos = np.where(conn)[0]
    for ci, c in enumerate(comms, start=1):
        lab[pos[list(c)]] = ci
    df["raw_cluster"] = lab

    sizes = df["raw_cluster"].value_counts()
    small = sizes[(sizes.index != 0) & (sizes < MIN_MODULE_SIZE)].index
    df.loc[df["raw_cluster"].isin(small), "raw_cluster"] = 0
    print(f"[5] {len(small)} clusters with size<{MIN_MODULE_SIZE} merged into M00")

    # ---------- 5. Name modules ordered by most significant p-value ----------
    order = (df[df["raw_cluster"] != 0].groupby("raw_cluster")["p_adjusted"]
             .min().sort_values().index.tolist())
    # Guard: no valid module after kappa clustering (all terms merged into M00) -> write
    # _NO_THEMES and skip downstream (all pairwise kappa below the edge threshold, no
    # connected communities; run_pipeline detects _NO_THEMES and skips evidence and beyond)
    if not order:
        (OUTDIR / "_NO_THEMES").write_text(
            "kappa clustering skipped: no valid module after clustering (all pairwise kappa "
            "below the threshold, everything merged into M00); "
            "gene set terms too broad / no significant clustering.\n", encoding="utf-8")
        print("[skip] kappa clustering produced no valid module (all merged into M00) -> "
              "_NO_THEMES written; skipping the rest of thememiner + evidence/geneprioritizer/mechanism")
        return
    mapping = {c: f"M{i + 1:02d}" for i, c in enumerate(order)}
    mapping[0] = UNASSIGNED_LABEL
    df["module"] = df["raw_cluster"].map(mapping)

    # ---------- 6. Merge non-clustered terms into M00 ----------
    df["clustering_eligible"] = True
    df["exclusion_reason"] = ""
    excluded["module"] = "M00_unassigned"
    excluded["clustering_eligible"] = False
    full = pd.concat([df, excluded], ignore_index=True)
    print(f"[6] {len(excluded)} non-clustered terms merged into M00 -> "
          f"M00 has {(full['module'] == 'M00_unassigned').sum()} terms total "
          f"(of which {full[full['module'] == 'M00_unassigned']['significant'].sum()} are significant)")

    # ---------- 7. Output ----------
    with gzip.open(OUTDIR / "01_kappa_matrix.csv.gz", "wt") as fh:
        pd.DataFrame(K, index=df["term_id"], columns=df["term_id"]).to_csv(
            fh, float_format="%.4f")

    out = full.copy()
    out["genes"] = out["genes"].apply("/".join)
    cols = ["module", "term_id", "description", "source", "category", "term_size",
            "n_gene", "p_value", "p_adjusted", "significant", "rescued",
            "clustering_eligible", "exclusion_reason",
            "rescue_anchor", "rescue_kappa", "genes"]
    out[cols].sort_values(["module", "clustering_eligible", "p_adjusted"],
                          ascending=[True, False, True]).to_csv(
        OUTDIR / "01_term_table.csv", index=False)

    excl_out = excluded.copy()
    excl_out["genes"] = excl_out["genes"].apply("/".join)
    excl_out[["term_id", "description", "source", "term_size", "n_gene",
              "p_adjusted", "significant", "exclusion_reason"]].sort_values(
        ["exclusion_reason", "term_size"], ascending=[True, False]).to_csv(
        OUTDIR / "01_not_clustered_terms.csv", index=False)

    rows = []
    kpos = {t: i for i, t in enumerate(df["term_id"])}
    for m, g in full.groupby("module"):
        elig = g[g["clustering_eligible"]]
        ii = [kpos[t] for t in elig["term_id"]]
        sub = K[np.ix_(ii, ii)]
        intra = sub[np.triu_indices_from(sub, k=1)]
        rows.append({
            "module": m, "n_term": len(g),
            "n_clustered": len(elig),
            "n_not_clustered": int((~g["clustering_eligible"]).sum()),
            "n_significant": int(g["significant"].sum()),
            "n_rescued": int(g["rescued"].sum()),
            "sources": ",".join(f"{k}:{v}" for k, v in g["source"].value_counts().items()),
            "has_kegg": bool((g["source"] == "KEGG").any()),
            "best_p_adjusted": g["p_adjusted"].min(),
            "n_gene_union": len({x for gs in g["genes"] for x in gs}),
            "mean_intra_kappa": float(np.mean(intra)) if len(intra) else np.nan,
            "top_term": g.sort_values("p_adjusted")["description"].iloc[0],
        })
    summ = (pd.DataFrame(rows)
            .sort_values("module", key=lambda s: s.replace(UNASSIGNED_LABEL, "M99")))
    summ.to_csv(OUTDIR / "01_module_summary.csv", index=False)

    # ---------- 8. Heatmap (only the clustered terms are plotted) ----------
    ordv = df.sort_values(["module", "p_adjusted"]).index.values
    fig, ax = plt.subplots(figsize=(9.5, 8.5))
    im = ax.imshow(K[np.ix_(ordv, ordv)], cmap="YlGnBu", vmin=0, vmax=1,
                   interpolation="nearest")
    mods = df.loc[ordv, "module"].values
    bounds = np.where(mods[:-1] != mods[1:])[0] + 0.5
    for b in bounds:
        ax.axhline(b, color="crimson", lw=0.5)
        ax.axvline(b, color="crimson", lw=0.5)
    edges = np.concatenate([[0], bounds, [len(ordv)]])
    ax.set_xticks([])
    ax.set_yticks([(edges[i] + edges[i + 1]) / 2 for i in range(len(edges) - 1)])
    ax.set_yticklabels(pd.unique(mods), fontsize=7)
    ax.set_title(f"kappa similarity | {len(df)} GO+KEGG terms | "
                 f"{summ['module'].nunique() - 1} modules | Q={Q:.3f}", fontsize=10)
    fig.colorbar(im, ax=ax, shrink=0.7, label="kappa")
    fig.tight_layout()
    fig.savefig(OUTDIR / "01_kappa_heatmap.png", dpi=180)

    n_mod = summ["module"].nunique() - 1
    m00 = full["module"] == UNASSIGNED_LABEL
    print(f"\n[OK] {n_mod} modules + M00({m00.sum()} terms = "
          f"{(m00 & full['clustering_eligible']).sum()} isolated + "
          f"{(m00 & ~full['clustering_eligible']).sum()} not clustered)")
    print(summ.drop(columns=["n_rescued", "has_kegg"]).to_string(index=False, max_colwidth=38))


if __name__ == "__main__":
    main()
