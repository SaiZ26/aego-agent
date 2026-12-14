#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Step 2 | Intra-module redundancy removal, selecting core terms (scheme 2A: greedy maximum independent set)
=========================================================================================================
Input: step1's results/01_term_table.csv + results/01_kappa_matrix.csv.gz
Output:
    results/02_core_terms.csv           core terms retained per module
    results/02_module_core_summary.csv  module -> core terms one-line summary
    results/02_redundancy_dropped.csv   dropped terms and their representatives (traceable)

Method
------
Traverse candidate terms within a module in descending score order, trying to add each to
the core set: skip if kappa with any already-selected core term > KAPPA_REDUNDANT, otherwise
keep it. This guarantees **all pairwise kappa within the core set are below the threshold** —
which clusterProfiler::simplify()'s local-neighbor criterion cannot do (a chain A-B-C keeps
both A and C).

Three key rules
---------------
1. Core terms must in principle be significant. Rescued (non-significant) terms support the
   module structure in step1, but must not represent the module when naming themes;
   otherwise statistically unjustified terms would end up in conclusions. Only when a module
   has no significant term at all, rescued terms are enabled with a downgrade flag.
2. Scoring uses the composite score -log10(padj) x log2(1+relative fold enrichment). Sorting
   by padj alone systematically favors broad terms with many genes; sorting by fold enrichment
   alone favors small terms with 3 genes.
3. Two-tier thresholds: kappa>=0.30 puts terms in the same module (step1); kappa>0.50 means
   "the same thing" (this step). The two tiers differ intentionally — same module != synonym.
"""

import gzip
from pathlib import Path

import numpy as np
import pandas as pd

# ============================== CONFIG ==============================
# Consistent with step1/step3: anchored to Evidencemap/res/thememiner_agent (consumed by the Evidence Agent)
_RES = Path(__file__).resolve().parent.parent / "Evidencemap" / "res"
OUTDIR = _RES / "thememiner_agent"
TERM_TABLE   = OUTDIR / "01_term_table.csv"
KAPPA_MATRIX = OUTDIR / "01_kappa_matrix.csv.gz"

KAPPA_REDUNDANT = 0.50   # kappa threshold for "the same thing" within a module
N_CORE_MAX      = 5      # cap on core terms per module (4-6 is sensible; too many dilutes the theme)
CORE_MUST_BE_SIG = True  # core terms must be significant; auto-downgrade when a module has none
ENSURE_KEGG     = True   # when a module has significant KEGG but the core set missed it, add a non-redundant one
SCORE_MODE      = "composite"   # composite | padj | fe
UNASSIGNED      = "M00_unassigned"
# ====================================================================


def compute_score(df):
    """
    Composite score.
    Relative fold enrichment relFE ∝ n_gene / term_size (the query gene count divided by
    the background genome size is the same constant for all terms, so it cancels out when
    comparing/ranking), then divided by the median for dimensionless scaling.
    """
    ratio = df["n_gene"] / df["term_size"]
    rel_fe = ratio / ratio.median()
    neglog = -np.log10(df["p_adjusted"].clip(lower=1e-300))
    if SCORE_MODE == "padj":
        score = neglog
    elif SCORE_MODE == "fe":
        score = rel_fe
    else:
        score = neglog * np.log2(1 + rel_fe)
    return score, rel_fe


def greedy_independent_set(sub, K, kappa_cut, n_max):
    """Greedy selection in descending score order of terms with pairwise kappa <= kappa_cut."""
    keep, dropped = [], []
    for tid in sub.sort_values("score", ascending=False)["term_id"]:
        if not keep:
            keep.append(tid)
            continue
        sims = K.loc[tid, keep]
        if sims.max() > kappa_cut:
            rep = sims.idxmax()
            dropped.append({"term_id": tid, "represented_by": rep,
                            "kappa_with_rep": round(float(sims.max()), 4)})
        elif len(keep) < n_max:
            keep.append(tid)
        else:
            dropped.append({"term_id": tid, "represented_by": "",
                            "kappa_with_rep": np.nan})
    return keep, dropped


def run(outdir, kappa_redundant=None, n_core_max=None):
    """Pipeline entry point: read step1 outputs from ``outdir`` and write step2
    outputs there. Re-derives the OUTDIR-derived path constants, and optionally
    overrides the in-module redundancy threshold / core-term cap for this run."""
    global OUTDIR, TERM_TABLE, KAPPA_MATRIX, KAPPA_REDUNDANT, N_CORE_MAX
    OUTDIR = Path(outdir)
    TERM_TABLE = OUTDIR / "01_term_table.csv"
    KAPPA_MATRIX = OUTDIR / "01_kappa_matrix.csv.gz"
    if kappa_redundant is not None:
        KAPPA_REDUNDANT = kappa_redundant
    if n_core_max is not None:
        N_CORE_MAX = n_core_max
    main()


def main():
    df = pd.read_csv(TERM_TABLE)
    with gzip.open(KAPPA_MATRIX, "rt") as fh:
        K = pd.read_csv(fh, index_col=0)
    K.index = K.index.astype(str); K.columns = K.columns.astype(str)

    df["score"], df["rel_fold_enrichment"] = compute_score(df)

    core_rows, drop_rows, notes = [], [], []
    for module, g in df.groupby("module"):
        # Terms that did not participate in clustering have no kappa values, cannot enter
        # the greedy flow, and are recorded directly as non-core
        elig = g[g.get("clustering_eligible", True).astype(bool)]
        for r in g[~g["term_id"].isin(elig["term_id"])].itertuples():
            drop_rows.append({"module": module, "term_id": r.term_id,
                              "drop_reason": f"not_clustered({r.exclusion_reason})",
                              "represented_by": "", "kappa_with_rep": np.nan})

        # --- Candidate pool: prefer significant terms only ---
        cand = elig[elig["significant"]] if CORE_MUST_BE_SIG else elig
        degraded = False
        if len(cand) == 0:
            cand, degraded = elig, True    # no significant terms; downgrade to rescued
        if len(cand) == 0:
            notes.append({"module": module, "degraded_to_rescued": False,
                          "kegg_rule_applied": False})
            continue

        keep, dropped = greedy_independent_set(cand, K, KAPPA_REDUNDANT, N_CORE_MAX)

        # --- Optional: ensure KEGG evidence is not lost ---
        kegg_added = ""
        if ENSURE_KEGG:
            kegg = cand[(cand["source"] == "KEGG") & (~cand["term_id"].isin(keep))]
            if len(kegg) and not (cand[cand["term_id"].isin(keep)]["source"] == "KEGG").any():
                best = kegg.sort_values("score", ascending=False).iloc[0]
                if K.loc[best["term_id"], keep].max() <= KAPPA_REDUNDANT:
                    keep.append(best["term_id"])
                    kegg_added = best["term_id"]
                    dropped = [d for d in dropped if d["term_id"] != best["term_id"]]

        # Rescued terms excluded from the candidate pool are also recorded as dropped
        for tid in elig.loc[~elig["term_id"].isin(cand["term_id"]), "term_id"]:
            sims = K.loc[tid, keep]
            drop_rows.append({"module": module, "term_id": tid,
                              "drop_reason": "not_significant",
                              "represented_by": sims.idxmax(),
                              "kappa_with_rep": round(float(sims.max()), 4)})
        for d in dropped:
            d.update({"module": module,
                      "drop_reason": "redundant" if d["represented_by"] else "over_n_core_max"})
            drop_rows.append(d)

        sel = elig[elig["term_id"].isin(keep)].copy()
        sel["core_rank"] = sel["score"].rank(ascending=False, method="first").astype(int)
        sel["core_via_kegg_rule"] = sel["term_id"] == kegg_added
        core_rows.append(sel)
        notes.append({"module": module, "degraded_to_rescued": degraded,
                      "kegg_rule_applied": bool(kegg_added)})

    core = pd.concat(core_rows).sort_values(
        ["module", "core_rank"], key=lambda s: s.replace(UNASSIGNED, "M99"))
    dropped_df = pd.DataFrame(drop_rows)
    notes = pd.DataFrame(notes)

    keep_cols = ["module", "core_rank", "term_id", "description", "source",
                 "term_size", "n_gene", "p_adjusted", "rel_fold_enrichment",
                 "score", "significant", "rescued", "core_via_kegg_rule", "genes"]
    core = core[[c for c in keep_cols if c in core.columns] +
                [c for c in core.columns if c not in keep_cols]]
    core[keep_cols].to_csv(OUTDIR / "02_core_terms.csv", index=False)
    dropped_df.to_csv(OUTDIR / "02_redundancy_dropped.csv", index=False)

    summ = []
    for m, g in core.groupby("module"):
        allg = df[df["module"] == m]
        gene_union = sorted({x for s in g["genes"] for x in str(s).split("/")})
        n = notes[notes["module"] == m].iloc[0]
        summ.append({
            "module": m,
            "n_term_total": len(allg),
            "n_core": len(g),
            "compression": f"{len(allg)}->{len(g)}",
            "core_sources": ",".join(f"{k}:{v}" for k, v in g["source"].value_counts().items()),
            "best_p_adjusted": g["p_adjusted"].min(),
            "n_core_gene": len(gene_union),
            "degraded_to_rescued": bool(n["degraded_to_rescued"]),
            "core_terms": " | ".join(g.sort_values("core_rank")["description"]),
        })
    summ = (pd.DataFrame(summ)
            .sort_values("module", key=lambda s: s.replace(UNASSIGNED, "M99")))
    summ.to_csv(OUTDIR / "02_module_core_summary.csv", index=False)

    print(f"[OK] {len(df)} terms -> {len(core)} core terms across {core['module'].nunique()} modules")
    nc = dropped_df["drop_reason"].str.startswith("not_clustered").sum()
    print(f"     compression {len(core) / len(df):.1%}; "
          f"redundancy removed {(dropped_df['drop_reason'] == 'redundant').sum()}, "
          f"not significant {(dropped_df['drop_reason'] == 'not_significant').sum()}, "
          f"over cap {(dropped_df['drop_reason'] == 'over_n_core_max').sum()}, "
          f"not clustered ({nc}, all in M00)")
    if summ["degraded_to_rescued"].any():
        bad = summ.loc[summ["degraded_to_rescued"], "module"].tolist()
        print(f"     [!] modules with no significant terms, downgraded to rescued: {bad}")
    print()
    print(summ[["module", "compression", "n_core", "core_sources", "core_terms"]]
          .to_string(index=False, max_colwidth=95))


if __name__ == "__main__":
    main()
