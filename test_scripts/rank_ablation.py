#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Fig. 2d candidate-ranking ablation: how much does the PPI network leg add?

Fixes the same 2,269 candidate genes, keeps the evidence leg and the
expression leg unchanged, and swaps ONLY the network leg of the three-way
RRA (same RRA implementation as gene_rank.py):

  A  baseline    : current rule — keep undirected gene pairs with PPI score
                   >= 0.5 (deduplicated), network signal = degree
  B  theme-only  : ignore PPI scores entirely — any other candidate gene
                   sharing at least one theme counts as a neighbour
                   (signal = theme co-membership degree)
  C  ppi-weighted: same deduplicated undirected pairs but keep ALL returned
                   edges, signal = sum of PPI scores per pair (weighted degree)
  D  no-network  : network leg dropped — two-way RRA over evidence+expression

Outputs (in this folder):
  rank_ablation_summary.csv   per-gene rank under all four schemes
  rank_ablation_top20.csv     top-20 per scheme
  rank_ablation_report.txt    top-20 lists, tracked genes, agreement stats
"""

import csv
import math
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE / "GenePrioritizer_Agent" / "3_Gene_Rank"
PPI_TSV = HERE / "GenePrioritizer_Agent" / "1_Gene_PPI" / "all_themes" / "all_themes_ppi_edges.tsv"
STAGE2 = OUT / "stage2_final_ranking.csv"
DEG_PPI = 0.5

TRACKED = ["BnaWRKY40.C06", "BnaERF96.C09", "BnaWRKY33.C04"]


# ---- RRA (verbatim port of gene_rank.py) --------------------------------
def _betainc_regularised(a: float, b: float, x: float) -> float:
    if x <= 0.0:
        return 0.0
    if x >= 1.0:
        return 1.0
    lbeta = math.lgamma(a) + math.lgamma(b) - math.lgamma(a + b)
    front = math.exp(a * math.log(x) + b * math.log(1.0 - x) - lbeta)
    if x > (a + 1.0) / (a + b + 2.0):
        return 1.0 - _betainc_regularised(b, a, 1.0 - x)
    tiny = 1e-30
    f, c, d = 1.0, 1.0, 0.0
    for i in range(0, 300):
        m = i // 2
        if i == 0:
            num = 1.0
        elif i % 2 == 0:
            num = (m * (b - m) * x) / ((a + 2.0 * m - 1.0) * (a + 2.0 * m))
        else:
            num = -((a + m) * (a + b + m) * x) / ((a + 2.0 * m) * (a + 2.0 * m + 1.0))
        d = 1.0 + num * d
        if abs(d) < tiny:
            d = tiny
        d = 1.0 / d
        c = 1.0 + num / c
        if abs(c) < tiny:
            c = tiny
        f *= c * d
        if abs(1.0 - c * d) < 1e-12:
            break
    return front * (f - 1.0) / a


def beta_cdf(k: int, m: int, x: float) -> float:
    return _betainc_regularised(float(k), float(m - k + 1), x)


def rra_score(norm_ranks):
    m = len(norm_ranks)
    sr = sorted(norm_ranks)
    rho, best_k = 1.0, 1
    for k in range(1, m + 1):
        p = beta_cdf(k, m, sr[k - 1])
        if p < rho:
            rho, best_k = p, k
    return rho, best_k


def rank_desc(values, tiebreak):
    """Rank 1 = largest value, average rank for ties (as gene_rank.py)."""
    n = len(values)
    order = sorted(range(n), key=lambda i: (-values[i], tiebreak[i]))
    ranks = [0.0] * n
    i = 0
    while i < n:
        j = i
        while j + 1 < n and values[order[j + 1]] == values[order[i]]:
            j += 1
        avg = (i + 1 + j + 1) / 2.0
        for k in range(i, j + 1):
            ranks[order[k]] = avg
        i = j + 1
    return ranks


# ---- inputs --------------------------------------------------------------
def main():
    # candidates + fixed evidence / expression signals (from the published
    # stage2 file, so all four schemes share byte-identical legs A/B/C/D)
    cands, disp, ev, expr = [], {}, [], []
    pub_rank = {}
    with STAGE2.open(encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            g = r["gene_id"]
            cands.append(g)
            disp[g] = r["display_id"] or g
            ev.append(float(r["evidence_raw"]))
            expr.append(float(r["expression_raw"]))
            pub_rank[g] = int(r["rank"])
    n = len(cands)
    assert n == 2269, f"expected 2269 candidates, got {n}"

    # PPI edge table -> theme membership, thresholded pairs, weighted pairs
    theme_members = defaultdict(set)
    pairs_bin = set()          # A: score >= 0.5, deduplicated
    wsum = defaultdict(float)  # C: accumulate PPI score per undirected pair
    with PPI_TSV.open(encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            a, b, s = r["gene1"], r["gene2"], float(r["score"])
            theme_members[r["theme_id"]].add(a)
            theme_members[r["theme_id"]].add(b)
            if a == b:
                continue
            key = (a, b) if a < b else (b, a)
            if s >= DEG_PPI:
                pairs_bin.add(key)
            wsum[key] += s

    deg_a = defaultdict(int)   # A: binary degree
    sig_c = defaultdict(float)  # C: weighted degree (sum over unique pairs)
    for a, b in pairs_bin:
        deg_a[a] += 1
        deg_a[b] += 1
    for (a, b), w in wsum.items():
        sig_c[a] += w
        sig_c[b] += w

    deg_b = defaultdict(int)   # B: theme co-membership degree
    for members in theme_members.values():
        ms = sorted(members)
        for i, a in enumerate(ms):
            for b in ms[i + 1:]:
                deg_b[a] += 1
                deg_b[b] += 1

    sig_a = [deg_a.get(g, 0) for g in cands]
    sig_b = [deg_b.get(g, 0) for g in cands]
    sig_c = [sig_c.get(g, 0.0) for g in cands]

    r_ev = rank_desc(ev, cands)
    r_ex = rank_desc(expr, cands)
    r_a = rank_desc([float(v) for v in sig_a], cands)
    r_b = rank_desc([float(v) for v in sig_b], cands)
    r_c = rank_desc(sig_c, cands)

    def aggregate(legs):
        m = len(legs)
        rows = []
        for i, g in enumerate(cands):
            rs = [legs[i] for legs in legs]
            mean_r = sum(rs) / m
            nr = [r / n for r in rs]
            rho, _ = rra_score(nr)
            rows.append((g, min(rho * m, 1.0), mean_r))
        rows.sort(key=lambda t: (t[1], t[2], t[0]))
        rank = {g: i + 1 for i, (g, _, _) in enumerate(rows)}
        return rank, rows

    rank_a, rows_a = aggregate([r_ev, r_a, r_ex])
    rank_b, rows_b = aggregate([r_ev, r_b, r_ex])
    rank_c, rows_c = aggregate([r_ev, r_c, r_ex])
    rank_d, rows_d = aggregate([r_ev, r_ex])

    # sanity: scheme A must reproduce the published stage2 ranking exactly
    mism = [g for g in cands if rank_a[g] != pub_rank[g]]
    if mism:
        print(f"WARNING: scheme A differs from published stage2 for {len(mism)} genes")

    # ---- per-gene table --------------------------------------------------
    with (HERE / "rank_ablation_summary.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["gene_id", "display_id", "rank_A_baseline", "rank_B_theme_only",
                    "rank_C_ppi_weighted", "rank_D_no_network",
                    "shift_A_vs_B", "shift_A_vs_C", "shift_A_vs_D",
                    "degree_ppi0.5", "theme_degree", "ppi_weight_sum",
                    "evidence_raw", "expression_raw"])
        for i, g in enumerate(cands):
            ra, rb, rc, rd = (rank_a[g], rank_b[g], rank_c[g], rank_d[g])
            w.writerow([g, disp[g], ra, rb, rc, rd,
                        rb - ra, rc - ra, rd - ra,
                        sig_a[i], sig_b[i], round(sig_c[i], 6),
                        ev[i], expr[i]])

    # ---- top-20 table ----------------------------------------------------
    with (HERE / "rank_ablation_top20.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["rank", "A_baseline", "B_theme_only", "C_ppi_weighted", "D_no_network"])
        names_a = [disp[g] for g, _, _ in rows_a[:20]]
        names_b = [disp[g] for g, _, _ in rows_b[:20]]
        names_c = [disp[g] for g, _, _ in rows_c[:20]]
        names_d = [disp[g] for g, _, _ in rows_d[:20]]
        for k in range(20):
            w.writerow([k + 1, names_a[k], names_b[k], names_c[k], names_d[k]])

    # ---- report ----------------------------------------------------------
    def spearman(xs, ys):
        n_ = len(xs)
        mx = sum(xs) / n_
        my = sum(ys) / n_
        num = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
        den = math.sqrt(sum((x - mx) ** 2 for x in xs) * sum((y - my) ** 2 for y in ys))
        return num / den

    lines = []
    log = lines.append
    log("Fig. 2d ablation — PPI network leg vs theme membership only")
    log(f"candidates: {n} (fixed) | evidence & expression legs fixed | "
        f"RRA identical to gene_rank.py")
    log(f"PPI rule check: score>={DEG_PPI} unique undirected pairs = {len(pairs_bin)}, "
        f"nodes = {len(deg_a)} (run_summary.txt: 15351 edges / 1644 nodes)")
    log(f"theme co-membership: {len(theme_members)} themes, "
        f"{sum(len(v) for v in theme_members.values())} slots, "
        f"union {len(set().union(*theme_members.values()))} genes")
    log("")
    for name, rows in (("A baseline (PPI>=0.5 degree)", rows_a),
                       ("B theme-membership degree only", rows_b),
                       ("C PPI-weighted degree", rows_c),
                       ("D no network leg (ev+expr)", rows_d)):
        log(f"--- top 20 | {name} ---")
        for k, (g, p, _) in enumerate(rows[:20]):
            log(f"{k + 1:>4}  {disp[g]:22}  rra_p={p:.3e}")
        log("")

    log("--- tracked genes ---")
    log(f"{'gene':22} {'A':>6} {'B':>6} {'C':>6} {'D':>6}")
    for t in TRACKED:
        g = next((c for c in cands if disp[c] == t), None)
        if g is None:
            log(f"{t:22}  NOT FOUND")
            continue
        log(f"{t:22} {rank_a[g]:>6} {rank_b[g]:>6} {rank_c[g]:>6} {rank_d[g]:>6}")
    log("")

    ra = [rank_a[g] for g in cands]
    for name, rk in (("B theme-only", rank_b), ("C ppi-weighted", rank_c),
                     ("D no-network", rank_d)):
        rb = [rk[g] for g in cands]
        top20_a = {g for g in cands if rank_a[g] <= 20}
        top20_x = {g for g in cands if rk[g] <= 20}
        log(f"A vs {name}: spearman={spearman(ra, rb):.4f} | "
            f"top20 overlap={len(top20_a & top20_x)}/20")
    log("")
    shifts = sorted(((disp[g], rank_a[g], rank_b[g]) for g in cands),
                    key=lambda t: -abs(t[2] - t[1]))
    log("--- A vs B: 15 largest rank shifts (gene, rankA, rankB) ---")
    for nm, x, y in shifts[:15]:
        log(f"{nm:22} {x:>6} {y:>6}  ({y - x:+d})")
    log("")
    sig = sum(1 for _, p, _ in rows_a if p < 0.05)
    log(f"RRA p<0.05: A={sig} genes")
    (HERE / "rank_ablation_report.txt").write_text("\n".join(lines) + "\n",
                                                   encoding="utf-8")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
