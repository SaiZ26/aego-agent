#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Scheme 3 (scheme three) -- connectivity-ranked network leg + three-way RRA.

Copy of scheme_1_pipeline.py with ONE change: the network leg is ranked by
plain gene connectivity (degree on the symmetrised graph) instead of the
RWR permutation z-score. Everything else — data loading, rank conventions,
the RRA aggregation of stage 2 — is kept byte-compatible with scheme 1 so
the two schemes differ ONLY in what the network leg rewards:

    scheme 1  rwr_z  = global topological proximity to the evidence-weighted
                       seed distribution, hub-corrected by a degree-preserving
                       null (rewards unexpectedly-well-positioned genes)
    scheme 3  degree = number of interaction partners (connectivity;
                       rewards hubs directly)

Stage 1 — network ranking by connectivity (computed FIRST, written first)
    Network    : (default symmetrised) graph from directed_network_all.tsv.
    Connectivity: degree = number of distinct interaction partners (on this
                 file, weighted and unique-edge degree coincide because the
                 edge list contains no duplicated undirected pairs).
    Ranking    : degree descending; ties broken by k-coreness then gene_id
                 (deterministic; no permutation null is needed).
    Output     : stage1_network_ranking.csv — every candidate gene with its
                 network rank, degree (main indicator), coreness.

Stage 2 — the other analyses (only after stage 1 is done) — UNCHANGED vs s1
    Three rank lists over ALL candidate genes:
        evidence    = final_score                (descending)
        network     = degree from stage 1        (descending; not-in-network -> 0)
        expression  = |logFC|                     (descending; no DE record -> 0)
    RRA (Kolde et al. 2012): normalised ranks r in (0,1]; the k-th order
    statistic under the null follows Beta(k, m-k+1); rho = min_k CDF value,
    p = min(rho * m, 1) Bonferroni-corrected. A gene needs to be
    consistently top across lists — (1, n, n) gets NO significance.

Genes absent from the network (or the DE table) keep the conservative
bottom-of-list convention (signal = 0), and both gaps are reported as
in_network / has_de flags so nothing is silently imputed.

CLI
    python scheme_3_pipeline.py                       # all genes
    python scheme_3_pipeline.py --top-n 100           # cap the pool
Output: a-score/result/test/<agent>/      (results land directly in the step directory; no scheme_3 subfolder is created)
    stage1_network_ranking.csv, stage2_final_ranking.csv, run_summary.txt
"""

from __future__ import annotations

import argparse
import math
from pathlib import Path
from typing import Dict, List, Sequence, Tuple

from v2f_io import (Signals, load_network, load_signals, project_root,
                    result_dir, write_csv)

# ==========================================================================
# graph structures (identical to scheme 1)
# ==========================================================================
def build_adjacency(nodes: Sequence[str], edges: Sequence[Tuple[str, str]],
                    directed: bool = False) -> Dict[int, Dict[int, float]]:
    """Adjacency as {i: {j: w}}. Undirected by default: regulatory direction is
    about causality, but connectivity counts partners in both directions."""
    idx = {g: i for i, g in enumerate(nodes)}
    adj: Dict[int, Dict[int, float]] = {i: {} for i in range(len(nodes))}
    for a, b in edges:
        i, j = idx.get(a), idx.get(b)
        if i is None or j is None or i == j:
            continue
        adj[i][j] = adj[i].get(j, 0.0) + 1.0
        if not directed:
            adj[j][i] = adj[j].get(i, 0.0) + 1.0
    return adj


def degrees(adj: Dict[int, Dict[int, float]]) -> List[float]:
    return [sum(adj[i].values()) for i in range(len(adj))]


def k_core(adj: Dict[int, Dict[int, float]]) -> List[int]:
    """k-core index per node (peeling algorithm on the unweighted graph)."""
    n = len(adj)
    deg = [len(adj[i]) for i in range(n)]
    core = [0] * n
    alive = [True] * n
    order = sorted(range(n), key=lambda i: deg[i])
    k = 0
    remaining = set(range(n))
    while remaining:
        # find current minimum degree among alive nodes
        k = max(k, min(deg[i] for i in remaining))
        # peel everything at or below k
        changed = True
        while changed:
            changed = False
            for i in list(remaining):
                if deg[i] <= k:
                    core[i] = k
                    alive[i] = False
                    remaining.discard(i)
                    for j in adj[i]:
                        if alive[j]:
                            deg[j] -= 1
                    changed = True
    return core


# ==========================================================================
# ranking + RRA (identical to scheme 1)
# ==========================================================================
def rank_desc(values: Sequence[float], tiebreak: Sequence[str]) -> List[float]:
    """Rank 1 = largest value. Ties get the AVERAGE rank (important: WRKY8
    homoeolog copies with identical evidence text must not be split
    arbitrarily)."""
    n = len(values)
    order = sorted(range(n), key=lambda i: (-values[i], tiebreak[i]))
    ranks = [0.0] * n
    i = 0
    while i < n:
        j = i
        while j + 1 < n and values[order[j + 1]] == values[order[i]]:
            j += 1
        avg = (i + 1 + j + 1) / 2.0          # average of 1-based positions
        for k in range(i, j + 1):
            ranks[order[k]] = avg
        i = j + 1
    return ranks


def _betainc_regularised(a: float, b: float, x: float) -> float:
    """Regularised incomplete beta I_x(a,b) via continued fraction (Lentz).
    Used as the Beta CDF; a,b are small integers here so this is exact enough."""
    if x <= 0.0:
        return 0.0
    if x >= 1.0:
        return 1.0
    lbeta = math.lgamma(a) + math.lgamma(b) - math.lgamma(a + b)
    front = math.exp(a * math.log(x) + b * math.log(1.0 - x) - lbeta)
    # use the symmetry relation for better convergence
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
    """P(Beta(k, m-k+1) <= x) — the k-th order statistic of m uniforms."""
    return _betainc_regularised(float(k), float(m - k + 1), x)


def rra_score(norm_ranks: Sequence[float]) -> tuple:
    """Return (rho, best_k). norm_ranks are in (0,1], one per list."""
    m = len(norm_ranks)
    sr = sorted(norm_ranks)
    rho, best_k = 1.0, 1
    for k in range(1, m + 1):
        p = beta_cdf(k, m, sr[k - 1])
        if p < rho:
            rho, best_k = p, k
    return rho, best_k


# ==========================================================================
# stage 1 — connectivity ranking over the whole graph (no RWR, no null)
# ==========================================================================
def stage1_network(sig: Signals, directed: bool,
                   log=print) -> List[dict]:
    if not sig.network_path:
        # Network edge table missing (e.g. PPI not run): the network leg is unavailable as a
        # whole; emit all-zero rows to keep the stage1 artifacts complete, and stage2 drops
        # this leg (excluded from RRA).
        log("[stage1] no network file — network leg unavailable, "
            "all degrees set to 0")
        rows = [{"gene_id": g, "display_id": sig.display_ids[i],
                 "degree": 0, "coreness": 0, "in_network": 0,
                 "evidence_final_score": round(sig.evidence[i], 6)}
                for i, g in enumerate(sig.gene_ids)]
        rows.sort(key=lambda r: r["gene_id"])
        for i, r in enumerate(rows, 1):
            r["rank"] = i
        return rows
    nodes, edges = load_network(Path(sig.network_path))
    idx = {g: i for i, g in enumerate(nodes)}
    n = len(nodes)
    adj = build_adjacency(nodes, edges, directed)
    deg = degrees(adj)
    core = k_core(adj)

    hit = sum(1 for g in sig.gene_ids if g in idx)
    if hit == 0:
        log(f"[stage1] WARNING: none of the ranked genes are present in the "
            f"network — check that gene ids match between gene_rank.json and "
            f"the network file; network leg will be all-zero")
    log(f"[stage1] graph: {n} nodes, {len(edges)} edges | "
        f"candidates matched: {hit}/{len(sig)}"
        f"{' | directed (out-degree)' if directed else ' | symmetrised'}")

    # candidate rows only (network connector genes carry no evidence row)
    rows: List[dict] = []
    for i, g in enumerate(sig.gene_ids):
        k = idx.get(g)
        rows.append({
            "gene_id": g, "display_id": sig.display_ids[i],
            "degree": int(deg[k]) if k is not None else 0,
            "coreness": int(core[k]) if k is not None else 0,
            "in_network": int(k is not None),
            "evidence_final_score": round(sig.evidence[i], 6),
        })
    rows.sort(key=lambda r: (-r["degree"], -r["coreness"], r["gene_id"]))
    for i, r in enumerate(rows, 1):
        r["rank"] = i
    return rows


STAGE1_COLUMNS = ["rank", "gene_id", "display_id", "degree", "coreness",
                  "in_network", "evidence_final_score"]


# ==========================================================================
# stage 2 — three-way rank aggregation, network signal = stage-1 degree
# ==========================================================================
def stage2_aggregate(sig: Signals, stage1_rows: List[dict],
                     log=print) -> List[dict]:
    n = len(sig)
    if n == 0:
        raise SystemExit("no genes loaded")

    net_signal = {r["gene_id"]: r["degree"] for r in stage1_rows}
    evidence = list(sig.evidence)
    network = [net_signal.get(g, 0.0) for g in sig.gene_ids]
    expression = list(sig.expression)

    gid = sig.gene_ids
    r_ev = rank_desc(evidence, gid)
    r_net = rank_desc(network, gid)
    r_expr = rank_desc(expression, gid)

    # Dynamic aggregation of available legs: evidence is always present; the network leg needs
    # an edge table and at least 1 candidate hit; the expression leg needs a DE table with at
    # least 1 record. Missing legs do not participate in RRA and their columns are marked with
    # empty strings (no fake 0-score rankings).
    legs = [("evidence", r_ev)]
    if sig.network_path is not None and any(sig.in_network):
        legs.append(("network", r_net))
    if any(sig.has_de):
        legs.append(("expression", r_expr))
    m = len(legs)
    leg_names = "+".join(name for name, _ in legs)
    leg_set = {name for name, _ in legs}

    log(f"[stage2] aggregating ranks for {n} genes over {m} leg(s): "
        f"{leg_names} "
        f"(network signal = stage-1 degree/connectivity; "
        f"{sum(sig.in_network)} in network, {sum(sig.has_de)} with DE record)")

    rows: List[dict] = []
    for i in range(n):
        rs = [ranks[i] for _, ranks in legs]
        mean_leg_rank = sum(rs) / m       # deterministic tiebreak for equal p
        nr = [r / n for r in rs]
        rho, best_k = rra_score(nr)
        row = {
            "gene_id": gid[i], "display_id": sig.display_ids[i],
            "rra_p": min(rho * m, 1.0), "rra_rho": round(rho, 8),
            "rra_best_k": best_k, "mean_leg_rank": round(mean_leg_rank, 2),
            "rank_evidence": r_ev[i],
            "rank_network": r_net[i] if "network" in leg_set else "",
            "rank_expression": r_expr[i] if "expression" in leg_set else "",
            "evidence_raw": evidence[i],
            "network_degree": network[i] if "network" in leg_set else 0,
            "expression_raw": expression[i] if "expression" in leg_set else 0,
            "in_network": sig.in_network[i] if sig.in_network else 1,
            "has_de": sig.has_de[i] if sig.has_de else 1,
        }
        rows.append(row)

    rows.sort(key=lambda r: (r["rra_p"], r["mean_leg_rank"], r["gene_id"]))
    for i, r in enumerate(rows, 1):
        r["rank"] = i
    for r in rows:
        for k in ("rra_p", "evidence_raw", "network_degree", "expression_raw"):
            r[k] = round(float(r[k]), 6)
    return rows


STAGE2_COLUMNS = ["rank", "gene_id", "display_id", "rra_p", "rra_rho",
                  "rra_best_k", "mean_leg_rank",
                  "rank_evidence", "rank_network", "rank_expression",
                  "evidence_raw", "network_degree", "expression_raw",
                  "in_network", "has_de"]


# ==========================================================================
def main() -> None:
    here = Path(__file__).resolve().parent
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--data-root", default=None,
                   help="project root holding the data files "
                        "(default: the a-score folder found upward)")
    p.add_argument("--top-n", type=int, default=None,
                   help="cap the candidate pool (default: ALL genes)")
    p.add_argument("--directed", action="store_true",
                   help="count out-edges only (default: symmetrise, i.e. "
                        "total connectivity)")
    p.add_argument("--de-table", default=None,
                   help="Explicit path to the DE results CSV (with logFC); when missing, the "
                        "expression leg is excluded from aggregation (no error)")
    p.add_argument("--network", default=None,
                   help="Explicit path to the network edge-table TSV (e.g. PPI ppi_edges.tsv); "
                        "when missing, the network leg is excluded from aggregation (no error)")
    p.add_argument("--output-dir", default=None)
    a = p.parse_args()
    if not a.data_root:
        a.data_root = str(project_root(here))

    sig = load_signals(data_root=a.data_root, top_n=a.top_n, script_dir=here,
                       de_path=a.de_table, net_path=a.network)

    lines: List[str] = []

    def log(msg: str) -> None:
        print(msg)
        lines.append(msg)

    out_dir = Path(a.output_dir or result_dir(here))
    out_dir.mkdir(parents=True, exist_ok=True)

    log(f"scheme 3 pipeline (connectivity-ranked network leg + RRA) — "
        f"{len(sig)} candidate genes, data root: {a.data_root}")

    # ---- stage 1: network connectivity ranking FIRST -----------------------
    s1 = stage1_network(sig, a.directed, log=log)
    write_csv(s1, STAGE1_COLUMNS, out_dir / "stage1_network_ranking.csv")
    log(f"[stage1] wrote {len(s1)} rows -> "
        f"{out_dir / 'stage1_network_ranking.csv'}")
    log(f"[stage1] top 10 by degree (connectivity):")
    log(f"{'rank':>5} {'gene':22} {'degree':>7} {'core':>5}")
    for r in s1[:10]:
        log(f"{r['rank']:>5} {(r['display_id'] or r['gene_id']):22} "
            f"{r['degree']:>7} {r['coreness']:>5}")

    # ---- stage 2: the other analyses, on top of stage-1 network signal ----
    s2 = stage2_aggregate(sig, s1, log=log)
    write_csv(s2, STAGE2_COLUMNS, out_dir / "stage2_final_ranking.csv")
    log(f"[stage2] wrote {len(s2)} rows -> "
        f"{out_dir / 'stage2_final_ranking.csv'}")
    log(f"[stage2] top 15 by RRA:")
    log(f"{'rank':>5} {'gene':22} {'RRA p':>10}  "
        f"{'ev':>6} {'net':>6} {'expr':>6}")
    for r in s2[:15]:
        fmt_leg = lambda v: f"{v:>6.1f}" if v != "" else "     -"
        log(f"{r['rank']:>5} {(r['display_id'] or r['gene_id']):22} "
            f"{r['rra_p']:>10.2e}  "
            f"{fmt_leg(r['rank_evidence'])} {fmt_leg(r['rank_network'])} "
            f"{fmt_leg(r['rank_expression'])}")
    sig_n = sum(1 for r in s2 if r["rra_p"] < 0.05)
    sig_01 = sum(1 for r in s2 if r["rra_p"] < 0.01)
    log(f"[stage2] RRA p < 0.05 : {sig_n} genes | p < 0.01 : {sig_01} genes")

    (out_dir / "run_summary.txt").write_text("\n".join(lines) + "\n",
                                             encoding="utf-8")
    print("summary ->", out_dir / "run_summary.txt")


if __name__ == "__main__":
    main()
