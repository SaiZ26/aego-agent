#!/usr/bin/env python3
"""Test the effect of cross-Theme PPI dedup on final gene rankings --
GenePrioritizer_Agent test code (2/2).

Flow:
  1. Use dedup_ppi_edges.py to dedup all_themes_ppi_edges.tsv by unordered gene pair;
  2. Prepare an isolated work directory (copy of the old geneprioritizer_agent/gene_rank.json
     layout, to keep _locate's upward search from picking inputs of other analyses);
  3. With the same evidence scores (gene_rank.json) and DE table, run 3_Gene_Rank's
     gene_rank.py twice: [raw multi-edge table] / [deduped edge table];
  4. Three-way comparison: existing results (the old GenePrioritizer_Agent/3_Gene_Rank in
     out; note it comes from an earlier run -- different evidence-score snapshot and network)
     vs raw vs dedup, writing top-N overlap / Spearman correlation / rank shifts / RRA
     significance counts to a comparison report.

Usage:
  python run_dedup_test.py \
    --test-data-dir ../../../out/bnapus/test \
    --de-table ../../../input-clean-new/bnapus_test/merged_DE_results_final_DEG.csv
(paths may all default to the bnapus/test configuration above; output lands under
 <test-data-dir>/ppi_dedup_test/)
"""

from __future__ import annotations

import argparse
import csv
import json
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Any

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[3]                      # .../aego-agent
GENE_RANK_PY = HERE.parent / "3_Gene_Rank" / "gene_rank.py"
sys.path.insert(0, str(HERE))
from dedup_ppi_edges import dedup_edges, read_edge_tsv, write_edge_tsv  # noqa: E402

TOP_NS = (10, 20, 50, 100)


def run_gene_rank(work: Path, network: Path, out_dir: Path, de_table: Path) -> None:
    """Run one pass of the scheme 3 pipeline with the old-layout work directory as data-root."""
    cmd = [
        sys.executable, str(GENE_RANK_PY),
        "--data-root", str(work),
        "--output-dir", str(out_dir),
        "--network", str(network),
        "--de-table", str(de_table),
    ]
    print("[run] " + " ".join(cmd))
    proc = subprocess.run(cmd, cwd=str(REPO_ROOT), capture_output=True, text=True)
    (out_dir / "gene_rank_stdout.log").write_text(proc.stdout, encoding="utf-8")
    if proc.returncode != 0:
        (out_dir / "gene_rank_stderr.log").write_text(proc.stderr, encoding="utf-8")
        raise RuntimeError(f"gene_rank.py failed (exit {proc.returncode}), see {out_dir}")
    print(proc.stdout.strip().splitlines()[-1])


def read_stage(path: Path, stage: int) -> dict[str, dict[str, str]]:
    """Read stage1/stage2 CSV -> {gene_id: row}."""
    name = "stage1_network_ranking.csv" if stage == 1 else "stage2_final_ranking.csv"
    with path.open(encoding="utf-8", newline="") as handle:
        return {row["gene_id"]: row for row in csv.DictReader(handle)}


def avg_ranks(values: list[float]) -> list[float]:
    """Average ranks (ties get the mean), for tie-corrected Spearman."""
    order = sorted(range(len(values)), key=lambda i: values[i])
    ranks = [0.0] * len(values)
    i = 0
    while i < len(order):
        j = i
        while j + 1 < len(order) and values[order[j + 1]] == values[order[i]]:
            j += 1
        avg = (i + j) / 2.0 + 1.0
        for k in range(i, j + 1):
            ranks[order[k]] = avg
        i = j + 1
    return ranks


def spearman(a: list[float], b: list[float]) -> float:
    """Tie-corrected Spearman correlation (average ranks + Pearson)."""
    if len(a) != len(b) or not a:
        return float("nan")
    ra, rb = avg_ranks(a), avg_ranks(b)
    n = len(a)
    ma, mb = sum(ra) / n, sum(rb) / n
    cov = sum((x - ma) * (y - mb) for x, y in zip(ra, rb))
    va = sum((x - ma) ** 2 for x in ra)
    vb = sum((y - mb) ** 2 for y in rb)
    return cov / ((va * vb) ** 0.5) if va and vb else float("nan")


def topn_overlap(rows_a: dict, rows_b: dict, n: int) -> tuple[int, set, set]:
    """Overlap of the top-n gene-id sets ranked ascending by rank on both sides."""
    top_a = {gid for gid, r in sorted(rows_a.items(), key=lambda kv: int(kv[1]["rank"]))[:n]}
    top_b = {gid for gid, r in sorted(rows_b.items(), key=lambda kv: int(kv[1]["rank"]))[:n]}
    return len(top_a & top_b), top_a, top_b


def rank_of(rows: dict, gid: str) -> int | None:
    row = rows.get(gid)
    return int(row["rank"]) if row else None


def degree_of(rows: dict, gid: str) -> str:
    row = rows.get(gid)
    return row["degree"] if row else ""


def compare(name_a: str, rows_a: dict, s1_a: dict,
            name_b: str, rows_b: dict, s1_b: dict) -> dict[str, Any]:
    """Comparison metrics between two stage2/stage1 result sets."""
    common = sorted(set(rows_a) & set(rows_b))
    ranks_a = [float(rows_a[g]["rank"]) for g in common]
    ranks_b = [float(rows_b[g]["rank"]) for g in common]
    sig_a = sum(1 for g in common if float(rows_a[g]["rra_p"]) < 0.05)
    sig_b = sum(1 for g in common if float(rows_b[g]["rra_p"]) < 0.01)
    overlaps = {n: topn_overlap(rows_a, rows_b, n)[0] for n in TOP_NS}
    return {
        "name_a": name_a, "name_b": name_b,
        "n_common_genes": len(common),
        "spearman_rank": round(spearman(ranks_a, ranks_b), 4),
        "topN_overlap": overlaps,
        "sig_p05": (sig_a, sig_b),
        "sig_p01": (sum(1 for g in common if float(rows_a[g]["rra_p"]) < 0.01),
                    sum(1 for g in common if float(rows_b[g]["rra_p"]) < 0.01)),
        "common": common, "rows_a": rows_a, "rows_b": rows_b, "s1_a": s1_a, "s1_b": s1_b,
    }


def write_report(out_dir: Path, comparisons: list[dict[str, Any]],
                 dedup_stats: dict[str, Any], original_note: str) -> None:
    """Write a markdown comparison report + full rank-comparison CSV."""
    lines = ["# Effect of cross-Theme PPI dedup on final gene rankings -- test report", ""]
    lines.append("## 1. Dedup statistics")
    lines.append("```")
    for key, value in dedup_stats.items():
        lines.append(f"{key}: {value}")
    lines.append("```")
    lines.append("")
    lines.append("## 2. Three-way ranking comparison")
    lines.append(f"> {original_note}")
    lines.append("")
    lines.append("| comparison | common genes | Spearman(rank) | " +
                 " | ".join(f"top{n} overlap" for n in TOP_NS) +
                 " | p<0.05 (A→B) | p<0.01 (A→B) |")
    lines.append("|---|---|---|" + "---|" * (len(TOP_NS) + 2))
    for cmp_result in comparisons:
        ov = " | ".join(str(cmp_result["topN_overlap"][n]) for n in TOP_NS)
        lines.append(
            f"| {cmp_result['name_a']} vs {cmp_result['name_b']} "
            f"| {cmp_result['n_common_genes']} | {cmp_result['spearman_rank']} | {ov} "
            f"| {cmp_result['sig_p05'][0]}→{cmp_result['sig_p05'][1]} "
            f"| {cmp_result['sig_p01'][0]}→{cmp_result['sig_p01'][1]} |")
    # Side-by-side top20 of the three-way comparison
    main_cmp = comparisons[-1] if len(comparisons) == 1 else comparisons[1]
    lines.append("")
    lines.append(f"## 3. {main_cmp['name_a']} vs {main_cmp['name_b']} -- top20 side by side")
    top_b = sorted(main_cmp["rows_b"].items(), key=lambda kv: int(kv[1]["rank"]))[:20]
    lines.append("| dedup rank | gene | display | RRA p | dedup degree | " +
                 f"{main_cmp['name_a']} rank | {main_cmp['name_a']} degree | rank change |")
    lines.append("|---|---|---|---|---|---|---|---|")
    for gid, row in top_b:
        other_rank = rank_of(main_cmp["rows_a"], gid)
        delta = "" if other_rank is None else str(other_rank - int(row["rank"]))
        lines.append(
            f"| {row['rank']} | {gid} | {row['display_id']} | {row['rra_p']} "
            f"| {row['network_degree']} | {other_rank if other_rank is not None else '-'} "
            f"| {degree_of(main_cmp['s1_a'], gid) or '-'} | {delta} |")
    # Genes with the largest rank shifts
    movers = []
    for gid in main_cmp["common"]:
        ra, rb = rank_of(main_cmp["rows_a"], gid), int(main_cmp["rows_b"][gid]["rank"])
        if ra is not None:
            movers.append((abs(ra - rb), ra - rb, gid))
    movers.sort(reverse=True)
    lines.append("")
    lines.append(f"## 4. {main_cmp['name_a']} vs {main_cmp['name_b']} -- rank shifts top15")
    lines.append("| gene | display | A rank | B rank | change (A-B) | A degree | B degree |")
    lines.append("|---|---|---|---|---|---|---|")
    for _, diff, gid in movers[:15]:
        ra = rank_of(main_cmp["rows_a"], gid)
        rb = int(main_cmp["rows_b"][gid]["rank"])
        lines.append(
            f"| {gid} | {main_cmp['rows_b'][gid]['display_id']} | {ra} | {rb} | {diff} "
            f"| {degree_of(main_cmp['s1_a'], gid)} | {degree_of(main_cmp['s1_b'], gid)} |")
    report = out_dir / "comparison_report.md"
    report.write_text("\n".join(lines) + "\n", encoding="utf-8")

    # Full rank comparison CSV (three-way)
    all_genes = sorted(set().union(*(set(c["rows_b"]) for c in comparisons))
                       | set(comparisons[0]["rows_a"]))
    csv_path = out_dir / "rank_comparison_full.csv"
    with csv_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["gene_id", "display_id",
                         "orig_rank", "raw_rank", "dedup_rank",
                         "raw_minus_dedup", "orig_degree", "raw_degree", "dedup_degree",
                         "raw_rra_p", "dedup_rra_p"])
        for gid in all_genes:
            orig_rank = rank_of(comparisons[0]["rows_a"], gid)
            raw_rank = rank_of(comparisons[0]["rows_b"], gid)
            dedup_row = comparisons[1]["rows_b"].get(gid) if len(comparisons) > 1 else None
            dedup_rank = int(dedup_row["rank"]) if dedup_row else None
            ref_row = dedup_row or comparisons[0]["rows_a"].get(gid)
            writer.writerow([
                gid, ref_row["display_id"] if ref_row else "",
                orig_rank if orig_rank is not None else "",
                raw_rank if raw_rank is not None else "",
                dedup_rank if dedup_rank is not None else "",
                (raw_rank - dedup_rank) if raw_rank is not None and dedup_rank is not None else "",
                degree_of(comparisons[0]["s1_a"], gid),
                degree_of(comparisons[0]["s1_b"], gid),
                degree_of(comparisons[1]["s1_b"], gid) if len(comparisons) > 1 else "",
                comparisons[0]["rows_b"][gid]["rra_p"] if gid in comparisons[0]["rows_b"] else "",
                dedup_row["rra_p"] if dedup_row else "",
            ])
    print(f"[report] {report}")
    print(f"[report] {csv_path}")


def main() -> int:
    parser = argparse.ArgumentParser(description="Cross-Theme PPI dedup ranking-impact test")
    parser.add_argument("--test-data-dir", default=str(REPO_ROOT / "out" / "bnapus" / "test"))
    parser.add_argument("--ppi-table", default=None,
                        help="defaults to <test-data-dir>/GenePrioritizer_Agent/1_Gene_PPI/all_themes/all_themes_ppi_edges.tsv")
    parser.add_argument("--gene-rank-json", default=None,
                        help="defaults to <test-data-dir>/GenePrioritizer_Agent/2_Gene_evidence/gene_rank.json")
    parser.add_argument("--orig-rank-dir", default=None,
                        help="defaults to <test-data-dir>/GenePrioritizer_Agent/3_Gene_Rank (existing results, reference only)")
    parser.add_argument("--de-table",
                        default=str(REPO_ROOT / "input-clean-new" / "bnapus_test" / "merged_DE_results_final_DEG.csv"))
    parser.add_argument("--out-dir", default=None,
                        help="defaults to <test-data-dir>/ppi_dedup_test")
    parser.add_argument("--skip-runs", action="store_true",
                        help="skip the two gene_rank runs (recompute the comparison only when results already exist)")
    args = parser.parse_args()

    test_dir = Path(args.test_data_dir).resolve()
    ppi_table = Path(args.ppi_table) if args.ppi_table else (
        test_dir / "GenePrioritizer_Agent" / "1_Gene_PPI" / "all_themes" / "all_themes_ppi_edges.tsv")
    gene_rank_json = Path(args.gene_rank_json) if args.gene_rank_json else (
        test_dir / "GenePrioritizer_Agent" / "2_Gene_evidence" / "gene_rank.json")
    orig_rank_dir = Path(args.orig_rank_dir) if args.orig_rank_dir else (
        test_dir / "GenePrioritizer_Agent" / "3_Gene_Rank")
    de_table = Path(args.de_table).resolve()
    out_dir = Path(args.out_dir) if args.out_dir else test_dir / "ppi_dedup_test"
    for path, label in ((ppi_table, "PPI edge table"), (gene_rank_json, "gene_rank.json"),
                        (de_table, "DE table"), (orig_rank_dir, "existing 3_Gene_Rank directory")):
        if not path.exists():
            raise FileNotFoundError(f"{label} not found: {path}")

    # ---- 1) dedup edge table -------------------------------------------------------
    dedup_tsv = out_dir / "all_themes_ppi_edges_dedup.tsv"
    if not args.skip_runs:
        rows = read_edge_tsv(ppi_table)
        deduped, dedup_stats = dedup_edges(rows)
        write_edge_tsv(dedup_tsv, deduped)
        (out_dir / "dedup_stats.json").write_text(
            json.dumps(dedup_stats, ensure_ascii=False, indent=2), encoding="utf-8")
        print("[dedup] " + " | ".join(f"{k}={v}" for k, v in dedup_stats.items()))
    else:
        dedup_stats = json.loads((out_dir / "dedup_stats.json").read_text(encoding="utf-8"))

    # ---- 2) work directory (old layout) + two gene_rank runs ----------------------------
    work = out_dir / "work"
    rank_raw = out_dir / "rank_raw_multiplicity"
    rank_dedup = out_dir / "rank_dedup"
    if not args.skip_runs:
        (work / "geneprioritizer_agent").mkdir(parents=True, exist_ok=True)
        shutil.copy2(gene_rank_json, work / "geneprioritizer_agent" / "gene_rank.json")
        run_gene_rank(work, ppi_table, rank_raw, de_table)     # baseline: cross-Theme double counting
        run_gene_rank(work, dedup_tsv, rank_dedup, de_table)   # test: dedup

    # ---- 3) three-way comparison -------------------------------------------------------
    note = ("Note: the existing results are a snapshot from an earlier run (both the evidence "
            "scores and the network edge table differ from current, see its run_summary.txt: "
            "1644 nodes/15351 edges); the orig vs new difference mixes two confounders, 'network "
            "source swap' and 'evidence-score version'; for the net effect of dedup itself see "
            "raw vs dedup.")
    orig_s2 = read_stage(orig_rank_dir / "stage2_final_ranking.csv", 2)
    orig_s1 = read_stage(orig_rank_dir / "stage1_network_ranking.csv", 1)
    raw_s2 = read_stage(rank_raw / "stage2_final_ranking.csv", 2)
    raw_s1 = read_stage(rank_raw / "stage1_network_ranking.csv", 1)
    dedup_s2 = read_stage(rank_dedup / "stage2_final_ranking.csv", 2)
    dedup_s1 = read_stage(rank_dedup / "stage1_network_ranking.csv", 1)
    comparisons = [
        compare("orig", orig_s2, orig_s1, "raw", raw_s2, raw_s1),
        compare("raw", raw_s2, raw_s1, "dedup", dedup_s2, dedup_s1),
    ]
    write_report(out_dir, comparisons, dedup_stats, note)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
