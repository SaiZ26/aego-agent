#!/usr/bin/env python3
"""Cross-Theme PPI interaction dedup -- GenePrioritizer_Agent test code (1/2).

Background: when run_theme_ppi.py aggregates all_themes_ppi_edges.tsv, interaction edges
of the same gene pair are intentionally kept once per Theme ("Repeated gene pairs are
retained once per Theme"). 3_Gene_Rank's build_adjacency accumulates weights for repeated
edges, so the network leg's degree = sum over Themes (partner count within that Theme) --
interaction pairs shared across Themes get counted multiple times.

This module dedups the edge table by **unordered gene pair**: one row per gene pair
(keeping the highest score), and records how many Themes the interaction appeared in
(n_themes) as provenance. The deduped edge table can be fed directly via gene_rank.py
--network to quantify dedup's impact on the final RRA ranking.

Usage:
  python dedup_ppi_edges.py --input <all_themes_ppi_edges.tsv> \
                            --output <deduped.tsv> [--selftest]
"""

from __future__ import annotations

import argparse
import csv
from pathlib import Path
from typing import Any

HEADER = ["gene1", "gene2", "protein1", "protein2", "score", "n_themes", "themes"]


def pair_key(gene1: str, gene2: str) -> tuple[str, str]:
    """Canonicalize an unordered gene pair: (a,b) and (b,a) map to the same key."""
    return (gene1, gene2) if gene1 <= gene2 else (gene2, gene1)


def dedup_edges(rows: list[dict[str, str]]) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    """Dedup by unordered gene pair. Returns (deduped rows, statistics).

    - Same gene pair repeated across Themes -> merged, keeping the max score and
      accumulating the Themes it appeared in;
    - Direction flips (a,b)/(b,a) are merged as well;
    - Self-loops (gene1 == gene2) are dropped and counted;
    - Edges with an invalid score are dropped and counted (same tolerance as read_theme_edges).
    """
    merged: dict[tuple[str, str], dict[str, Any]] = {}
    stats = {
        "input_rows": len(rows),
        "dropped_selfloop": 0,
        "dropped_bad_score": 0,
        "cross_theme_duplicates_merged": 0,
        "direction_flips_merged": 0,
    }
    for row in rows:
        gene1 = str(row.get("gene1", "")).strip()
        gene2 = str(row.get("gene2", "")).strip()
        theme = str(row.get("theme_id", "")).strip()
        if not gene1 or not gene2:
            continue
        if gene1 == gene2:
            stats["dropped_selfloop"] += 1
            continue
        try:
            score = float(row.get("score", ""))
        except (TypeError, ValueError):
            stats["dropped_bad_score"] += 1
            continue
        key = pair_key(gene1, gene2)
        if key not in merged:
            merged[key] = {
                "gene1": key[0],
                "gene2": key[1],
                "protein1": str(row.get("protein1", "")).strip(),
                "protein2": str(row.get("protein2", "")).strip(),
                "score": score,
                "n_themes": 0,
                "themes": [],
            }
        else:
            stats["cross_theme_duplicates_merged"] += 1
            if (row.get("gene1", "").strip(), row.get("gene2", "").strip()) != key:
                stats["direction_flips_merged"] += 1
            # The two rows of an unordered pair may carry protein ids in opposite order;
            # normalize to key order before storing
            rec = merged[key]
            p1 = str(row.get("protein1", "")).strip()
            p2 = str(row.get("protein2", "")).strip()
            if (row.get("gene1", "").strip(), row.get("gene2", "").strip()) != key:
                p1, p2 = p2, p1
            rec["protein1"] = rec["protein1"] or p1
            rec["protein2"] = rec["protein2"] or p2
            rec["score"] = max(rec["score"], score)
        rec = merged[key]
        if theme and theme not in rec["themes"]:
            rec["themes"].append(theme)
    deduped = []
    for rec in merged.values():
        rec["n_themes"] = len(rec["themes"])
        rec["themes"] = "|".join(rec["themes"])
        deduped.append(rec)
    stats["output_rows"] = len(deduped)
    return deduped, stats


def read_edge_tsv(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_edge_tsv(path: Path, rows: list[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        handle.write("\t".join(HEADER) + "\n")
        for row in sorted(rows, key=lambda r: (r["gene1"], r["gene2"])):
            handle.write("\t".join(str(row.get(col, "")) for col in HEADER) + "\n")


def selftest() -> None:
    """Minimal unit test: verify cross-Theme merge / direction flips / self-loops / independent interactions."""
    rows = [
        {"theme_id": "M01", "gene1": "A", "gene2": "B", "score": "0.5", "protein1": "pA", "protein2": "pB"},
        {"theme_id": "M03", "gene1": "A", "gene2": "B", "score": "0.9", "protein1": "pA", "protein2": "pB"},
        {"theme_id": "M02", "gene1": "B", "gene2": "A", "score": "0.7", "protein1": "pB", "protein2": "pA"},
        {"theme_id": "M01", "gene1": "C", "gene2": "C", "score": "1.0", "protein1": "pC", "protein2": "pC"},
        {"theme_id": "M01", "gene1": "C", "gene2": "D", "score": "0.2", "protein1": "pC", "protein2": "pD"},
        {"theme_id": "M02", "gene1": "D", "gene2": "C", "score": "0.1", "protein1": "pD", "protein2": "pC"},
        {"theme_id": "M01", "gene1": "E", "gene2": "F", "score": "oops", "protein1": "pE", "protein2": "pF"},
    ]
    deduped, stats = dedup_edges(rows)
    by_pair = {pair_key(r["gene1"], r["gene2"]): r for r in deduped}
    assert len(deduped) == 2, f"expected 2 deduped edges, got {len(deduped)}"
    ab = by_pair[("A", "B")]
    assert ab["score"] == 0.9, f"score should take the max 0.9, got {ab['score']}"
    assert ab["n_themes"] == 3 and ab["themes"] == "M01|M03|M02", ab
    assert ab["protein1"] == "pA" and ab["protein2"] == "pB", ab  # direction normalized
    cd = by_pair[("C", "D")]
    assert cd["n_themes"] == 2 and cd["score"] == 0.2, cd
    assert stats["dropped_selfloop"] == 1 and stats["dropped_bad_score"] == 1, stats
    assert stats["direction_flips_merged"] == 2, stats  # two direction flips: (B,A) and (D,C)
    print("[selftest] all assertions passed ✓")


def main() -> int:
    parser = argparse.ArgumentParser(description="Cross-Theme PPI interaction dedup (unordered gene-pair level)")
    parser.add_argument("--input", help="path to all_themes_ppi_edges.tsv")
    parser.add_argument("--output", help="output path for the deduped edge table")
    parser.add_argument("--selftest", action="store_true", help="run the built-in unit test only")
    args = parser.parse_args()
    if args.selftest:
        selftest()
        return 0
    if not args.input or not args.output:
        parser.error("--input and --output are required (or use --selftest)")
    rows = read_edge_tsv(Path(args.input))
    deduped, stats = dedup_edges(rows)
    write_edge_tsv(Path(args.output), deduped)
    print("[dedup] " + " | ".join(f"{k}={v}" for k, v in stats.items()))
    print(f"[dedup] deduped edge table -> {args.output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
