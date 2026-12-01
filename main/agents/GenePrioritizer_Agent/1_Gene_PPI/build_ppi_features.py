#!/usr/bin/env python3
"""Build per-gene PPI core scores from completed Theme PPI edge tables.

The PPI API returns every within-Theme gene pair with a continuous predicted
interaction score. For each completed Theme, this script computes one simple
network score per gene without thresholding or module detection:

    weighted_degree(g, T) = sum(score(g, h) for every returned partner h)
    ppi_core_score(g, T)  = percentile rank of weighted_degree within Theme T

A gene may occur in multiple Themes. Its global PPI support is its strongest
Theme-specific network core score:

    ppi_support(g) = max_T(ppi_core_score(g, T))

Gene-Theme mapping confidence is retained as diagnostic provenance only. It is
already represented by the separate theme_evidence score in GeneRank and must
not be multiplied into PPI support a second time.

Only Themes with a successful and complete PPI run are used. Incomplete Themes
are reported but never treated as zero PPI evidence.

Examples:
  python main/agents/Gene_PPI_net/build_ppi_features.py \
    --output-dir res-out/N_vs_CK_filtered_genes

  # Inspect only; do not write result files.
  python main/agents/Gene_PPI_net/build_ppi_features.py \
    --output-dir res-out/N_vs_CK_filtered_genes --dry-run
"""

from __future__ import annotations

import argparse
import csv
import json
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

SCHEMA_VERSION = "ppi-gene-features-v1"


def load_json(path: Path) -> Any:
    with path.open("r", encoding="utf-8") as handle:
        return json.load(handle)


def write_json(path: Path, value: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="\n") as handle:
        json.dump(value, handle, ensure_ascii=False, indent=2, sort_keys=True)
        handle.write("\n")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Calculate Theme-specific weighted-degree PPI core scores."
    )
    parser.add_argument(
        "--output-dir",
        required=True,
        help="Analysis output directory containing evidence_agent and theme_mappings_result.json.",
    )
    parser.add_argument(
        "--mapping-file",
        help="Override the default evidence_agent/final_mapping.json path.",
    )
    parser.add_argument("--theme-id", help="Only calculate one completed Theme, e.g. 0.")
    parser.add_argument("--dry-run", action="store_true", help="Report eligible Themes without writing output files.")
    return parser.parse_args()


def percentile_ranks(values: dict[str, float]) -> dict[str, float]:
    """Return average-rank percentiles from 0 to 1, giving ties the same score."""
    if not values:
        return {}
    ordered = sorted(values.items(), key=lambda item: (item[1], item[0]))
    count = len(ordered)
    if count == 1:
        return {ordered[0][0]: 1.0}

    ranks: dict[str, float] = {}
    index = 0
    while index < count:
        end = index
        value = ordered[index][1]
        while end + 1 < count and ordered[end + 1][1] == value:
            end += 1
        average_rank = (index + end) / 2.0
        percentile = average_rank / (count - 1)
        for tie_index in range(index, end + 1):
            ranks[ordered[tie_index][0]] = percentile
        index = end + 1
    return ranks


def load_mapping_confidences(path: Path) -> dict[str, dict[str, float]]:
    """Read final_mapping.json as gene -> Theme ID -> highest confidence."""
    data = load_json(path)
    entries = data.get("genes", data) if isinstance(data, dict) else data
    if not isinstance(entries, list):
        raise ValueError(f"Unsupported mapping JSON structure: {path}")

    confidences: dict[str, dict[str, float]] = defaultdict(dict)
    for entry in entries:
        gene_id = str(entry.get("Gene ID", entry.get("gene_id", ""))).strip()
        if not gene_id:
            continue
        for match in entry.get("matches", []):
            theme_id = str(match.get("theme_id", "")).strip()
            if not theme_id:
                continue
            try:
                confidence = float(match.get("confidence", 0.0) or 0.0)
            except (TypeError, ValueError):
                confidence = 0.0
            confidences[gene_id][theme_id] = max(confidence, confidences[gene_id].get(theme_id, 0.0))
    return dict(confidences)


def load_theme_genes(mapping_path: Path) -> dict[str, dict[str, Any]]:
    """Read Theme membership, including genes that have no returned PPI edge."""
    data = load_json(mapping_path)
    themes = data.get("Theme_mapping", {}).get("theme_mappings", [])
    result: dict[str, dict[str, Any]] = {}
    for theme in themes:
        theme_id = str(theme.get("theme_id", "")).strip()
        if not theme_id:
            continue
        genes: list[str] = []
        seen: set[str] = set()
        for row in theme.get("genes", []):
            gene_id = str(row.get("Gene ID", "")).strip()
            if gene_id and gene_id not in seen:
                genes.append(gene_id)
                seen.add(gene_id)
        result[theme_id] = {
            "theme_name": str(theme.get("theme_name", "")),
            "genes": genes,
        }
    return result


def is_complete(summary: dict[str, Any]) -> bool:
    """Require a fully successful batch run before using its PPI evidence."""
    return (
        summary.get("status") == "success"
        and int(summary.get("n_failed_requests", 0)) == 0
        and int(summary.get("n_requested_pairs", -1)) == int(summary.get("n_returned_pairs", -2))
    )


def read_theme_edges(edge_path: Path) -> list[dict[str, Any]]:
    edges: list[dict[str, Any]] = []
    with edge_path.open("r", encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            try:
                score = float(row.get("score", ""))
            except (TypeError, ValueError):
                continue
            gene1 = str(row.get("gene1", "")).strip()
            gene2 = str(row.get("gene2", "")).strip()
            if gene1 and gene2 and gene1 != gene2:
                edges.append({"gene1": gene1, "gene2": gene2, "score": score})
    return edges


def build_features(output_dir: Path, mapping_file: str | None = None,
                   theme_id: str | None = None, dry_run: bool = False) -> dict[str, Any]:
    """Core computation: read the edge tables of completed Themes -> per-gene ppi_support features.

    Extracted from the original main() into a directly callable function (parameters passed
    explicitly, not through argparse), for orchestration by the geneagent tool layer; main()
    remains a thin CLI shell. Returns the full result dict.
    """
    output_dir = Path(output_dir).resolve()
    evidence_dir = output_dir / "evidence_agent"
    theme_mapping_path = evidence_dir / "theme_mappings_result.json"
    mapping_path = Path(mapping_file).resolve() if mapping_file else evidence_dir / "final_mapping.json"
    ppi_dir = evidence_dir / "ppi_api"

    for path, label in ((theme_mapping_path, "Theme mapping"), (mapping_path, "Gene mapping"), (ppi_dir, "PPI directory")):
        if not path.exists():
            raise FileNotFoundError(f"{label} not found: {path}")

    theme_genes = load_theme_genes(theme_mapping_path)
    if theme_id is not None:
        theme_id = str(theme_id)
        if theme_id not in theme_genes:
            available = ", ".join(sorted(theme_genes))
            raise ValueError(f"Theme {theme_id!r} was not found. Available Theme IDs: {available}")
        theme_genes = {theme_id: theme_genes[theme_id]}
    mapping_confidences = load_mapping_confidences(mapping_path)
    theme_features: list[dict[str, Any]] = []
    completed_themes: list[str] = []
    skipped_themes: list[dict[str, str]] = []

    for tid, theme_info in sorted(theme_genes.items(), key=lambda item: str(item[0])):
        theme_dir = ppi_dir / f"theme_{tid}"
        summary_path = theme_dir / "summary.json"
        edge_path = theme_dir / "ppi_edges.tsv"
        if not summary_path.exists() or not edge_path.exists():
            skipped_themes.append({"theme_id": tid, "reason": "PPI result files not found"})
            continue

        summary = load_json(summary_path)
        if not is_complete(summary):
            skipped_themes.append({"theme_id": tid, "reason": "PPI run is incomplete or has failed batches"})
            continue

        edges = read_theme_edges(edge_path)
        degrees = {gene_id: 0.0 for gene_id in theme_info["genes"]}
        partner_counts = {gene_id: 0 for gene_id in theme_info["genes"]}
        for edge in edges:
            for gene_id in (edge["gene1"], edge["gene2"]):
                if gene_id not in degrees:
                    degrees[gene_id] = 0.0
                    partner_counts[gene_id] = 0
            degrees[edge["gene1"]] += edge["score"]
            degrees[edge["gene2"]] += edge["score"]
            partner_counts[edge["gene1"]] += 1
            partner_counts[edge["gene2"]] += 1

        ranks = percentile_ranks(degrees)
        completed_themes.append(tid)
        for gene_id in theme_info["genes"]:
            degree = degrees[gene_id]
            partners = partner_counts[gene_id]
            theme_features.append({
                "theme_id": tid,
                "theme_name": theme_info["theme_name"],
                "gene_id": gene_id,
                "ppi_weighted_degree": round(degree, 10),
                "ppi_mean_score": round(degree / partners, 10) if partners else 0.0,
                "n_ppi_partners": partners,
                "ppi_core_score": round(ranks[gene_id], 10),
                "ppi_rank_in_theme": 1 + sum(1 for value in degrees.values() if value > degree),
            })

    # Use only PPI values from complete Themes; unavailable evidence remains explicitly unavailable.
    # Mapping confidence is diagnostic only: theme_evidence already contains it.
    by_gene: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for feature in theme_features:
        confidence = mapping_confidences.get(feature["gene_id"], {}).get(feature["theme_id"], 0.0)
        feature["mapping_confidence"] = round(confidence, 10)
        feature["theme_ppi_support"] = feature["ppi_core_score"]
        by_gene[feature["gene_id"]].append(feature)

    global_features: list[dict[str, Any]] = []
    for gene_id in sorted(mapping_confidences):
        candidates = by_gene.get(gene_id, [])
        if candidates:
            best = max(candidates, key=lambda item: (item["ppi_core_score"], item["theme_id"]))
            global_features.append({
                "gene_id": gene_id,
                "ppi_status": "available",
                "ppi_support": best["ppi_core_score"],
                "ppi_best_theme_id": best["theme_id"],
                "ppi_best_theme_name": best["theme_name"],
                "ppi_core_score_in_best_theme": best["ppi_core_score"],
                "ppi_weighted_degree_in_best_theme": best["ppi_weighted_degree"],
                "mapping_confidence_in_best_theme": best["mapping_confidence"],
            })
        else:
            global_features.append({
                "gene_id": gene_id,
                "ppi_status": "unavailable",
                "ppi_support": None,
                "ppi_best_theme_id": None,
                "ppi_best_theme_name": None,
                "ppi_core_score_in_best_theme": None,
                "ppi_weighted_degree_in_best_theme": None,
                "mapping_confidence_in_best_theme": None,
            })

    result = {
        "schema_version": SCHEMA_VERSION,
        "created_at_utc": datetime.now(timezone.utc).isoformat(),
        "method": {
            "theme_score": "weighted_degree percentile within each complete Theme",
            "weighted_degree": "sum of every returned within-Theme PPI prediction score",
            "global_score": "max(ppi_core_score) across complete Themes; mapping confidence is not reused",
            "edge_filtering": "none; all returned PPI pairs are used",
        },
        "inputs": {
            "theme_mapping_file": str(theme_mapping_path),
            "gene_mapping_file": str(mapping_path),
            "ppi_directory": str(ppi_dir),
        },
        "summary": {
            "n_completed_themes_used": len(completed_themes),
            "completed_theme_ids": completed_themes,
            "n_skipped_themes": len(skipped_themes),
            "skipped_themes": skipped_themes,
            "n_theme_gene_features": len(theme_features),
            "n_global_gene_features": len(global_features),
            "n_genes_with_ppi_available": sum(item["ppi_status"] == "available" for item in global_features),
        },
        "theme_gene_features": theme_features,
        "gene_features": global_features,
    }

    result_path = ppi_dir / "ppi_gene_features.json"
    summary_path = ppi_dir / "ppi_gene_features_summary.json"
    if dry_run:
        print(json.dumps(result["summary"], ensure_ascii=False, indent=2))
        print("Dry run complete: no feature files were written.")
        return result

    write_json(result_path, result)
    write_json(summary_path, {key: result[key] for key in ("schema_version", "created_at_utc", "method", "inputs", "summary")})
    print(f"Completed Themes used: {len(completed_themes)}")
    print(f"Theme-gene PPI features: {len(theme_features)}")
    print(f"Global gene PPI features: {len(global_features)}")
    print(f"PPI feature file: {result_path}")
    print(f"PPI summary file: {summary_path}")
    return result


def main() -> int:
    args = parse_args()
    build_features(Path(args.output_dir), mapping_file=args.mapping_file,
                   theme_id=args.theme_id, dry_run=args.dry_run)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
