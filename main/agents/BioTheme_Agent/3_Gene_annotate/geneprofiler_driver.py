#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""3_Gene_annotate driver: run gene ID resolution + functional annotation from a raw gene CSV.

Migrated from main/run_geneprofiler.py (the old driver was deleted); orchestration logic
lives in the same directory as the analysis class
agents/BioTheme_Agent/3_Gene_annotate/gene_annotation.py (GeneProfiler). Artifacts land in
<output_name>/geneprofiler_agent/ (old-layout directory name; run_BioTheme_Agent.py
republishes everything into the new layout BioTheme_Agent/3_Gene_annotate/ after running):
GeneProfiler.json (gene functional annotation table) and gene_id_conversion_map.csv (ID
conversion table).

Standalone usage:
    python main/agents/BioTheme_Agent/3_Gene_annotate/geneprofiler_driver.py ^
      --input_genes input\bnapus\SSR\M_vs_CK_filtered_genes.csv ^
      --output_name out\M_vs_CK_analysis ^
      --species_id 3708 ^
      --genome_token ZS11.v0
"""

from __future__ import annotations

import argparse
import csv
import importlib
import os
import sys
from pathlib import Path
from typing import Any

# Data directory resolution: prefer GENEAGENT_MAIN_DIR (set by geneagent.run_agent from
# main_dir.txt in the snapshot root), pointing at the repo main/ (species/ annotation data,
# embedding_model/). Fallback walks up parent directories looking for an ancestor containing
# species/ (still works when running this file directly as a script).


def _default_main_dir() -> Path:
    env = os.environ.get("GENEAGENT_MAIN_DIR")
    if env:
        return Path(env)
    cur = Path(__file__).resolve()
    for anc in cur.parents:
        if (anc / "species").is_dir() and (anc / "embedding_model").is_dir():
            return anc
    return cur.parents[3]


MAIN_DIR = _default_main_dir()
for _p in (str(MAIN_DIR), str(MAIN_DIR / "utils")):
    if _p not in sys.path:
        sys.path.insert(0, _p)


def read_genes(path: str) -> list[str]:
    gene_path = Path(path)
    if not gene_path.exists():
        raise FileNotFoundError(f"gene file does not exist: {gene_path}")
    with gene_path.open("r", encoding="utf-8-sig", newline="") as handle:
        return [row[0].strip() for row in csv.reader(handle) if row and row[0].strip()]


def resolve_genes(genes: list[str], config: dict[str, Any]) -> dict[str, Any]:
    from genome_resolver import ReferenceGenomeResolver

    species_id = str(config.get("species_id", "3702"))
    genome_token = config.get("genome_token")
    if not genome_token:
        raise ValueError("genome_token is required")
    gokegg_dir = str(config.get("gokegg_dir", MAIN_DIR / "species" / "gokegg"))
    gene_info_dir = str(config.get("gene_info_dir", MAIN_DIR / "species" / "gene-info"))
    id_xref_dir = str(config.get("id_xref_dir", MAIN_DIR / "species" / "id_xref"))

    resolver = ReferenceGenomeResolver(
        str(config.get("species_ref_csv", MAIN_DIR / "species" / "species_reference_genomes.csv")),
        gokegg_dir,
        gene_info_dir,
        id_xref_dir,
        species_id=species_id,
        genome_token=genome_token,
    )
    resolved = resolver.resolve(genes)
    return {
        **resolved,
        "species_id": resolved.get("taxid") or species_id,
        "gokegg_csv": resolved["gokegg_path"],
    }


def run_geneprofiler(config: dict[str, Any]) -> dict[str, Any]:
    genes = read_genes(config["input_genes"])
    resolved = resolve_genes(genes, config)
    output_base = Path(config.get("output_name", "gene_analysis"))
    output_dir = output_base / "geneprofiler_agent"
    output_dir.mkdir(parents=True, exist_ok=True)

    profiler_path = output_dir / "GeneProfiler.json"
    mapping = resolved["gene_id_mapping"]
    conversions = [
        {
            "original_gene_id": item.get("input_gene"),
            "converted_gene_id": item.get("converted_gene"),
            "namespace": item.get("namespace", ""),
        }
        for item in mapping
        if item.get("converted") and item.get("input_gene") != item.get("converted_gene")
    ]
    conversion_path = None
    if conversions:
        conversion_path = output_dir / "gene_id_conversion_map.csv"
        with conversion_path.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(
                handle,
                fieldnames=["original_gene_id", "converted_gene_id", "namespace"],
            )
            writer.writeheader()
            writer.writerows(conversions)

    # Idempotency is delegated to the tool layer (geneagent.tools decides whether to recompute
    # by parameter hash); the raw "skip if GeneProfiler.json exists" cache is intentionally not
    # done here — that would silently reuse old annotations on reruns with changed inputs.
    gene_info_path = Path(resolved["gene_info_path"])
    if not gene_info_path.exists():
        raise FileNotFoundError(f"gene functional annotation file does not exist: {gene_info_path}")
    # gene_annotation.py in the same directory (digit-leading directories cannot appear in
    # import statements): when run directly as a script this directory is already on sys.path;
    # when loaded externally, add it before importing.
    _here = str(Path(__file__).resolve().parent)
    if _here not in sys.path:
        sys.path.insert(0, _here)
    from gene_annotation import GeneProfiler

    profiler = GeneProfiler(
        gene_info_path=str(gene_info_path),
        input_genes=genes,
        gene_id_mapping=mapping,
        species=resolved["species_id"],
    )
    profiler.get_uniprot_info().to_json(profiler_path, indent=2)

    return {
        "genes": genes,
        "gene_profiler_path": str(profiler_path),
        "conversion_map_path": str(conversion_path) if conversion_path else None,
        "output_base": str(output_base),
    }


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Run the GeneProfiler Agent standalone")
    parser.add_argument("--input_genes", required=True, help="single-column, headerless gene CSV")
    parser.add_argument("--output_name", default="gene_analysis", help="output root directory")
    parser.add_argument("--species_id", default="3702", help="species NCBI Taxonomy ID")
    parser.add_argument("--genome_token", required=True, help="reference genome token, e.g. ZS11.v0 or NCBI")
    parser.add_argument("--gokegg_dir", default=str(MAIN_DIR / "species" / "gokegg"))
    parser.add_argument("--gene_info_dir", default=str(MAIN_DIR / "species" / "gene-info"))
    parser.add_argument("--id_xref_dir", default=str(MAIN_DIR / "species" / "id_xref"))
    parser.add_argument(
        "--species_ref_csv",
        default=str(MAIN_DIR / "species" / "species_reference_genomes.csv"),
    )
    return parser


def main() -> None:
    config = vars(build_parser().parse_args())
    result = run_geneprofiler(config)
    print(f"GeneProfiler: {result['gene_profiler_path']}")


if __name__ == "__main__":
    main()
