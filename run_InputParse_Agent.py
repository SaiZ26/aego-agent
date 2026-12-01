#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""Run the InputParse_Agent (input gene table detection + splitting/extraction) independently.

Calls main/agents/InputParse_Agent/1_Detect_extract/input_profiler.py:

    1. Detect the input gene table type:
         gene_only    gene IDs only (single column, or multiple columns with no
                      logFC/expression signal) — zero LLM calls
         de           contains logFC differential expression results
         expression   no logFC but has expression columns (baseMean/TPM/FPKM/counts ...)
    2. Multi-column tables with signal: code detection + LLM judgment (GLM_*) are
       fused into a final decision; if the LLM fails, automatically fall back to
       the code-based result
    3. Split and extract (cached in <stem>.parsed/ next to the input file):
         genes.csv             single gene column, deduplicated order-preserving (always produced)
         de_table.csv          gene, logFC, padj?, baseMean? + other columns kept under original names
         expression_table.csv  gene, expression, <other columns kept under original names>
         input_profile.json    decision process and output inventory (sha256 cache key, --force recompute)

Usage:
    python run_InputParse_Agent.py --input_genes case/data/xxx/xxx.csv
    python run_InputParse_Agent.py --input_genes a.csv --no_llm --force
    python run_InputParse_Agent.py --input_genes a.csv --logfc_col 'xxx_FC'   # manual override

Pipeline integration: run_pipeline.py runs this runner automatically before each
stage and publishes a copy of the manifest to
<output_name>/InputParse_Agent/input_profile.json, so that
run_GenePrioritizer_Agent.py / run_Mechanism_Agent.py can auto-discover the
derived DE table / expression table when run independently.

LLM privacy note: the decision step sends table headers, column profiles, and the
first 5 sample rows to the GLM service configured in main/.env; --no_llm
disables this entirely.
"""

from __future__ import annotations

import argparse
import shutil
import sys
import time
from pathlib import Path

ROOT_DIR = Path(__file__).resolve().parent
MAIN_DIR = ROOT_DIR / "main"
PROFILER = (MAIN_DIR / "agents" / "InputParse_Agent" / "1_Detect_extract"
            / "input_profiler.py")

# Windows consoles default to GBK; force UTF-8 to avoid errors printing Chinese
for _stream in (sys.stdout, sys.stderr):
    try:
        _stream.reconfigure(encoding="utf-8")
    except (AttributeError, ValueError):
        pass

sys.path.insert(0, str(PROFILER.parent))
from input_profiler import build_parser, profile_input  # noqa: E402


def publish_manifest(manifest: dict, output_name: str | None) -> None:
    """Publish a copy of the manifest to <output_name>/InputParse_Agent/ for downstream runners to discover."""
    if not output_name:
        return
    dest = Path(output_name) / "InputParse_Agent"
    dest.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(Path(manifest["outputs"]["genes_csv"]).parent / "input_profile.json",
                    dest / "input_profile.json")
    print(f"[InputParse_Agent] manifest copy: {dest / 'input_profile.json'}")


def main() -> None:
    parser = build_parser()
    # --output_name: passed in by the pipeline to publish a manifest copy (can be omitted when run standalone)
    parser.add_argument("--output_name", default=None, help=argparse.SUPPRESS)
    args = parser.parse_args()

    t0 = time.perf_counter()
    manifest = profile_input(
        args.input_genes, args.out_dir,
        input_type=args.input_type, gene_col=args.gene_col,
        logfc_col=args.logfc_col, padj_col=args.padj_col, expr_cols=args.expr_cols,
        use_llm=not args.no_llm, api_url=args.api_url, api_key=args.api_key,
        model=args.llm_model, force=args.force,
    )
    publish_manifest(manifest, args.output_name)
    print(f"[timing] InputParse_Agent/1_Detect_extract\t{time.perf_counter() - t0:.1f}")


if __name__ == "__main__":
    main()
