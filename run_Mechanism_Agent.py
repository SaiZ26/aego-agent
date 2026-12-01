#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""Run the Mechanism Agent (mechanism regulatory network + mechanism explanation text) independently.

Calls the refactored main/agents/Mechanism_Agent/mechanism_generator_rank_aware.py
to build, on top of the GenePrioritizer_Agent ranking results, a directed
mechanism regulatory network with per-edge evidence and mechanism explanation
text (network first, text narrates the network).

Inputs (mirroring the current main/agents/ layout, old directory names as automatic fallback):
    <output>/BioTheme_Agent/2_Themebuild/Thememiner.json            theme definitions
    <output>/BioTheme_Agent/4_Evidence_map/                          annotations/mappings
    <output>/GenePrioritizer_Agent/1_Gene_PPI/                       PPI edges (optional)
    <output>/GenePrioritizer_Agent/2_Gene_evidence/gene_rank.json    scoring
    <output>/GenePrioritizer_Agent/3_Gene_Rank/
        stage2_final_ranking.csv                                     RRA ranking (source of top-N)

Outputs:
    <output>/Mechanism_Agent/
        00_literature/  literature search + LLM screening/summary cache (one JSON per gene + merged summary;
                        automatically preserved on rerun/output clearing, avoiding re-searching; --no_literature disables)
        00_evidence/  evidence graph and direction clues (offline queryable; includes EV-LIT-<gene> literature evidence)
        01_generator/ 02_review/  generation/audit intermediate artifacts
        03_final/     directed_network.tsv + network_summary.json + mechanism text
        04_global/    (--global_synthesis global narrative; gene phenotype direction prediction
                      artifacts such as gene_direction_prediction_direct.csv)

Analysis flow: first run mechanism_generator_rank_aware.py to generate the mechanism
regulatory network and mechanism text, then run gene_direction_predict.py for gene
phenotype direction prediction (positive/negative/unknown, results written to
<output>/Mechanism_Agent/04_global/); --no_direction_predict disables the direction
prediction step.

Analysis scope (priority high to low, pick one of three):
    --gene_ids G1,G2      explicit gene list
    --input_genes a.csv   single-column gene ID CSV (automatically detects and skips a header row)
    --top_n N             top N by RRA rank in stage2_final_ranking.csv (default 20)

Usage (defaults match the current task of this project):
    python run_Mechanism_Agent.py                    # RRA top-20
    python run_Mechanism_Agent.py --top_n 50
    python run_Mechanism_Agent.py --input_genes my_genes.csv
    python run_Mechanism_Agent.py --gene_ids BnaC04G0050900ZS,BnaC01G0240100ZS
    python run_Mechanism_Agent.py --dry_run          # 0 LLM calls, validates batching only
    python run_Mechanism_Agent.py --no_literature    # disable literature search/summary extension
    python run_Mechanism_Agent.py --no_direction_predict  # disable gene phenotype direction prediction

Literature extension (enabled by default): two retrieval pools per gene — the
gene id/symbol ladder pool plus the bare-symbol pool (species constraint removed,
union deduplicated; four sources: Europe PMC / PubMed / OpenAlex / Crossref;
same PMID/DOI merged across sources + preprint→published-version merge, one entry
per work), followed by an LLM seven-boolean screen (annotation/homology + GO+KEGG +
phenotype-condition rules; reviews and papers unrelated to the main phenotype are
vetoed outright; phenotype evidence classified as direct = directly studies the
target phenotype / indirect = same-category phenotype such as other fungal diseases /
                  none = purely mechanistic or a different phenotype category, never selected)
then summarized into EV-LIT-<gene> citable evidence
(supports only undirected associations and the rationale; direction edges still
require independent clues inside the pipeline). Gene symbols come from a
317-species resolution chain (local gene-info/ZS11 tables -> mygene/UniProt/KEGG
online GET chain, strictly validating and rejecting locus echoes;
--no_symbol_online disables the online step). External access to the above APIs is required.

Prerequisites: results of BioTheme_Agent and GenePrioritizer_Agent must already
exist under <output_name> (run run_BioTheme_Agent.py + run_GenePrioritizer_Agent.py first).

LLM configuration is read from main/.env (GLM_* / BASE_URL / API_KEY / MODEL),
overridable via --api_url / --api_key / --model. Expression direction extension:
when dispatched by run_pipeline, the InputParse_Agent-derived DE table is forwarded
automatically (canonical column names gene/logFC/padj/baseMean); when run
standalone without --deg_table, the DE table is auto-discovered from the
<output>/InputParse_Agent/ manifest, disabled if absent; pass a CSV path to
--deg_table to enable explicitly, or pass an empty string "" to force-disable.
"""

from __future__ import annotations

import argparse
import importlib.util
import json
import os
import subprocess
import sys
import time
from pathlib import Path
from typing import Any

# Avoid the OpenMP duplicate-lib crash from numpy(MKL)+torch; must be set before importing torch.
os.environ.setdefault("KMP_DUPLICATE_LIB_OK", "TRUE")

ROOT_DIR = Path(__file__).resolve().parent
MAIN_DIR = ROOT_DIR / "main"
AGENT_SCRIPT = MAIN_DIR / "agents" / "Mechanism_Agent" / "mechanism_generator_rank_aware.py"
PREDICT_SCRIPT = MAIN_DIR / "agents" / "Mechanism_Agent" / "gene_direction_predict.py"

# Windows consoles default to GBK; printing Chinese/emoji triggers UnicodeEncodeError; force UTF-8.
for _stream in (sys.stdout, sys.stderr):
    try:
        _stream.reconfigure(encoding="utf-8")
    except (AttributeError, ValueError):
        pass

from dotenv import load_dotenv

load_dotenv(MAIN_DIR / ".env")


def _load_agent_module():
    """Load the agent module by path (main/agents is not a package, and the module handles its own .env loading and default resolution)."""
    if not AGENT_SCRIPT.exists():
        raise FileNotFoundError(f"Mechanism Agent script not found: {AGENT_SCRIPT}")
    spec = importlib.util.spec_from_file_location("mechanism_generator_rank_aware", AGENT_SCRIPT)
    module = importlib.util.module_from_spec(spec)
    # register before exec: the module top level reads .env / builds DEFAULT_* constants
    sys.modules["mechanism_generator_rank_aware"] = module
    spec.loader.exec_module(module)
    return module


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="run the Mechanism Agent independently (mechanism regulatory network + mechanism explanation text)"
    )
    # --- basic arguments (defaults match the current task of this project) ---
    parser.add_argument("--output_name", default="out/new",
                        help="analysis output root directory (must already contain BioTheme/GenePrioritizer results)")
    parser.add_argument("--background", default="input/background.yaml",
                        help="experiment background YAML/text")
    parser.add_argument("--mechanism_dir", default="Mechanism_Agent",
                        help="output subdirectory for this agent (default Mechanism_Agent, mirrors main/agents/)")
    parser.add_argument("--no_clear_output", action="store_true",
                        help="keep existing content in mechanism_dir (cleared by default before running, ensuring a consistent single run)")
    # --- analysis scope (priority: gene_ids > input_genes > top_n/default) ---
    parser.add_argument("--gene_ids", default=None,
                        help="comma-separated explicit gene list (highest priority)")
    parser.add_argument("--input_genes", default=None,
                        help="single-column gene ID CSV (automatically detects and skips a header row)")
    parser.add_argument("--top_n", type=int, default=None,
                        help="take the top N genes by RRA rank (stage2_final_ranking.csv); default 20")
    parser.add_argument("--top_families", type=int, default=None,
                        help="take all genes of the top N gene families (family rank = sum of final_score within the family)")
    # --- batching and network construction ---
    parser.add_argument("--batch_size", type=int, default=15, help="genes per LLM batch")
    parser.add_argument("--batch_overlap", type=int, default=3, help="sliding-window overlap for the largest connected component")
    parser.add_argument("--max_genes", type=int, default=300, help="upper bound on the universe gene count")
    parser.add_argument("--ppi_edge_min", type=float, default=0.5, help="PPI edge-building score threshold")
    parser.add_argument("--shared_theme_conf_min", type=float, default=0.75,
                        help="mapping confidence threshold for building shared-theme edges")
    parser.add_argument("--relation_mode", choices=["both", "pairs_only", "effects_only"],
                        default="both")
    parser.add_argument("--pair_evidence_max", type=int, default=None,
                        help="per-payload cap on gene-pair evidence (defaults to the agent built-in value)")
    parser.add_argument("--no_reduce_top_theme", action="store_true",
                        help="keep all themes per gene (by default only the highest-confidence theme is kept)")
    # --- expression direction extension (DEG table) ---
    parser.add_argument("--deg_table", default=None,
                        help="DEG table CSV (gene column + logFC column, enables the expression direction extension); "
                             "by default auto-discovers the InputParse_Agent-derived DE table (disabled if absent); "
                             "pass an empty string \"\" to force-disable")
    parser.add_argument("--deg_label", action="append", default=None,
                        help="label for each DEG table (defaults rep1/rep2/...)")
    parser.add_argument("--gene_id_col", default="gene", help="gene column name in the DEG table (default gene)")
    parser.add_argument("--logfc_col", default="combined_logFC",
                        help="logFC column name (default combined_logFC)")
    parser.add_argument("--padj_col", default="padj",
                        help="padj column name (significance filtering is skipped automatically when the column is missing)")
    parser.add_argument("--padj_max", type=float, default=0.05)
    parser.add_argument("--logfc_min", type=float, default=1.0,
                        help="genes below this value have their expr_status downgraded to weak")
    parser.add_argument("--basemean_col", default="baseMean", help="expression column name")
    # --- LLM credentials and concurrency ---
    parser.add_argument("--api_url", default=None, help="override main/.env BASE_URL")
    parser.add_argument("--api_key", default=None, help="override main/.env API_KEY")
    parser.add_argument("--model", default=None, help="override main/.env MODEL")
    parser.add_argument("--generator_api_url", default=None)
    parser.add_argument("--generator_api_key", default=None)
    parser.add_argument("--generator_model", default=None)
    parser.add_argument("--reviewer_api_url", default=None)
    parser.add_argument("--reviewer_api_key", default=None)
    parser.add_argument("--reviewer_model", default=None)
    parser.add_argument("--generator_workers", type=int, default=8)
    parser.add_argument("--reviewer_workers", type=int, default=8)
    parser.add_argument("--no_review", action="store_true", help="skip the independent audit")
    parser.add_argument("--thinking", action="store_true",
                        help="enable the model chain of thought (off by default to guarantee deterministic JSON)")
    # --- gene phenotype direction prediction (gene_direction_predict.py, writes to 04_global/) ---
    parser.add_argument("--no_direction_predict", action="store_true",
                        help="disable the gene phenotype direction prediction step (by default runs after the mechanism network is generated, "
                             "results written to <output>/Mechanism_Agent/04_global/)")
    parser.add_argument("--direction_llm_workers", type=int, default=6,
                        help="number of concurrent LLM threads for direction prediction (default 6)")
    parser.add_argument("--direction_consistency_check", action="store_true",
                        help="direction prediction: shuffle the literature order and re-judge once; inconsistent directions -> unknown")
    parser.add_argument("--direction_model", default=None,
                        help="model used for direction prediction (defaults to GLM_MODEL_NAME from main/.env)")
    # --- misc ---
    parser.add_argument("--dry_run", action="store_true",
                        help="only prepare batches and print the plan (0 LLM calls)")
    parser.add_argument("--global_synthesis", action="store_true",
                        help="Pass 2: cross-module global narrative (requires >=2 modules)")
    parser.add_argument("--synthesis_model", default=None, help="global synthesis model (defaults to --model)")
    # --- literature extension (Europe PMC / PubMed / OpenAlex / Crossref four-source search + LLM screening/summary) ---
    parser.add_argument("--no_literature", action="store_false", dest="literature_enabled",
                        help="disable the literature search/summary extension (enabled by default; disabling restores pre-extension behavior)")
    parser.add_argument("--literature_model", default=None,
                        help="model used for literature summarization (defaults to --model)")
    parser.add_argument("--ncbi_api_key", default=None,
                        help="optional NCBI api_key (raises E-utilities rate limit from 3/s to 10/s)")
    parser.add_argument("--no_symbol_online", action="store_false", dest="symbol_online",
                        help="disable online gene symbol resolution (mygene/UniProt/KEGG GET chain; "
                             "enabled by default, goes online only when local gene-info/ZS11 tables cannot determine the symbol)")
    parser.add_argument("--lit_workers", type=int, default=4,
                        help="number of concurrent threads for literature search + summarization (default 4)")
    return parser


# =========================================================
# Stage-level timing: wrap stdout and record timestamps from the agent's stage marker lines
# =========================================================
# Line substring -> segment start name (the difference between adjacent timestamps is that segment's duration; missing segments like --no_review are skipped automatically)
_MECH_MARKS = {
    "Generator phase:": "1_generator",
    "Reviewer phase:": "2_reviewer",
    "Narrator phase:": "3_narrator_final",
}


class _StageTimingStdout:
    """Pass-through stdout; matches stage marker lines per line and records each segment's start time (perf_counter)."""

    def __init__(self, wrapped, marks: dict[str, str]):
        self._wrapped = wrapped
        self._marks = marks
        self._buf = ""
        self.events: dict[str, float] = {}  # segment name -> timestamp

    def write(self, s):
        self._buf += s
        while "\n" in self._buf:
            line, self._buf = self._buf.split("\n", 1)
            for mark, name in self._marks.items():
                if mark in line and name not in self.events:
                    self.events[name] = time.perf_counter()
        return self._wrapped.write(s)

    def flush(self):
        return self._wrapped.flush()

    def __getattr__(self, item):  # pass through other attributes such as encoding
        return getattr(self._wrapped, item)


def _emit_stage_timings(agent_dir: str, points: list[tuple[str, float]]) -> None:
    """points = [(segment name, segment start time)] in occurrence order; adjacent differences are durations, the last segment runs to now."""
    now = time.perf_counter()
    for i, (name, t0) in enumerate(points):
        t1 = points[i + 1][1] if i + 1 < len(points) else now
        if t1 > t0:
            print(f"[timing] {agent_dir}/{name}\t{t1 - t0:.1f}")


def _run_direction_predict(args: argparse.Namespace, output_name: str,
                           deg_table: str | None = None) -> bool:
    """Run gene_direction_predict.py as a subprocess (results written to <output>/Mechanism_Agent/04_global/).

    Returns True for a successful run/skip, False for a failure."""
    if not PREDICT_SCRIPT.exists():
        print(f"[Mechanism_Agent] direction prediction script not found, skipping: {PREDICT_SCRIPT}")
        return True
    cmd = [
        sys.executable, str(PREDICT_SCRIPT),
        "--output_name", output_name,
        "--llm_workers", str(args.direction_llm_workers),
    ]
    if deg_table:
        cmd += ["--deg_table", deg_table]
    if args.direction_model:
        cmd += ["--model", args.direction_model]
    if args.direction_consistency_check:
        cmd.append("--consistency_check")
    print(f"\n[Mechanism_Agent] running gene phenotype direction prediction: {' '.join(cmd)}", flush=True)
    t0 = time.perf_counter()
    proc = subprocess.run(cmd)
    elapsed = time.perf_counter() - t0
    if proc.returncode != 0:
        print(f"[Mechanism_Agent] direction prediction failed (rc={proc.returncode}, "
              f"took {elapsed:.0f}s)", flush=True)
        return False
    print(f"[Mechanism_Agent] direction prediction done, took {elapsed:.0f}s "
          f"(results: {Path(output_name) / 'Mechanism_Agent' / '04_global'})", flush=True)
    return True


def _manifest_de_table(output_name: str) -> Path | None:
    """Discover the derived DE table from the InputParse_Agent manifest (expression tables are not consumed)."""
    manifest = Path(output_name) / "InputParse_Agent" / "input_profile.json"
    if not manifest.is_file():
        return None
    try:
        obj = json.loads(manifest.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
        return None
    rel = (obj.get("outputs") or {}).get("de_table")
    path = Path(rel) if rel else None
    if path is not None and path.is_file():
        print(f"[Mechanism_Agent] using InputParse_Agent-derived DE table: {path}")
        return path
    return None


def main() -> None:
    args = build_parser().parse_args()
    ag = _load_agent_module()

    # DEG table: --deg_table explicit (empty string "" force-disables) > otherwise auto-discover
    # the InputParse-derived DE table; only DE tables are accepted, expression tables are not
    # consumed (expression levels do not participate in direction judgment).
    deg_tables: list[str] = []
    derived_de = None
    if args.deg_table is not None:
        if args.deg_table:
            deg_path = Path(args.deg_table)
            if deg_path.is_file():
                deg_tables.append(str(deg_path))
            else:
                print(f"[Mechanism_Agent] DEG table not found, expression direction extension disabled: {args.deg_table}")
    else:
        derived_de = _manifest_de_table(args.output_name)
        if derived_de is not None:
            deg_tables.append(str(derived_de))

    # canonical column names of InputParse-derived tables: gene / logFC / padj / baseMean
    gene_id_col = "gene" if derived_de is not None else args.gene_id_col
    logfc_col = "logFC" if derived_de is not None else args.logfc_col
    padj_col = "padj" if derived_de is not None else args.padj_col
    basemean_col = "baseMean" if derived_de is not None else args.basemean_col

    config: dict[str, Any] = {
        "output_name": args.output_name,
        "background": args.background,
        "gene_ids": args.gene_ids,
        "input_genes": args.input_genes,
        "top_n": args.top_n,
        "top_families": args.top_families,
        "mechanism_dir": args.mechanism_dir,
        "clear_output": not args.no_clear_output,
        "batch_size": args.batch_size, "batch_overlap": args.batch_overlap,
        "ppi_edge_min": args.ppi_edge_min,
        "max_genes": args.max_genes,
        "relation_mode": args.relation_mode,
        "shared_theme_conf_min": args.shared_theme_conf_min,
        "pair_evidence_max": (args.pair_evidence_max
                              if args.pair_evidence_max is not None else ag.DEFAULT_PAIR_EVIDENCE_MAX),
        "reduce_top_theme": not args.no_reduce_top_theme,
        "evidence_top_k": None,
        "api_url": args.api_url, "api_key": args.api_key, "model": args.model,
        "generator_api_url": args.generator_api_url,
        "generator_api_key": args.generator_api_key,
        "generator_model": args.generator_model,
        "reviewer_api_url": args.reviewer_api_url,
        "reviewer_api_key": args.reviewer_api_key,
        "reviewer_model": args.reviewer_model,
        "generator_workers": args.generator_workers,
        "reviewer_workers": args.reviewer_workers,
        "no_review": args.no_review,
        "thinking_enabled": args.thinking,
        "deg_tables": deg_tables,
        "deg_labels": args.deg_label,
        "gene_id_col": gene_id_col,
        "logfc_col": logfc_col,
        "padj_col": padj_col,
        "padj_max": args.padj_max,
        "logfc_min": args.logfc_min,
        "basemean_col": basemean_col,
        "dry_run": args.dry_run,
        "global_synthesis": args.global_synthesis,
        "synthesis_model": args.synthesis_model,
        "literature_enabled": args.literature_enabled,
        "lit_workers": args.lit_workers,
        "literature_model": args.literature_model,
        "ncbi_api_key": args.ncbi_api_key,
        "symbol_online": args.symbol_online,
    }

    # the agent runs in the same process and prints its stage lines directly —
    # swap stdout to collect timestamps and time each segment
    t_start = time.perf_counter()
    marker = _StageTimingStdout(sys.stdout, _MECH_MARKS)
    sys.stdout = marker
    try:
        result = ag.run_mechanism_gene_centric(config)
    finally:
        sys.stdout = marker._wrapped
    _emit_stage_timings(
        "Mechanism_Agent",
        [("0_prepare", t_start)] + [(n, marker.events[n]) for n in sorted(marker.events)],
    )

    print(f"\n[Mechanism_Agent] done (output_base={config['output_name']})")
    mech = Path(config["output_name"]) / config["mechanism_dir"]
    final_dir = mech / "03_final"
    if result.get("dry_run"):
        print(f"  (dry-run: {result['n_batches']} batches, 0 LLM calls; recorded in {mech / 'batches'})")
        return
    print(f"  mechanism network/text : {final_dir}")
    if final_dir.is_dir():
        for p in sorted(final_dir.iterdir()):
            print(f"    - {p.name}")
    print(f"  audit stats            : pass={result.get('n_pass')}, revise={result.get('n_revise')}, "
          f"edge claims={result.get('n_claims')}")

    # step 2: gene phenotype direction prediction (enabled by default; skipped by --dry_run or --no_direction_predict)
    if args.dry_run:
        return
    if args.no_direction_predict:
        print("[Mechanism_Agent] gene phenotype direction prediction skipped (--no_direction_predict)")
        return
    if not _run_direction_predict(
            args, config["output_name"],
            deg_tables[0] if deg_tables else None):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
