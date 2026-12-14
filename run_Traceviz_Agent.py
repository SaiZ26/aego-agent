#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""Run the Traceviz Agent (gene provenance explainable network HTML) independently.

Calls the refactored main/agents/Traceviz_Agent/build_trace_network.py to build a
single self-contained offline HTML gene provenance network from the artifacts of
a pipeline run: starting from the RRA-ranked genes, it organizes final_score
components, themes, GO/KEGG entry groups, GeneProfiler evidence, PPI partners,
Mechanism edges, and LLM explanations into an interactive ECharts network
(opens directly via file://, no external links).

Inputs (new layout preferred, old numbering/flat legacy names as automatic
fallback; handled by data_loading.resolve):
    <output>/BioTheme_Agent/{1_Detect_extract,2_Enrich,3_Themebuild,4_Gene_annotate,5_Evidence_map}/
    <output>/GenePrioritizer_Agent/2_Gene_evidence/gene_rank.json    network skeleton starting point
    <output>/GenePrioritizer_Agent/3_Gene_Rank/stage2_final_ranking.csv  RRA ranking
    <output>/GenePrioritizer_Agent/1_Gene_PPI/                       PPI edges (optional)
    <output>/Mechanism_Agent/03_final/                               mechanism edges (optional)

Outputs:
    <output>/Traceviz_Agent/
        trace_network.html   data + ECharts + LLM explanations fully embedded (typically 1~10 MB)
        llm_cache.json       LLM explanation cache (content-hashed; reruns only compute increments)
        build_meta.json      build metadata (includes a provenance audit section)

Usage (defaults match the current task of this project):
    python run_Traceviz_Agent.py                     # out/new, Top-20, LLM explanations for top 20 genes
    python run_Traceviz_Agent.py --top 50 --llm_genes 50
    python run_Traceviz_Agent.py --no_llm            # purely deterministic build (0 LLM calls)
    python run_Traceviz_Agent.py --llm_cache_only    # only replay existing cache, no calls made

Prerequisites: results of BioTheme_Agent and GenePrioritizer_Agent must already
exist under <output_name> (run run_BioTheme_Agent.py +
run_GenePrioritizer_Agent.py first; Mechanism_Agent output is optional — when
missing, mechanism edges are not merged into the provenance network).

LLM configuration is read from main/.env (GLM_BASE_URL / GLM_API_KEY /
GLM_MODEL_NAME; legacy keys BASE_URL / API_KEY / MODEL as fallback); GLM_THINKING
controls the chain of thought. When the key is missing, the LLM stage is skipped
automatically (no error) and the deterministic network is still produced.
"""

from __future__ import annotations

import argparse
import importlib.util
import os
import sys
import time
from pathlib import Path

# Avoid the OpenMP duplicate-lib crash from numpy(MKL)+torch; must be set before importing torch.
os.environ.setdefault("KMP_DUPLICATE_LIB_OK", "TRUE")

ROOT_DIR = Path(__file__).resolve().parent
MAIN_DIR = ROOT_DIR / "main"
AGENT_DIR = MAIN_DIR / "agents" / "Traceviz_Agent"
AGENT_SCRIPT = AGENT_DIR / "build_trace_network.py"

# build_trace_network.py imports sibling modules by plain module names
# (from data_loading import ...), so the agent directory must be inserted into
# sys.path before loading it by path.
sys.path.insert(0, str(AGENT_DIR))

# Windows consoles default to GBK; printing Chinese/emoji triggers
# UnicodeEncodeError; force UTF-8 instead.
for _stream in (sys.stdout, sys.stderr):
    try:
        _stream.reconfigure(encoding="utf-8")
    except (AttributeError, ValueError):
        pass

from dotenv import load_dotenv

load_dotenv(MAIN_DIR / ".env")


def _load_agent_module():
    """Load the agent module by path and register it in sys.modules (the agent directory is already in sys.path)."""
    if not AGENT_SCRIPT.exists():
        raise FileNotFoundError(f"Traceviz Agent script not found: {AGENT_SCRIPT}")
    spec = importlib.util.spec_from_file_location("build_trace_network", AGENT_SCRIPT)
    module = importlib.util.module_from_spec(spec)
    # Register before exec: the module top level imports sibling modules by plain name
    sys.modules["build_trace_network"] = module
    spec.loader.exec_module(module)
    return module


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Run the Traceviz Agent (gene provenance explainable network HTML) independently"
    )
    # --- Basic arguments (defaults match the current task of this project) ---
    parser.add_argument("--output_name", default="out/new",
                        help="analysis output root directory (must already contain BioTheme/GenePrioritizer results)")
    parser.add_argument("--top", type=int, default=20,
                        help="default number of Top-N genes in the HTML (10/20/50/-1 all)")
    # --- LLM explanations (stage 3) ---
    parser.add_argument("--no_llm", action="store_true",
                        help="skip the LLM explanation stage (does not touch the cache)")
    parser.add_argument("--llm_cache_only", action="store_true",
                        help="only replay the existing llm_cache, no LLM calls are made")
    parser.add_argument("--llm_genes", type=int, default=20,
                        help="number of gene-level LLM explanations (by RRA rank, default 20)")
    # --- Build options ---
    parser.add_argument("--skip_checks", action="store_true",
                        help="skip the verify_bundle self-check")
    parser.add_argument("--refresh_echarts", action="store_true",
                        help="force re-downloading echarts.min.js (uses the vendor/ cache by default)")
    parser.add_argument("--open", action="store_true",
                        help="open the HTML in a browser after the build finishes")
    parser.add_argument("--mechanism_dir", default=None,
                        help="mechanism results directory name (relative to the dataset root, default Mechanism_Agent; "
                             "may point to another mechanism output such as mechanism_new)")
    parser.add_argument("--out_dir", default=None,
                        help="output directory (default <output_name>/Traceviz_Agent; "
                             "may point to another results directory)")
    return parser


def build_agent_argv(args: argparse.Namespace) -> list[str]:
    """Translate runner arguments into the CLI argv for build_trace_network.py."""
    argv = [
        str(AGENT_SCRIPT),
        "--dataset", args.output_name,
        "--top", str(args.top),
        "--llm-genes", str(args.llm_genes),
    ]
    if args.no_llm:
        argv.append("--no-llm")
    if args.llm_cache_only:
        argv.append("--llm-cache-only")
    if args.skip_checks:
        argv.append("--skip-checks")
    if args.refresh_echarts:
        argv.append("--refresh-echarts")
    if args.open:
        argv.append("--open")
    if args.mechanism_dir:
        argv += ["--mechanism-dir", args.mechanism_dir]
    if args.out_dir:
        argv += ["--out-dir", args.out_dir]
    return argv


# =========================================================
# Stage-level timing: wrap stdout and record timestamps from the agent's stage marker lines
# =========================================================
# Line substring -> segment start name (the difference between adjacent
# timestamps is that segment's duration; missing segments like --no_llm are skipped)
# Note: marker lines are printed only "after" the corresponding stage completes,
# so each value uses the next segment's start name, making the time windows of
# 0_load_dataset → 1_build_graph → 2_llm_explain → 3_checks_render each cover
# exactly the corresponding work.
_TRACE_MARKS = {
    "loaded": "1_build_graph",
    "graph built": "2_llm_explain",
    "LLM: ": "3_checks_render",       # matches "[traceviz] LLM: <new/cache-hit counts> ..."
    "LLM stage skipped": "3_checks_render",  # matches "--no-llm: LLM stage skipped"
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


def main() -> None:
    args = build_parser().parse_args()
    ag = _load_agent_module()

    argv = build_agent_argv(args)
    print(f"[Traceviz_Agent] calling build_trace_network.main(): {' '.join(argv)}")

    # the agent runs in the same process and prints its stage lines directly —
    # swap stdout to collect timestamps and time each segment
    t_start = time.perf_counter()
    marker = _StageTimingStdout(sys.stdout, _TRACE_MARKS)
    sys.stdout = marker
    old_argv = sys.argv
    sys.argv = argv
    try:
        ag.main()
    finally:
        sys.argv = old_argv
        sys.stdout = marker._wrapped
    _emit_stage_timings(
        "Traceviz_Agent",
        [("0_load_dataset", t_start)] + [(n, marker.events[n]) for n in sorted(marker.events)],
    )

    out_dir = Path(args.out_dir) if args.out_dir else Path(args.output_name) / "Traceviz_Agent"
    html = out_dir / "trace_network.html"
    print(f"\n[Traceviz_Agent] done (output={args.output_name})")
    print(f"  provenance network HTML : {html}")
    if html.is_file():
        print(f"  size                    : {html.stat().st_size / 1e6:.2f} MB")
    for extra in ("build_meta.json", "llm_cache.json"):
        p = out_dir / extra
        if p.is_file():
            print(f"  {extra:<13}: {p}")


if __name__ == "__main__":
    main()
