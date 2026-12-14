#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""Run the GenePrioritizer Agent (3 ordered steps) independently.

Runs the three sequentially numbered step subdirectories under the refactored
main/agents/GenePrioritizer_Agent/ (each step's orchestration driver and analysis
functions live in the same directory, e.g. 1_Gene_PPI/run_theme_ppi.py +
build_ppi_features.py; gene annotation and evidence mapping were merged into
BioTheme_Agent, orchestrated by run_BioTheme_Agent.py):

    1_Gene_PPI        external PPI API all-pairs prediction + feature compression
    2_Gene_evidence   deterministic two-factor scoring (formerly Geneprioritizer)
    3_Gene_Rank       RRA multi-signal ranking (degrades automatically to the available signal subset when DE/network edge tables are missing)

Usage (defaults match the current task of this project):
    python run_GenePrioritizer_Agent.py
    # equivalent to
    python run_GenePrioritizer_Agent.py \
      --background input-clean-new/background.yaml \
      --output_name out/new \
      --species_id 3708 --genome_token ZS11.v0 --species bnapus

Output layout (mirrors the <Agent>/<step> directories of main/agents/):
    <output_name>/BioTheme_Agent/{1_Detect_extract, 2_Enrich, 3_Themebuild,
        4_Gene_annotate, 5_Evidence_map}/             (produced by run_BioTheme_Agent.py)
    <output_name>/GenePrioritizer_Agent/{1_Gene_PPI, 2_Gene_evidence,
        3_Gene_Rank}/
The agent code internally still reads/writes the old directory names (evidence_agent/
etc.) and chains across steps by the old names, so at runtime _adopt_legacy_layout
first moves results back to the old names, and after finishing _publish_agent_layout
publishes everything uniformly.

Prerequisites: BioTheme_Agent output must already exist under <output_name> (either
the new BioTheme_Agent/ layout or the legacy thememiner_agent/ + enrich_agent/
names; automatically relocated before running); run run_BioTheme_Agent.py first to
produce it.

LLM configuration is read from main/.env (GLM_* / BASE_URL / API_KEY / MODEL),
overridable via --api_url / --api_key / --model.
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
AGENT_DIR = MAIN_DIR / "agents" / "GenePrioritizer_Agent"
# step modules depend on go_enrich etc. under main/;
# genome_resolver.py now lives in main/utils/ (top-level `from genome_resolver import ...` stays compatible)
sys.path.insert(0, str(MAIN_DIR))
sys.path.insert(0, str(MAIN_DIR / "utils"))

# Windows consoles default to GBK; printing Chinese/emoji triggers UnicodeEncodeError; force UTF-8.
for _stream in (sys.stdout, sys.stderr):
    try:
        _stream.reconfigure(encoding="utf-8")
    except (AttributeError, ValueError):
        pass

from dotenv import load_dotenv

load_dotenv(MAIN_DIR / ".env")


def _env(key: str, default: str = "") -> str:
    """Read a main/.env config entry (tolerates surrounding quotes/whitespace)."""
    val = os.environ.get(key)
    return val.strip().strip('"').strip("'") if val else default


def _load_step_module(step_dir: str, filename: str, module_name: str):
    """Load a step module by path (directory names start with digits and cannot be written in import statements)."""
    path = AGENT_DIR / step_dir / filename
    if not path.exists():
        raise FileNotFoundError(f"GenePrioritizer Agent step module not found: {path}")
    spec = importlib.util.spec_from_file_location(module_name, path)
    module = importlib.util.module_from_spec(spec)
    # register before exec: mechanisms like dataclasses inside the module resolve annotations via sys.modules[__name__]
    sys.modules[module_name] = module
    spec.loader.exec_module(module)
    return module


# =========================================================
# Output directory layout: old names <-> new <Agent>/<step> layout mirroring main/agents/
# =========================================================
# The agent code hard-codes the old directory names (evidence_agent/ etc.)
# internally and chains across steps reading by the old names; we do not modify
# them: results are written under the old names at runtime, then moved into the
# new layout after finishing, and moved back before the next run.
# The BioTheme step mappings (enrich/thememiner/geneprofiler/evidence) are also
# listed here: this agent must adopt them back to the old names before reading
# their artifacts.
_STEP_DIR_MAP: list[tuple[str, str]] = [
    # (old relative path,                          new relative path)
    ("enrich_agent", "BioTheme_Agent/2_Enrich"),
    ("thememiner_agent", "BioTheme_Agent/3_Themebuild"),
    ("evidence_agent", "BioTheme_Agent/5_Evidence_map"),
    ("evidence_agent/ppi_api", "GenePrioritizer_Agent/1_Gene_PPI"),
    ("geneprioritizer_agent", "GenePrioritizer_Agent/2_Gene_evidence"),
    ("gene_rank_agent", "GenePrioritizer_Agent/3_Gene_Rank"),
]

# Pre-migration BioTheme_Agent step paths (before 1_Detect_extract was merged in)
_PREV_STEP_ALIASES: dict[str, str] = {
    "enrich_agent": "BioTheme_Agent/1_Enrich",
    "thememiner_agent": "BioTheme_Agent/2_Themebuild",
    "evidence_agent": "BioTheme_Agent/4_Evidence_map",
}


def _move_merge(src: Path, dst: Path) -> None:
    """Move src to dst; if dst already exists, merge item by item, with src (the newer result) winning on name clashes."""
    if not dst.exists():
        dst.parent.mkdir(parents=True, exist_ok=True)
        src.rename(dst)
        return
    if src.is_dir():
        dst.mkdir(parents=True, exist_ok=True)
        for child in list(src.iterdir()):
            _move_merge(child, dst / child.name)
        src.rmdir()
    else:
        src.replace(dst)


def _adopt_legacy_layout(output_base: Path) -> None:
    """Before running: when the new layout has results but the old names are missing, move them back (the agent only recognizes old names, enabling resume/chaining).

    Outer directories are restored first (evidence_agent before its inner
    ppi_api), hence sorted by path depth ascending."""
    for legacy_rel, new_rel in sorted(_STEP_DIR_MAP, key=lambda p: p[0].count("/")):
        legacy, new = output_base / legacy_rel, output_base / new_rel
        if legacy.exists():
            continue
        if new.is_dir():
            _move_merge(new, legacy)
            print(f"[layout] adopted {new_rel} -> {legacy_rel} (old directory names during runtime)")
        elif legacy_rel in _PREV_STEP_ALIASES:
            prev_rel = _PREV_STEP_ALIASES[legacy_rel]
            prev = output_base / prev_rel
            if prev.is_dir():
                _move_merge(prev, legacy)
                print(f"[layout] adopted {prev_rel} -> {legacy_rel} (old directory names during runtime)")


def _publish_agent_layout(output_base: Path) -> None:
    """After running: publish old-name results to the new <Agent>/<step> layout mirroring main/agents/.

    The nested ppi_api is moved out first, then the outer evidence_agent, hence
    sorted by path depth descending."""
    for legacy_rel, new_rel in sorted(_STEP_DIR_MAP, key=lambda p: -p[0].count("/")):
        legacy = output_base / legacy_rel
        if legacy.exists():
            _move_merge(legacy, output_base / new_rel)
            print(f"[layout] published {legacy_rel} -> {new_rel}")


# =========================================================
# Step 1: 1_Gene_PPI — external PPI API prediction + per-gene feature compression
# =========================================================
def step1_gene_ppi(config: dict[str, Any]) -> dict[str, Any]:
    """run_theme_ppi.py runs all-pairs prediction over each theme's mapped genes (the script
    supports checkpoint-based resume), and build_ppi_features.py compresses the edge table
    into ppi_gene_features.json. Uses the external PPI API; with many themes this takes
    hours — use --skip_ppi to skip."""
    output_base = config["output_name"]
    ppi_scripts = AGENT_DIR / "1_Gene_PPI"

    cmd = [
        sys.executable, str(ppi_scripts / "run_theme_ppi.py"),
        "--output-base", str(output_base), "--all-themes",
        "--species", str(config.get("ppi_species", "bnapus")),
        "--version", str(config.get("ppi_version", "ZS11.v0")),
        "--large-request-mode", str(config.get("ppi_large_request_mode", "async")),
        "--max-wait", str(config.get("ppi_max_wait", 7200)),
    ]
    if config.get("ppi_dry_run"):
        cmd.append("--dry-run")
    print(f"[1_Gene_PPI] {' '.join(cmd)}")
    subprocess.run(cmd, check=True, cwd=str(ROOT_DIR))

    if config.get("ppi_dry_run"):
        return {"ppi_dir": str(Path(output_base) / "evidence_agent" / "ppi_api"),
                "dry_run": True}

    build_cmd = [
        sys.executable, str(ppi_scripts / "build_ppi_features.py"),
        "--output-dir", str(output_base),
    ]
    print(f"[1_Gene_PPI] {' '.join(build_cmd)}")
    subprocess.run(build_cmd, check=True, cwd=str(ROOT_DIR))
    return {
        "ppi_dir": str(Path(output_base) / "evidence_agent" / "ppi_api"),
        "ppi_features": str(Path(output_base) / "geneprioritizer_agent" / "ppi_gene_features.json"),
    }


# =========================================================
# Step 2: 2_Gene_evidence — deterministic two-factor scoring
# =========================================================
def _check_background(config: dict[str, Any]) -> Path | None:
    """Pre-check: whether the phenotype background file exists.

    Present → two-factor scoring (gene_relevance + theme_evidence);
    missing → --background is not passed, and the agent degrades to theme_evidence-only scoring."""
    background = config.get("background")
    if background and Path(background).is_file():
        return Path(background)
    print(f"[2_Gene_evidence] pre-check: background phenotype file does not exist ({background or 'not specified'})")
    print("                   → degraded mode: only theme scoring is generated (theme_evidence), "
          "gene_relevance is not included")
    return None


def step2_gene_evidence(config: dict[str, Any]) -> dict[str, Any]:
    """Reuse the agent's own argparse + run() (same as the original run_geneprioritizer.py).
    Defaults to --no_reason (purely deterministic ranking); --reason requires LLM credentials."""
    output_base = config["output_name"]
    ag = _load_step_module("2_Gene_evidence", "evidence_score.py", "evidence_score_impl")

    argv = [
        "--output_dir", str(output_base),
        "--medcpt", str(config.get("medcpt") or MAIN_DIR / "embedding_model" / "medcpt"),
        "--top_k", str(config.get("top_k", 50)),
    ]
    background = _check_background(config)
    if background is not None:
        argv += ["--background", str(background)]
    # gene annotation embedding cache: a hit skips MedCPT encoding (scoring unchanged)
    cache_dir = MAIN_DIR / "species" / "gene_rank_embedding_cache"
    gene_emb_cache = config.get("gene_emb_cache")
    if not gene_emb_cache:
        for token in (config.get("genome_token"), None):
            candidate = cache_dir / f"{config.get('species_id')}{f'_{token}' if token else ''}.npz"
            if candidate.is_file():
                gene_emb_cache = candidate
                break
    if gene_emb_cache:
        argv += ["--gene_emb_cache", str(gene_emb_cache)]

    # LLM recommendation rationale: skipped by default; when --reason is on, credentials go CLI > GLM_* in main/.env
    if config.get("reason"):
        api_url = config.get("api_url") or _env("GLM_BASE_URL") or _env("BASE_URL")
        api_key = config.get("api_key") or _env("GLM_API_KEY") or _env("API_KEY")
        reason_model = config.get("reason_model") or _env("GLM_MODEL_NAME") or _env("MODEL")
        if not (api_url and api_key and reason_model):
            raise RuntimeError("--reason requires LLM credentials; set the GLM_* variables in main/.env")
        argv += ["--api_url", api_url, "--api_key", api_key, "--reason_model", reason_model]
    else:
        argv.append("--no_reason")

    args = ag.parse_args(argv)
    result = ag.run(args) or {}
    result.setdefault("output_base", str(output_base))
    result.setdefault("gp_dir", str(Path(output_base) / "geneprioritizer_agent"))
    return result


# =========================================================
# Step 3: 3_Gene_Rank — RRA multi-signal ranking (scheme 3)
# =========================================================
def _manifest_signal_tables(output_base: Path) -> tuple[Path | None, Path | None]:
    """Read the BioTheme_Agent/1_Detect_extract manifest (with legacy InputParse_Agent fallback), returning (de_table, expression_table).

    run_BioTheme_Agent publishes a manifest copy to
    <output_name>/BioTheme_Agent/1_Detect_extract/input_profile.json; pre-migration
    runs wrote it to <output_name>/InputParse_Agent/input_profile.json.
    """
    candidates = [
        Path(output_base) / "BioTheme_Agent" / "1_Detect_extract" / "input_profile.json",
        Path(output_base) / "InputParse_Agent" / "input_profile.json",
    ]
    for genes_csv in (
        Path(output_base) / "BioTheme_Agent" / "1_Detect_extract" / "genes.csv",
        Path(output_base) / "InputParse_Agent" / "genes.csv",
    ):
        if genes_csv.is_file():
            candidates.append(genes_csv.parent / "input_profile.json")
    for manifest in candidates:
        if not manifest.is_file():
            continue
        try:
            obj = json.loads(manifest.read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError):
            continue
        out = obj.get("outputs", {})
        de = Path(out["de_table"]) if out.get("de_table") else None
        expr = Path(out["expression_table"]) if out.get("expression_table") else None
        return (de if de and de.is_file() else None,
                expr if expr and expr.is_file() else None)
    return None, None


def _resolve_de_table(config: dict[str, Any], output_base: Path) -> Path | None:
    """Pre-check: DE differential analysis results (with logFC) / BioTheme 1_Detect_extract expression table.

    Search order: explicit --de_table (missing treated as absent) > the manifest's
    de_table from BioTheme_Agent/1_Detect_extract > its expression_table (no logFC,
    ranked by the expression column) > project default input-clean-new/merged_DE_results_final_DEG.csv >
    legacy-layout candidates.
    Missing → the expression leg does not participate in RRA."""
    if config.get("de_table") is not None:
        # explicit: use the path when non-empty; an empty string "" means explicitly disabling the expression leg
        path = Path(config["de_table"])
        return path if path.is_file() else None
    de_from_manifest, expr_from_manifest = _manifest_signal_tables(output_base)
    if de_from_manifest is not None:
        return de_from_manifest
    if expr_from_manifest is not None:
        print("[3_Gene_Rank] BioTheme_Agent/1_Detect_extract provides an expression table (no logFC, "
              "ranked by the expression column) → the expression leg participates in RRA")
        return expr_from_manifest
    candidates = [ROOT_DIR / "input-clean-new" / "merged_DE_results_final_DEG.csv"]
    for rel in ("merged_DE_results_final_DEG.csv", "merged_M_N_vs_CK_final_DEG.csv"):
        candidates += [base / rel for base in (output_base, *output_base.parents[:3])]
    return next((c for c in candidates if c.is_file()), None)


def _resolve_network(config: dict[str, Any], output_base: Path) -> Path | None:
    """Pre-check: network edge table (source of the network leg; prefers step1's PPI edge table).

    Search order: explicit --network > step1 aggregated PPI edge table (all_themes) >
    legacy-layout directed_network*.tsv candidates. Missing → the network leg does not participate in RRA."""
    if config.get("network"):
        path = Path(config["network"])
        return path if path.is_file() else None
    ppi_candidates = [
        output_base / "evidence_agent" / "ppi_api" / "all_themes" / "all_themes_ppi_edges.tsv",
        output_base / "GenePrioritizer_Agent" / "1_Gene_PPI" / "all_themes" / "all_themes_ppi_edges.tsv",
    ]
    ppi_all = next((p for p in ppi_candidates if p.is_file()), None)
    if ppi_all is not None:
        return ppi_all
    for rel in ("old-plot/directed_network.tsv", "directed_network.tsv",
                "directed_network_all.tsv"):
        hit = next((base / rel for base in (output_base, *output_base.parents[:3])
                    if (base / rel).is_file()), None)
        if hit is not None:
            return hit
    return None


def step3_gene_rank(config: dict[str, Any]) -> dict[str, Any]:
    """Network-degree ranking + RRA aggregation of evidence/network/expression (legs combined dynamically).

    Pre-check: gene_rank.json (step2 output) is required; a missing DE table → only
    ppi(network)+evidence scores are used; a missing network edge table → evidence leg only."""
    output_base = Path(config["output_name"])
    rank_json = output_base / "geneprioritizer_agent" / "gene_rank.json"
    if not rank_json.is_file():
        # step3 called directly (bypassing main's _adopt_legacy_layout): fetch from the new layout
        new_json = output_base / "GenePrioritizer_Agent" / "2_Gene_evidence" / "gene_rank.json"
        if new_json.is_file():
            rank_json.parent.mkdir(parents=True, exist_ok=True)
            new_json.rename(rank_json)
        else:
            print(f"[3_Gene_Rank] skipped — missing {rank_json} (run step 2 first)")
            return {"skipped_reason": "no_gene_rank"}

    # --- pre-check: DE table and network edge table ---
    de_table = _resolve_de_table(config, output_base)
    network = _resolve_network(config, output_base)
    legs = ["evidence"] + (["ppi(network)"] if network else []) \
        + (["expression"] if de_table else [])
    print(f"[3_Gene_Rank] pre-check: scoring legs participating in aggregation -> {' + '.join(legs)}")
    if de_table is None:
        print("               DE table (with logFC) missing → only ppi + evidence scores, "
              "the expression leg does not participate (rank_expression column left empty)")
    if network is None:
        print("               network edge table missing (PPI not run and no directed_network*.tsv) → "
              "the network leg does not participate; run step1 first or specify with --network")

    # gene_rank.py still imports its sibling utility module under the old name v2f_io (renamed utils.py during
    # refactoring); load utils.py first and register it as v2f_io so the import hits the sys.modules cache.
    utils_mod = _load_step_module("3_Gene_Rank", "utils.py", "v2f_io")
    sys.modules["v2f_io"] = utils_mod
    ag = _load_step_module("3_Gene_Rank", "gene_rank.py", "gene_rank_impl")
    out_dir = output_base / "gene_rank_agent"
    argv = ["gene_rank.py", "--data-root", str(output_base), "--output-dir", str(out_dir)]
    if de_table is not None:
        argv += ["--de-table", str(de_table)]
    if network is not None:
        argv += ["--network", str(network)]
    if config.get("gene_rank_directed"):
        argv.append("--directed")
    if config.get("gene_rank_top_n") is not None:
        argv += ["--top-n", str(config["gene_rank_top_n"])]

    print(f"[3_Gene_Rank] calling gene_rank.main(): {' '.join(argv)}")
    old_argv = sys.argv
    sys.argv = argv
    try:
        ag.main()
    finally:
        sys.argv = old_argv
    return {
        "scheme3_dir": str(out_dir),
        "stage2_ranking": str(out_dir / "stage2_final_ranking.csv"),
        "legs": legs,
        "de_table": str(de_table) if de_table else None,
        "network": str(network) if network else None,
    }


# =========================================================
# Main flow
# =========================================================
def run_geneprioritizer_agent(config: dict[str, Any]) -> dict[str, Any]:
    """Run the 3 steps in subdirectory-number order, returning the merged results of each step.

    Each step prints a `[timing] <Agent>/<step> <seconds>` marker line for run_pipeline.py to aggregate."""
    results: dict[str, Any] = {"output_base": config["output_name"]}

    def _timed(step_dir: str, fn, key: str):
        print(f"\n===== [{step_dir}] =====")
        t0 = time.perf_counter()
        results[key] = fn(config)
        print(f"[timing] GenePrioritizer_Agent/{step_dir}\t{time.perf_counter() - t0:.1f}")

    if config.get("skip_ppi"):
        print("\n===== [1_Gene_PPI] skipped (--skip_ppi) =====")
        results["step1"] = {"skipped_reason": "skip_ppi"}
    else:
        _timed("1_Gene_PPI", step1_gene_ppi, "step1")

    _timed("2_Gene_evidence", step2_gene_evidence, "step2")
    _timed("3_Gene_Rank", step3_gene_rank, "step3")
    return results


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="run the GenePrioritizer Agent independently (1_PPI → 2_evidence → 3_rank)"
    )
    # --- basic arguments (defaults match the current task of this project) ---
    parser.add_argument("--background", default="input-clean-new/background.yaml",
                        help="background phenotype YAML/text (used by step2 scoring; degrades to theme_evidence-only when missing)")
    parser.add_argument("--output_name", default="out/new",
                        help="output root directory (must already contain BioTheme_Agent theme/annotation/mapping results)")
    parser.add_argument("--species", default="bnapus", help="species name (used by the PPI API)")
    parser.add_argument("--species_id", default="3708", help="species NCBI Taxonomy ID")
    parser.add_argument("--genome_token", default="ZS11.v0",
                        help="reference genome token, e.g. ZS11.v0 or NCBI")
    parser.add_argument("--medcpt", default=str(MAIN_DIR / "embedding_model" / "medcpt"))
    # --- step selection ---
    parser.add_argument("--skip_ppi", action="store_true",
                        help="skip step1 (external PPI API; takes hours with many themes)")
    # --- step1 PPI arguments ---
    parser.add_argument("--ppi_species", default=None, help="PPI API species (defaults to --species)")
    parser.add_argument("--ppi_version", default=None, help="PPI API reference genome version (defaults to --genome_token)")
    parser.add_argument("--ppi_large_request_mode", choices=["async", "batched"], default="async")
    parser.add_argument("--ppi_max_wait", type=float, default=7200,
                        help="step1 maximum wait in seconds per theme async task (default 7200)")
    parser.add_argument("--ppi_dry_run", action="store_true",
                        help="step1 only prints the request plan without calling the API (also skips writing feature files)")
    # --- step2 scoring arguments ---
    parser.add_argument("--top_k", type=int, default=50, help="step2 Top-N output")
    parser.add_argument("--reason", action="store_true",
                        help="step2 generates LLM Top-50 recommendation rationales (skipped by default, purely deterministic ranking)")
    parser.add_argument("--reason_model", default=None, help="override main/.env GLM_MODEL_NAME")
    parser.add_argument("--gene_emb_cache", default=None,
                        help="gene annotation embedding cache npz (defaults to auto-resolving main/species/gene_rank_embedding_cache/)")
    # --- step3 arguments ---
    parser.add_argument("--de_table", default=None,
                        help="DE differential gene results CSV (with logFC; by default prefers the "
                             "BioTheme_Agent/1_Detect_extract derived DE/expression tables, then looks for "
                             "input-clean-new/merged_DE_results_final_DEG.csv; if missing the "
                             "expression leg does not participate in RRA)")
    parser.add_argument("--network", default=None,
                        help="network edge table TSV (by default uses step1's aggregated PPI edge table, then legacy "
                             "directed_network*.tsv; if both missing the network leg does not participate)")
    parser.add_argument("--gene_rank_directed", action="store_true",
                        help="step3 network degree counts only outgoing edges (by default symmetrized total degree)")
    parser.add_argument("--gene_rank_top_n", type=int, default=None,
                        help="step3 truncates the candidate pool (default all genes)")
    # --- LLM credential overrides (step2 recommendation rationale) ---
    parser.add_argument("--api_url", default=None, help="override main/.env BASE_URL")
    parser.add_argument("--api_key", default=None, help="override main/.env API_KEY")
    parser.add_argument("--model", default=None, help="override main/.env MODEL")
    return parser


def main() -> None:
    args = build_parser().parse_args()
    config = vars(args)
    # PPI arguments inherit the basic arguments by default
    config["ppi_species"] = config.get("ppi_species") or config["species"]
    config["ppi_version"] = config.get("ppi_version") or config["genome_token"]

    output_base = Path(config["output_name"])

    # runtime compatibility: the agent internally only recognizes the old directory names; move
    # new-layout results back to the old names first
    _adopt_legacy_layout(output_base)

    # pre-check: theme and gene-theme mapping results must already exist (otherwise step1/step2 have no input).
    # term_table/Thememiner.json is produced by BioTheme 3_Themebuild,
    # theme_mappings_result.json by BioTheme 5_Evidence_map (the direct input of PPI).
    themes_candidates = (
        output_base / "thememiner_agent" / "Thememiner.json",
        output_base / "BioTheme_Agent" / "3_Themebuild" / "Thememiner.json",
        output_base / "BioTheme_Agent" / "2_Themebuild" / "Thememiner.json",
    )
    mapping_candidates = (
        output_base / "evidence_agent" / "theme_mappings_result.json",
        output_base / "BioTheme_Agent" / "5_Evidence_map" / "theme_mappings_result.json",
        output_base / "BioTheme_Agent" / "4_Evidence_map" / "theme_mappings_result.json",
    )
    for cands, hint in (
        (themes_candidates, "generate themes with run_BioTheme_Agent.py"),
        (mapping_candidates, "generate gene-theme mappings with run_BioTheme_Agent.py"),
    ):
        if not any(p.is_file() for p in cands):
            raise FileNotFoundError(
                f"none of {', '.join(str(p) for p in cands)} exists — {hint} first and retry"
            )

    result = run_geneprioritizer_agent(config)

    # publish uniformly to the new layout mirroring main/agents/ (BioTheme results read earlier are relocated too)
    _publish_agent_layout(output_base)

    print(f"\n[GenePrioritizer_Agent] done (output_base={result['output_base']})")
    agent_out = output_base / "GenePrioritizer_Agent"
    step1 = result["step1"]
    ppi_note = "  (skipped via --skip_ppi)" if step1.get("skipped_reason") else ""
    print(f"  1_Gene_PPI      : {agent_out / '1_Gene_PPI'}{ppi_note}")
    print(f"  2_Gene_evidence : {agent_out / '2_Gene_evidence'}")
    step3 = result["step3"]
    if step3.get("scheme3_dir"):
        print(f"  3_Gene_Rank     : {agent_out / '3_Gene_Rank'}  (aggregated legs: {' + '.join(step3['legs'])})")
    else:
        print(f"  3_Gene_Rank     : skipped ({step3.get('skipped_reason', '')})")


if __name__ == "__main__":
    main()
