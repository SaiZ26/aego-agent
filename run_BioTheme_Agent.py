#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""Run the BioTheme Agent (= 1_Detect_extract + 2_Enrich + 3_Themebuild
+ 4_Gene_annotate + 5_Evidence_map) independently.

The orchestration + cache drivers for the five stages live together with the
analysis functions under main/agents/BioTheme_Agent/:
    1_Detect_extract/input_profiler.py     input CSV type detection (gene_only/de/expression) + split/extract (cached in <stem>.parsed/)
    2_Enrich/enrich_driver.py              orchestration: main enrichment + quantitative rescue (with two-layer cache signatures)
    2_Enrich/enrich.py                     analysis: Enrich class
    3_Themebuild/thememiner_driver.py      orchestration: signature caching + step1→2→3 chaining
    3_Themebuild/step{1,2,3}_*.py          analysis: kappa clustering / core terms / LLM theme naming
    4_Gene_annotate/geneprofiler_driver.py orchestration: gene ID resolution + functional annotation
    4_Gene_annotate/gene_annotation.py     analysis: GeneProfiler class
    5_Evidence_map/evidence_map.py         analysis: three-stage gene-theme evidence mapping

Directory names starting with digits cannot be written in import statements; this
script loads the step modules uniformly via importlib with absolute dotted paths,
requiring no sys.modules aliases.

Usage (defaults match the current task of this project):
    python run_BioTheme_Agent.py
    # equivalent to
    python run_BioTheme_Agent.py \
      --input_genes input-clean-new/DEG__M_N_intersection_genes.csv \
      --output_name out/new \
      --species_id 3708 --genome_token ZS11.v0
    # run step 1 (input detection + splitting) only
    python run_BioTheme_Agent.py --input_genes a.csv --output_name out/a --parse_only

Output layout (mirrors the <step> directories of
main/agents/{BioTheme_Agent,GenePrioritizer_Agent}/):
    <output_name>/BioTheme_Agent/1_Detect_extract/ input_profile.json (manifest copy; split tables cached in <stem>.parsed/ next to the input file)
    <output_name>/BioTheme_Agent/2_Enrich/         gokegg/ main enrichment results + rescue_filter/
    <output_name>/BioTheme_Agent/3_Themebuild/     Thememiner.json (theme list, evidence-compatible)
                                                   + 01_term_table.csv / 02_core_terms.csv etc.
    <output_name>/BioTheme_Agent/4_Gene_annotate/  GeneProfiler.json + ID conversion tables
    <output_name>/BioTheme_Agent/5_Evidence_map/   three-stage gene-theme mapping results
Stages 2-5 internally still read/write the old directory names (enrich_agent/
etc.); at runtime _adopt_legacy_layout first moves results back to the old names,
and after finishing _publish_agent_layout publishes everything to the new layout.

LLM configuration is read from main/.env (GLM_* / BASE_URL / API_KEY / MODEL),
overridable via --api_url / --api_key / --model (--llm_model for 1_Detect_extract);
without a key, 1_Detect_extract falls back to code rules and 3_Themebuild step3
only writes the prompt and skips naming.
"""

from __future__ import annotations

import argparse
import importlib
import os
import shutil
import sys
import time
from pathlib import Path
from typing import Any

# Avoid the OpenMP duplicate-lib crash from numpy(MKL)+torch; must be set before importing torch.
os.environ.setdefault("KMP_DUPLICATE_LIB_OK", "TRUE")

ROOT_DIR = Path(__file__).resolve().parent
MAIN_DIR = ROOT_DIR / "main"
# enrich.py depends on the go_enrich / agents packages under main/;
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


# =========================================================
# Output directory layout: old names <-> new layout mirroring main/agents/
# =========================================================
# Each driver/analysis script hard-codes the old directory names (enrich_agent/
# etc.) internally and reads between steps by the old names; we do not modify
# them: results are written under the old names at runtime, then moved into the
# new layout after finishing, and moved back before the next run.
_STEP_DIR_MAP: list[tuple[str, str]] = [
    # (old relative path,          new relative path)
    ("enrich_agent", "BioTheme_Agent/2_Enrich"),
    ("thememiner_agent", "BioTheme_Agent/3_Themebuild"),
    ("geneprofiler_agent", "BioTheme_Agent/4_Gene_annotate"),
    ("evidence_agent", "BioTheme_Agent/5_Evidence_map"),
    # ppi_api belongs to the downstream GenePrioritizer stage's outputs; it is
    # listed here only so a standalone rerun can move crash leftovers back into
    # place (publish sorts by path depth descending, so ppi_api moves out first).
    ("evidence_agent/ppi_api", "GenePrioritizer_Agent/1_Gene_PPI"),
]

# Pre-migration BioTheme numbering (before 1_Detect_extract was merged in); adopted
# automatically on rerun so existing output caches remain reusable.
_PREV_STEP_ALIASES: dict[str, str] = {
    "enrich_agent": "BioTheme_Agent/1_Enrich",
    "thememiner_agent": "BioTheme_Agent/2_Themebuild",
    "geneprofiler_agent": "BioTheme_Agent/3_Gene_annotate",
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
    """Before running: when the new layout has results but the old names are missing, move them back (drivers only recognize old names, enabling cache-based resume).

    Outer directories are restored first (evidence_agent before its inner
    ppi_api), hence sorted by path depth ascending."""
    for legacy_rel, new_rel in sorted(_STEP_DIR_MAP, key=lambda p: p[0].count("/")):
        legacy = output_base / legacy_rel
        if legacy.exists():
            continue
        candidates = [new_rel]
        if legacy_rel in _PREV_STEP_ALIASES:
            candidates.append(_PREV_STEP_ALIASES[legacy_rel])
        for rel in candidates:
            src = output_base / rel
            if src.is_dir():
                _move_merge(src, legacy)
                print(f"[layout] adopted {rel} -> {legacy_rel} (old directory names during runtime)")
                break


def _publish_agent_layout(output_base: Path) -> None:
    """After running: publish old-name results to the new layout mirroring main/agents/.

    The nested ppi_api is moved out first, then the outer evidence_agent, hence
    sorted by path depth descending."""
    for legacy_rel, new_rel in sorted(_STEP_DIR_MAP, key=lambda p: -p[0].count("/")):
        legacy = output_base / legacy_rel
        if legacy.exists():
            _move_merge(legacy, output_base / new_rel)
            print(f"[layout] published {legacy_rel} -> {new_rel}")


def publish_manifest(manifest: dict, output_name: str | None) -> Path | None:
    """Publish a copy of the manifest to <output_name>/BioTheme_Agent/1_Detect_extract/
    so downstream runners (GenePrioritizer / Mechanism) can auto-discover derived tables."""
    if not output_name:
        return None
    dest = Path(output_name) / "BioTheme_Agent" / "1_Detect_extract"
    dest.mkdir(parents=True, exist_ok=True)
    dst_file = dest / "input_profile.json"
    shutil.copyfile(Path(manifest["outputs"]["genes_csv"]).parent / "input_profile.json", dst_file)
    print(f"[1_Detect_extract] manifest copy: {dst_file}")
    return dst_file


def step1_detect_extract(config: dict[str, Any]) -> dict[str, Any]:
    """1_Detect_extract (input_profiler.py): detect input gene table type
    (gene_only/de/expression), split out deduplicated genes.csv + derived
    DE/expression tables (cached in <stem>.parsed/ next to the input file), and
    publish input_profile.json under <output_name>/BioTheme_Agent/1_Detect_extract/."""
    profiler = importlib.import_module(
        "agents.BioTheme_Agent.1_Detect_extract.input_profiler")
    manifest = profiler.profile_input(
        config["input_genes"],
        config.get("parse_out_dir"),
        input_type=config.get("input_type"),
        gene_col=config.get("gene_col"),
        logfc_col=config.get("logfc_col"),
        padj_col=config.get("padj_col"),
        expr_cols=config.get("expr_cols"),
        use_llm=not config.get("no_input_llm", False),
        api_url=config.get("api_url"),
        api_key=config.get("api_key"),
        model=config.get("input_llm_model") or config.get("model"),
        force=bool(config.get("force_inputparse", False)),
    )
    manifest_copy = publish_manifest(manifest, config.get("output_name"))
    return {
        "input_profile": manifest,
        "input_profile_path": str(manifest_copy) if manifest_copy else None,
        "parsed_genes_csv": manifest["outputs"]["genes_csv"],
    }


def step4_gene_annotate(config: dict[str, Any]) -> dict[str, Any]:
    """4_Gene_annotate driver (geneprofiler_driver.py): gene ID resolution + functional annotation,
    producing GeneProfiler.json and gene_id_conversion_map.csv (old-layout directory
    name geneprofiler_agent/, published to the new layout after running)."""
    driver = importlib.import_module(
        "agents.BioTheme_Agent.4_Gene_annotate.geneprofiler_driver")
    return driver.run_geneprofiler(config)


def step5_evidence_map(config: dict[str, Any]) -> dict[str, Any]:
    """5_Evidence_map: three-stage gene-theme evidence mapping (evidence_map.py).

    Its main() parses arguments with argparse and rewrites module-level globals
    (SIM_THRESHOLD / THEME_TEXT_MODE / ...), so it is driven via sys.argv; results
    are written to the old-layout directory evidence_agent/, published to the new
    layout after running."""
    output_base = config["output_name"]
    ag = importlib.import_module("agents.BioTheme_Agent.5_Evidence_map.evidence_map")

    argv: list[str] = ["evidence_map.py", "--output_dir", str(output_base)]
    # term_table defaults to being under enrich_agent/, but the new pipeline writes it in
    # thememiner_agent/ — automatic fallback (including published new-layout paths,
    # compatible with direct calls that skip _adopt_legacy_layout)
    term_table = config.get("term_table")
    if not term_table:
        for sub in ("thememiner_agent", "BioTheme_Agent/3_Themebuild",
                    "BioTheme_Agent/2_Themebuild", "enrich_agent",
                    "BioTheme_Agent/2_Enrich", "BioTheme_Agent/1_Enrich"):
            candidate = Path(output_base) / sub / "01_term_table.csv"
            if candidate.is_file():
                term_table = str(candidate)
                break
    if term_table:
        argv += ["--term_table", term_table]
    if config.get("skip_planteome"):
        argv += ["--skip_planteome"]
    for opt, key in (
        ("--sim_threshold", "sim_threshold"),
        ("--theme_text_mode", "theme_text_mode"),
        ("--theme_conf_mode", "theme_conf_mode"),
        ("--experiment_context", "experiment_context"),
        ("--context_weight", "context_weight"),
        ("--encoder", "encoder"),
        ("--api_url", "api_url"),
        ("--api_key", "api_key"),
        ("--model", "model"),
    ):
        value = config.get(key)
        if value is not None:
            argv += [opt, str(value)]

    print(f"[5_Evidence_map] calling evidence_map.main(): {' '.join(argv)}")
    old_argv = sys.argv
    sys.argv = argv
    try:
        result = ag.main()
    finally:
        sys.argv = old_argv

    result = dict(result or {})
    result["output_base"] = str(output_base)
    result["evidence_dir"] = str(Path(output_base) / "evidence_agent")
    return result


def run_biotheme_agent(config: dict[str, Any]) -> dict[str, Any]:
    """Run 1_Detect_extract → 2_Enrich → 3_Themebuild → 4_Gene_annotate → 5_Evidence_map
    in order, returning the merged results of all stages."""
    # --- Stage 1: 1_Detect_extract (detect input table type + split genes.csv / DE / expression) ---
    t0 = time.perf_counter()
    parse_result = step1_detect_extract(config)
    print(f"[timing] BioTheme_Agent/1_Detect_extract\t{time.perf_counter() - t0:.1f}")

    if config.get("parse_only"):
        return {**parse_result, "output_base": str(config["output_name"])}

    # Downstream stages consume the deduplicated single-column genes.csv produced by Stage 1
    run_config = {**config, "input_genes": parse_result["parsed_genes_csv"]}

    # directories starting with digits cannot be written in import statements; load
    # uniformly via importlib absolute dotted paths (main/ is already in sys.path).
    # enrich_driver lazily imports Enrich (torch) internally.
    enrich_driver = importlib.import_module("agents.BioTheme_Agent.2_Enrich.enrich_driver")
    thememiner_driver = importlib.import_module("agents.BioTheme_Agent.3_Themebuild.thememiner_driver")

    # --- Stage 2: 2_Enrich (main enrichment + quantitative rescue, produces go/kegg_sig_merged.json) ---
    t0 = time.perf_counter()
    enrich_result = enrich_driver.run_enrich(run_config)
    print(f"[timing] BioTheme_Agent/2_Enrich\t{time.perf_counter() - t0:.1f}")

    # --- Stage 3: 3_Themebuild (by default reads <output_name>/enrich_agent/rescue_filter/ directly) ---
    t0 = time.perf_counter()
    theme_result = thememiner_driver.run_thememiner(run_config)
    print(f"[timing] BioTheme_Agent/3_Themebuild\t{time.perf_counter() - t0:.1f}")

    # --- Stage 4: 4_Gene_annotate (gene ID resolution + functional annotation, produces GeneProfiler.json) ---
    t0 = time.perf_counter()
    annotate_result = step4_gene_annotate(run_config)
    print(f"[timing] BioTheme_Agent/4_Gene_annotate\t{time.perf_counter() - t0:.1f}")

    # --- Stage 5: 5_Evidence_map (three-stage gene-theme evidence mapping, consumes theme + annotation results) ---
    t0 = time.perf_counter()
    evidence_result = step5_evidence_map(run_config)
    print(f"[timing] BioTheme_Agent/5_Evidence_map\t{time.perf_counter() - t0:.1f}")

    return {**parse_result, **enrich_result, **theme_result, **annotate_result, **evidence_result}


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="run the BioTheme Agent independently (1_Detect_extract + 2_Enrich + 3_Themebuild + 4_Gene_annotate + 5_Evidence_map)"
    )
    # --- basic arguments (defaults match the current task of this project) ---
    parser.add_argument(
        "--input_genes",
        default="input-clean-new/DEG__M_N_intersection_genes.csv",
        help="input gene CSV/TSV (single column, DE table, or expression table all accepted; auto-detected and split by 1_Detect_extract)",
    )
    parser.add_argument("--output_name", default="out/new", help="output root directory")
    parser.add_argument("--species", default="bnapus")
    parser.add_argument("--species_id", default="3708")
    parser.add_argument(
        "--genome_token", default="ZS11.v0", help="reference genome token, e.g. ZS11.v0 or NCBI"
    )
    parser.add_argument(
        "--medcpt", default=str(MAIN_DIR / "embedding_model" / "medcpt")
    )
    # --- 1_Detect_extract: input table type detection + split/extract ---
    parser.add_argument("--out_dir", dest="parse_out_dir", default=None,
                        help="1_Detect_extract parsed output directory (default <input dir>/<stem>.parsed/)")
    parser.add_argument("--input_type", choices=["gene_only", "de", "expression"],
                        default=None, help="manually specify input type (auto-detected by default)")
    parser.add_argument("--gene_col", default=None, help="manually specify gene column name")
    parser.add_argument("--logfc_col", default=None, help="manually specify logFC column name")
    parser.add_argument("--padj_col", default=None, help="manually specify padj/FDR column name")
    parser.add_argument("--expr_cols", default=None,
                        help="manually specify abundance column names (comma-separated)")
    parser.add_argument("--no_input_llm", "--no_llm", dest="no_input_llm", action="store_true",
                        help="disable LLM judgment in 1_Detect_extract (code rules only; does not affect 3_Themebuild naming)")
    parser.add_argument("--llm_model", dest="input_llm_model", default=None,
                        help="override GLM_MODEL_NAME for 1_Detect_extract (falls back to --model / main/.env)")
    parser.add_argument("--force_inputparse", "--force", dest="force_inputparse", action="store_true",
                        help="1_Detect_extract ignores cache and recomputes")
    parser.add_argument("--parse_only", action="store_true",
                        help="only run 1_Detect_extract and exit (skip 2_Enrich..5_Evidence_map)")
    # --- 2_Enrich: enrichment backend ---
    parser.add_argument("--gene_go_csv", default=None)
    parser.add_argument("--gene_id_csv", default=None)
    parser.add_argument("--kegg_pathway_csv", default=None)
    parser.add_argument("--use_local_go_db", choices=["true", "false"], default="true")
    parser.add_argument("--use_local_kegg_db", choices=["true", "false"], default=None)
    parser.add_argument(
        "--significance_threshold_method",
        choices=["fdr", "bonferroni", "g_SCS"],
        default="fdr",
    )
    parser.add_argument("--pval_threshold", type=float, default=0.05)
    # --- 2_Enrich: quantitative rescue calibration ---
    parser.add_argument("--rescue_min_positive", type=int, default=8)
    parser.add_argument("--rescue_min_negative", type=int, default=8)
    parser.add_argument("--null_permutations", type=int, default=200)
    parser.add_argument("--rescue_random_seed", type=int, default=0)
    parser.add_argument("--rescue_q_threshold", type=float, default=0.05)
    parser.add_argument("--go_rescue_p_adjusted_min", type=float, default=0.05)
    parser.add_argument("--go_rescue_p_adjusted_max", type=float, default=0.25)
    parser.add_argument("--go_rescue_mica_ic_percentile", type=float, default=0.75)
    parser.add_argument("--go_rescue_min_lin_similarity", type=float, default=0.70)
    parser.add_argument("--go_rescue_min_shared_deg", type=int, default=3)
    parser.add_argument("--go_rescue_min_candidate_coverage", type=float, default=0.50)
    parser.add_argument("--go_rescue_overlap_q_threshold", type=float, default=0.05)
    # --- 3_Themebuild: input overrides and LLM credentials ---
    parser.add_argument("--go_terms", default=None, help="path to go_sig_merged.json (defaults to auto-chaining from stage 2)")
    parser.add_argument("--kegg_terms", default=None, help="path to kegg_sig_merged.json")
    parser.add_argument("--n_input_genes", type=int, default=None, help="explicitly specify the number of input genes")
    parser.add_argument("--api_url", default=None, help="override main/.env BASE_URL")
    parser.add_argument("--api_key", default=None, help="override main/.env API_KEY")
    parser.add_argument("--model", default=None, help="override main/.env MODEL")
    # --- 3_Themebuild: step1 kappa clustering ---
    parser.add_argument("--resolution", type=float, default=1.0,
                        help="step1 Louvain resolution, higher means more modules (default 1.0)")
    parser.add_argument("--kappa_edge", type=float, default=0.30,
                        help="step1 kappa edge-building threshold (default 0.30)")
    parser.add_argument("--q_split_threshold", type=float, default=0.35,
                        help="step1 modularity threshold for recursively splitting subgraphs, split only above it (default 0.35)")
    parser.add_argument("--min_intersection", type=int, default=3,
                        help="step1 minimum number of genes hit by a term (default 3)")
    parser.add_argument("--max_term_size", type=int, default=2000,
                        help="step1 upper bound on term background size, drops overly broad terms (default 2000)")
    # --- 3_Themebuild: step2 core term redundancy removal ---
    parser.add_argument("--kappa_redundant", type=float, default=0.50,
                        help="step2 kappa threshold for redundancy within a module (default 0.50)")
    parser.add_argument("--n_core_max", type=int, default=5,
                        help="step2 maximum number of core terms kept per module (default 5)")
    # --- 3_Themebuild: step3 batched concurrent LLM theme naming (None = agent built-in defaults) ---
    parser.add_argument("--llm_batch_min_modules", type=int, default=None)
    parser.add_argument("--llm_batch_size", type=int, default=None)
    parser.add_argument("--llm_batch_workers", type=int, default=None)
    parser.add_argument("--llm_dedup_max_rounds", type=int, default=None)
    # --- 4_Gene_annotate: annotation data directories ---
    parser.add_argument("--gokegg_dir", default=str(MAIN_DIR / "species" / "gokegg"))
    parser.add_argument("--gene_info_dir", default=str(MAIN_DIR / "species" / "gene-info"))
    parser.add_argument("--id_xref_dir", default=str(MAIN_DIR / "species" / "id_xref"))
    parser.add_argument("--species_ref_csv",
                        default=str(MAIN_DIR / "species" / "species_reference_genomes.csv"))
    # --- 5_Evidence_map tunable parameters ---
    parser.add_argument("--skip_planteome", action="store_true",
                        help="skip Planteome API queries in 5_Evidence_map")
    parser.add_argument("--term_table", default=None,
                        help="path to 01_term_table.csv (defaults to auto-finding thememiner_agent/)")
    parser.add_argument("--sim_threshold", type=float, default=None, help="Stage2 semantic threshold")
    parser.add_argument("--theme_text_mode", choices=["name", "anchors", "both"], default=None,
                        help="source of theme anchor text (default anchors)")
    parser.add_argument("--theme_conf_mode", choices=["mean", "context"], default=None,
                        help="theme confidence algorithm (default mean; defaults to context when --experiment_context is given)")
    parser.add_argument("--experiment_context", default=None, help="experiment background description (enables context confidence)")
    parser.add_argument("--context_weight", type=float, default=None)
    parser.add_argument("--encoder", choices=["auto", "medcpt", "lexical"], default=None)
    return parser


def main() -> None:
    config = vars(build_parser().parse_args())
    # same boolean normalization as enrich_driver.main
    config["use_local_go_db"] = config["use_local_go_db"] == "true"
    if config["use_local_kegg_db"] is not None:
        config["use_local_kegg_db"] = config["use_local_kegg_db"] == "true"

    output_base = Path(config["output_name"])

    if not config.get("parse_only"):
        # runtime compatibility: drivers only recognize the old directory names; move
        # new-layout results back to the old names first
        _adopt_legacy_layout(output_base)

    result = run_biotheme_agent(config)

    if not config.get("parse_only"):
        # publish uniformly to the new layout mirroring main/agents/BioTheme_Agent/
        _publish_agent_layout(output_base)

    print(f"[BioTheme_Agent] done (output_base={result.get('output_base', output_base)})")
    bt_out = output_base / "BioTheme_Agent"
    print(f"  1_Detect_extract: {bt_out / '1_Detect_extract'}")
    if not config.get("parse_only"):
        print(f"  2_Enrich        : {bt_out / '2_Enrich'}")
        theme_note = "" if result.get("thememiner_path") else "  (skipped: no GO/KEGG terms)"
        print(f"  3_Themebuild    : {bt_out / '3_Themebuild'}{theme_note}")
        print(f"  4_Gene_annotate : {bt_out / '4_Gene_annotate'}")
        print(f"  5_Evidence_map  : {bt_out / '5_Evidence_map'}")


if __name__ == "__main__":
    main()
