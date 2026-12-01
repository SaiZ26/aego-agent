#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""2_Themebuild driver: build ThemeMiner themes from the merged GO/KEGG enrichment JSON.

Migrated from main/run_thememiner.py (the old driver was deleted); orchestration + caching
logic live in the same directory as the three step analysis modules
(step1_kappa_clustering / step2_core_terms / step3_llm_theme). By default reads the
go/kegg_sig_merged.json produced by enrich_driver under <output_name>/enrich_agent/
rescue_filter/; workspace and artifacts live in <output_name>/thememiner_agent/ (the old
layout directory name; run_BioTheme_Agent.py republishes everything into the new agent
layout after running).

Standalone usage:
    python main/agents/BioTheme_Agent/2_Themebuild/thememiner_driver.py ^
      --output_name out\M_vs_CK_analysis ^
      --input_genes input\bnapus\SSR\M_vs_CK_filtered_genes.csv

LLM config is read from main/.env (GLM_BASE_URL / GLM_API_KEY / GLM_MODEL_NAME, with the
legacy keys BASE_URL / API_KEY / MODEL as fallback) and can be overridden with
--api_url / --api_key / --model.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import importlib
import json
import os
import sys
from pathlib import Path
from typing import Any

from dotenv import load_dotenv

# This module lives under main/agents/BioTheme_Agent/2_Themebuild/, main/ is four levels up;
# the three step modules are imported via importlib with absolute dotted paths, which requires
# main/ on sys.path.
MAIN_DIR = Path(__file__).resolve().parents[3]
if str(MAIN_DIR) not in sys.path:
    sys.path.insert(0, str(MAIN_DIR))
load_dotenv(MAIN_DIR / ".env")

THEMEMINER_RUN_SCHEMA_VERSION = "thememiner-run-v3"
THEMEMINER_PROMPT_SCHEMA_VERSION = "thememiner-summary-v3"


def _env(key: str, default: str = "") -> str:
    """Read a main/.env config entry (tolerates quotes / surrounding whitespace)."""
    val = os.environ.get(key)
    return val.strip().strip('"').strip("'") if val else default

def _sha256_file(path: Path) -> str | None:
    if not path.is_file():
        return None
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _run_input_signature(
    config: dict[str, Any],
    go_terms: list[dict],
    kegg_terms: list[dict],
    go_path: Path,
    kegg_path: Path,
) -> tuple[str, dict[str, Any]]:
    input_genes = config.get("input_genes")
    effective_config = {
        "api_url": config.get("api_url") or "",
        "model": config.get("model") or "",
        "n_input_genes": config.get("n_input_genes"),
        "gpt_enabled": bool(config.get("api_key")),
        "prompt_schema_version": THEMEMINER_PROMPT_SCHEMA_VERSION,
        "category_taxonomy_version": "thememiner-category-v1",
        # step1 (kappa clustering) parameters — changing any of them invalidates the cache and recomputes
        "resolution": config.get("resolution"),
        "kappa_edge": config.get("kappa_edge"),
        "q_split_threshold": config.get("q_split_threshold"),
        "min_intersection": config.get("min_intersection"),
        "max_term_size": config.get("max_term_size"),
        # step2 (core-term redundancy removal) parameters
        "kappa_redundant": config.get("kappa_redundant"),
        "n_core_max": config.get("n_core_max"),
    }
    payload = {
        "schema_version": THEMEMINER_RUN_SCHEMA_VERSION,
        "go_terms": go_terms,
        "kegg_terms": kegg_terms,
        "input_files": {
            "go": {"path": str(go_path.resolve()), "sha256": _sha256_file(go_path)},
            "kegg": {"path": str(kegg_path.resolve()), "sha256": _sha256_file(kegg_path)},
            "genes": {
                "path": str(Path(input_genes).resolve()) if input_genes else None,
                "sha256": _sha256_file(Path(input_genes)) if input_genes else None,
            },
        },
        "effective_config": effective_config,
    }
    signature_basis = {
        "schema_version": payload["schema_version"],
        "go_terms": go_terms,
        "kegg_terms": kegg_terms,
        "input_genes_sha256": payload["input_files"]["genes"]["sha256"],
        "effective_config": effective_config,
    }
    canonical = json.dumps(signature_basis, ensure_ascii=False, sort_keys=True, separators=(",", ":"))
    return hashlib.sha256(canonical.encode("utf-8")).hexdigest(), payload


def _read_manifest(path: Path) -> dict[str, Any] | None:
    try:
        value = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
        return None
    return value if isinstance(value, dict) else None


def _atomic_write_json(path: Path, value: Any) -> None:
    temp_path = path.with_suffix(path.suffix + ".tmp")
    temp_path.write_text(json.dumps(value, ensure_ascii=False, indent=2, sort_keys=True), encoding="utf-8")
    os.replace(temp_path, path)

def load_json(path: Path, required: bool) -> list[dict]:
    if not path.exists():
        if required:
            raise FileNotFoundError(f"ThemeMiner input file does not exist: {path}")
        return []
    with path.open("r", encoding="utf-8") as handle:
        value = json.load(handle)
    if not isinstance(value, list) or not all(isinstance(item, dict) for item in value):
        raise TypeError(f"ThemeMiner input JSON must be a list of objects: {path}")
    return value


def count_input_genes(config: dict[str, Any]) -> int | None:
    explicit = config.get("n_input_genes")
    if explicit is not None:
        return int(explicit)
    input_path = config.get("input_genes")
    if not input_path:
        return None
    path = Path(input_path)
    if not path.exists():
        raise FileNotFoundError(f"gene file does not exist: {path}")
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        values = [row[0].strip() for row in csv.reader(handle) if row and row[0].strip()]
    if values and values[0].lower() in {"gene", "genes", "gene_id", "geneid", "id"}:
        values = values[1:]
    return len(set(values))


def run_thememiner(config: dict[str, Any]) -> dict[str, Any]:
    output_base = Path(config.get("output_name", "gene_analysis"))
    enrich_dir = output_base / "enrich_agent" / "rescue_filter"
    go_path = Path(config.get("go_terms") or enrich_dir / "go_sig_merged.json")
    kegg_path = Path(config.get("kegg_terms") or enrich_dir / "kegg_sig_merged.json")
    go_terms = load_json(go_path, required=False)
    kegg_terms = load_json(kegg_path, required=False)

    theme_dir = output_base / "thememiner_agent"
    theme_dir.mkdir(parents=True, exist_ok=True)
    # Final artifact of the new three-step flow: step3 writes the evidence-agent-compatible
    # Thememiner.json (theme list) directly, no longer going through the thememiner_v3.json
    # intermediate format.
    thememiner_path = theme_dir / "Thememiner.json"
    manifest_path = theme_dir / "thememiner_manifest.json"
    if not go_terms and not kegg_terms:
        return {
            "thememiner_path": None,
            "theme_dir": str(theme_dir),
            "output_base": str(output_base),
            "skipped_reason": "no_terms",
        }
    # LLM credentials/model: CLI args > GLM_* in main/.env (GLM_BASE_URL / GLM_API_KEY /
    # GLM_MODEL_NAME); legacy keys BASE_URL / API_KEY / MODEL are fallback only, no hardcoded
    # fallback. ThemeMiner's LLM theme naming is optional (without a key, step3 writes the
    # prompt and exits).
    api_key = config.get("api_key") or _env("GLM_API_KEY") or _env("API_KEY")
    api_url = config.get("api_url") or _env("GLM_BASE_URL") or _env("BASE_URL")
    model = config.get("model") or _env("GLM_MODEL_NAME") or _env("MODEL")
    sig_config = {**config, "api_key": api_key, "api_url": api_url, "model": model}
    input_signature, signature_payload = _run_input_signature(
        sig_config, go_terms, kegg_terms, go_path, kegg_path
    )
    manifest = _read_manifest(manifest_path)
    cached_output_valid = False
    if thememiner_path.is_file():
        try:
            cached_output_valid = isinstance(json.loads(thememiner_path.read_text(encoding="utf-8")), list)
        except (OSError, json.JSONDecodeError):
            cached_output_valid = False
    if cached_output_valid and manifest and manifest.get("run_input_signature") == input_signature:
        return {
            "thememiner_path": str(thememiner_path),
            "theme_dir": str(theme_dir),
            "output_base": str(output_base),
            "cache_hit": True,
        }

    # New flow = step1 (kappa clustering) -> step2 (core-term redundancy removal) -> step3
    # (LLM theme naming + writing Thememiner.json). All three steps use theme_dir as the
    # workspace, with input paths passed in by run_thememiner. Directories starting with a
    # digit cannot be written in import statements, so absolute dotted paths via importlib.
    step1 = importlib.import_module("agents.BioTheme_Agent.2_Themebuild.step1_kappa_clustering")
    step2 = importlib.import_module("agents.BioTheme_Agent.2_Themebuild.step2_core_terms")
    step3 = importlib.import_module("agents.BioTheme_Agent.2_Themebuild.step3_llm_theme")
    step1.run(
        outdir=str(theme_dir), go_path=str(go_path), kegg_path=str(kegg_path),
        resolution=config.get("resolution"), kappa_edge=config.get("kappa_edge"),
        q_split_threshold=config.get("q_split_threshold"),
        min_intersection=config.get("min_intersection"), max_term_size=config.get("max_term_size"),
    )
    # Guard: step1 kappa clustering produced nothing (too few genes/terms, _NO_THEMES written)
    # -> skip step2/3 and downstream stages (run_pipeline and rerun_stages detect _NO_THEMES
    # and skip evidence/geneprioritizer/mechanism)
    if (theme_dir / "_NO_THEMES").is_file():
        return {
            "thememiner_path": None,
            "theme_dir": str(theme_dir),
            "output_base": str(output_base),
            "skipped_reason": "no_themes",
        }
    step2.run(
        outdir=str(theme_dir),
        kappa_redundant=config.get("kappa_redundant"), n_core_max=config.get("n_core_max"),
    )
    step3.run(outdir=str(theme_dir), api_url=api_url, api_key=api_key, model=model,
              batch_min_modules=config.get("llm_batch_min_modules"),
              batch_size=config.get("llm_batch_size"),
              batch_workers=config.get("llm_batch_workers"),
              dedup_max_rounds=config.get("llm_dedup_max_rounds"),
              # Species context: for step3 to assemble the "Experimental context" (previously
              # hardcoded to oilseed rape, which misled theme naming for wheat/rice etc.)
              species=config.get("species"),
              species_id=config.get("species_id"),
              species_ref_csv=config.get("species_ref_csv"))
    if not thememiner_path.is_file():
        raise RuntimeError(f"ThemeMiner did not produce its final output: {thememiner_path}")
    agent_manifest = _read_manifest(manifest_path) or {}
    agent_manifest.update({
        "run_schema_version": THEMEMINER_RUN_SCHEMA_VERSION,
        "run_input_signature": input_signature,
        "run_input": signature_payload,
    })
    _atomic_write_json(manifest_path, agent_manifest)
    return {
        "thememiner_path": str(thememiner_path),
        "theme_dir": str(theme_dir),
        "output_base": str(output_base),
        "cache_hit": False,
    }

def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Run the ThemeMiner Agent standalone")
    parser.add_argument("--output_name", default="gene_analysis", help="output root directory")
    parser.add_argument("--go_terms", default=None, help="path to go_sig_merged.json")
    parser.add_argument("--kegg_terms", default=None, help="path to kegg_sig_merged.json")
    parser.add_argument("--input_genes", default=None, help="raw CSV used to count input genes")
    parser.add_argument("--n_input_genes", type=int, default=None, help="explicit input gene count")
    parser.add_argument("--api_url", default=None, help="override main/.env BASE_URL")
    parser.add_argument("--api_key", default=None, help="override main/.env API_KEY")
    parser.add_argument("--model", default=None, help="override main/.env MODEL")
    # --- step1 (kappa clustering) parameters ---
    parser.add_argument("--resolution", type=float, default=1.0,
                        help="step1 Louvain resolution; higher gives more modules (default 1.0)")
    parser.add_argument("--kappa_edge", type=float, default=0.30,
                        help="step1 kappa edge-building threshold (default 0.30)")
    parser.add_argument("--q_split_threshold", type=float, default=0.35,
                        help="step1 recursive-refinement subgraph modularity threshold; split only above it (default 0.35)")
    parser.add_argument("--min_intersection", type=int, default=3,
                        help="step1 minimum genes hit per term (default 3)")
    parser.add_argument("--max_term_size", type=int, default=2000,
                        help="step1 cap on term background size, excludes ultra-broad terms (default 2000)")
    # --- step2 (core-term redundancy removal) parameters ---
    parser.add_argument("--kappa_redundant", type=float, default=0.50,
                        help="step2 kappa threshold for redundancy within a module (default 0.50)")
    parser.add_argument("--n_core_max", type=int, default=5,
                        help="step2 cap on core terms kept per module (default 5)")
    # --- step3 LLM theme-naming batching/concurrency parameters (None = agent built-in defaults) ---
    parser.add_argument("--llm_batch_min_modules", type=int, default=None,
                        help="step3 batch only when modules sent to the LLM exceed this (default 20; set a huge value to force the single-call path)")
    parser.add_argument("--llm_batch_size", type=int, default=None,
                        help="step3 modules per batch (default 16)")
    parser.add_argument("--llm_batch_workers", type=int, default=None,
                        help="step3 batch concurrency, within the GLM 429 backoff safety margin (default 3)")
    parser.add_argument("--llm_dedup_max_rounds", type=int, default=None,
                        help="step3 max rounds of cross-batch rename-on-collision (default 3; beyond this, module-number suffix fallback)")
    return parser

def main() -> None:
    result = run_thememiner(vars(build_parser().parse_args()))
    print(f"ThemeMiner: {result['thememiner_path'] or 'skipped (no GO/KEGG terms)'}")

if __name__ == "__main__":
    main()
