#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""1_Enrich driver: orchestration and caching for primary enrichment +
quantitative GO/KEGG rescue.

Migrated from main/run_enrich.py (that old driver has been deleted); the
orchestration + caching logic lives alongside the analysis module in
agents/BioTheme_Agent/1_Enrich/enrich.py.
Functions and cache layout are unchanged: <output_name>/enrich_agent/{gokegg,rescue_filter}/.
Directory names keep the old layout (run_BioTheme_Agent.py republishes into the
new agent layout after the run).

Standalone usage:
    python main/agents/BioTheme_Agent/1_Enrich/enrich_driver.py \
        --input_genes input-clean-new/DEG__M_N_intersection_genes.csv \
        --output_name out/new --species_id 3708 --genome_token ZS11.v0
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

# numpy(MKL)+torch OpenMP conflict guard: must run before importing torch (enrich.py).
os.environ.setdefault("KMP_DUPLICATE_LIB_OK", "TRUE")

# This module lives under main/agents/BioTheme_Agent/1_Enrich/; main/ is four levels up.
# go_enrich / the agents namespace package / utils/genome_resolver all resolve from main/.
MAIN_DIR = Path(__file__).resolve().parents[3]
for _p in (str(MAIN_DIR), str(MAIN_DIR / "utils")):
    if _p not in sys.path:
        sys.path.insert(0, _p)

PRIMARY_CACHE_SCHEMA_VERSION = 2
RESCUE_CACHE_SCHEMA_VERSION = 4


def read_genes(path: str) -> list[str]:
    gene_path = Path(path)
    if not gene_path.exists():
        raise FileNotFoundError(f"Gene file does not exist: {gene_path}")
    with gene_path.open("r", encoding="utf-8-sig", newline="") as handle:
        return [row[0].strip() for row in csv.reader(handle) if row and row[0].strip()]


def _read_json(path: Path, default=None):
    if not path.exists():
        return default
    with path.open("r", encoding="utf-8") as handle:
        return json.load(handle)


def _write_json(path: Path, data: Any) -> None:
    with path.open("w", encoding="utf-8") as handle:
        json.dump(data, handle, indent=2, ensure_ascii=False)


def _as_bool(value: Any) -> bool:
    if isinstance(value, str):
        return value.strip().lower() == "true"
    return bool(value)


def _backend_flags(config: dict[str, Any]) -> tuple[bool, bool]:
    use_local_go = _as_bool(config.get("use_local_go_db", True))
    raw_kegg = config.get("use_local_kegg_db")
    use_local_kegg = use_local_go if raw_kegg is None else _as_bool(raw_kegg)
    return use_local_go, use_local_kegg


def _file_identity(path: str | Path | None) -> dict[str, Any] | None:
    if not path:
        return None
    resolved = Path(path).resolve()
    if not resolved.is_file():
        return None
    stat = resolved.stat()
    return {
        "path": str(resolved),
        "size": stat.st_size,
        "mtime_ns": stat.st_mtime_ns,
    }


def _primary_signature(
    converted_genes: list[str],
    *,
    species_id: str,
    genome_token: str,
    use_local_go_db: bool,
    use_local_kegg_db: bool,
    gene_go: dict[str, Any] | None,
    kegg: dict[str, Any] | None,
    method: str,
    pval: float,
    organism: str,
    fetch_kegg_names: bool,
) -> str:
    payload = {
        "genes": sorted(str(gene) for gene in converted_genes),
        "species_id": str(species_id),
        "genome_token": str(genome_token),
        "use_local_go_db": bool(use_local_go_db),
        "use_local_kegg_db": bool(use_local_kegg_db),
        "gene_go": gene_go,
        "kegg": kegg,
        "method": str(method),
        "pval": float(pval),
        "organism": str(organism) if not (use_local_go_db and use_local_kegg_db) else "",
        "fetch_kegg_names": bool(fetch_kegg_names),
        "schema_version": PRIMARY_CACHE_SCHEMA_VERSION,
    }
    blob = json.dumps(payload, sort_keys=True, ensure_ascii=False, separators=(",", ":"))
    return hashlib.sha256(blob.encode("utf-8")).hexdigest()


def _load_primary_cache(
    paths: dict[str, Path],
    rate_path: Path,
    manifest_path: Path,
    input_signature: str,
) -> dict[str, list] | None:
    if not rate_path.is_file() or not manifest_path.is_file():
        return None
    try:
        manifest = _read_json(manifest_path, {})
        if not isinstance(manifest, dict):
            return None
        if manifest.get("schema_version") != PRIMARY_CACHE_SCHEMA_VERSION:
            return None
        if manifest.get("input_signature") != input_signature:
            return None
        result = {key: _read_json(path) for key, path in paths.items()}
    except (OSError, UnicodeError, ValueError, TypeError):
        return None
    return result if all(isinstance(value, list) for value in result.values()) else None


def _resource_identity(path: str | Path | None) -> dict[str, Any] | None:
    if not path:
        return None
    resolved = Path(path).resolve()
    if not resolved.exists():
        return {"path": str(resolved), "exists": False}
    if resolved.is_dir():
        files = []
        for child in sorted(
            (candidate for candidate in resolved.rglob("*") if candidate.is_file()),
            key=lambda candidate: candidate.relative_to(resolved).as_posix(),
        ):
            child_stat = child.stat()
            files.append({
                "path": child.relative_to(resolved).as_posix(),
                "size": child_stat.st_size,
                "mtime_ns": child_stat.st_mtime_ns,
            })
        return {"path": str(resolved), "exists": True, "files": files}
    stat = resolved.stat()
    return {
        "path": str(resolved),
        "exists": True,
        "size": stat.st_size,
        "mtime_ns": stat.st_mtime_ns,
    }


def _rescue_settings(config: dict[str, Any]) -> dict[str, int | float]:
    settings: dict[str, int | float] = {
        "min_positive": int(config.get("rescue_min_positive", 8)),
        "min_negative": int(config.get("rescue_min_negative", 8)),
        "null_permutations": int(config.get("null_permutations", 200)),
        "random_seed": int(config.get("rescue_random_seed", 0)),
        "q_threshold": float(config.get("rescue_q_threshold", 0.05)),
        "go_p_adjusted_min": float(config.get("go_rescue_p_adjusted_min", 0.05)),
        "go_p_adjusted_max": float(config.get("go_rescue_p_adjusted_max", 0.25)),
        "go_mica_ic_percentile": float(config.get("go_rescue_mica_ic_percentile", 0.75)),
        "go_min_lin_similarity": float(config.get("go_rescue_min_lin_similarity", 0.70)),
        "go_min_shared_deg": int(config.get("go_rescue_min_shared_deg", 3)),
        "go_min_candidate_coverage": float(config.get("go_rescue_min_candidate_coverage", 0.50)),
        "go_overlap_q_threshold": float(config.get("go_rescue_overlap_q_threshold", 0.05)),
    }
    if settings["min_positive"] < 1 or settings["min_negative"] < 1:
        raise ValueError("rescue calibration sample minimums must be at least 1")
    if settings["null_permutations"] < 0:
        raise ValueError("null_permutations must be non-negative")
    if not 0 < settings["q_threshold"] <= 1:
        raise ValueError("rescue_q_threshold must be in (0, 1]")
    if not 0 <= settings["go_p_adjusted_min"] <= settings["go_p_adjusted_max"] <= 1:
        raise ValueError("GO rescue adjusted-p bounds must satisfy 0 <= min <= max <= 1")
    if not 0 <= settings["go_mica_ic_percentile"] <= 1:
        raise ValueError("go_rescue_mica_ic_percentile must be in [0, 1]")
    for key in ("go_min_lin_similarity", "go_min_candidate_coverage", "go_overlap_q_threshold"):
        if not 0 <= settings[key] <= 1:
            raise ValueError(f"{key} must be in [0, 1]")
    if settings["go_min_shared_deg"] < 1:
        raise ValueError("go_rescue_min_shared_deg must be at least 1")
    return settings


def _rescue_signature(config: dict[str, Any]) -> str:
    settings = _rescue_settings(config)
    payload = {
        "primary_signature": config.get("input_signature", ""),
        "go_obo": _resource_identity(
            config.get("go_obo_path", MAIN_DIR / "go_graph" / "go-basic.obo")
        ),
        "gene_go": _resource_identity(config.get("gene_go_csv")),
        "medcpt": _resource_identity(
            config.get("medcpt", MAIN_DIR / "embedding_model" / "medcpt")
        ),
        **settings,
        "schema_version": RESCUE_CACHE_SCHEMA_VERSION,
    }
    blob = json.dumps(payload, sort_keys=True, ensure_ascii=False, separators=(",", ":"))
    return hashlib.sha256(blob.encode("utf-8")).hexdigest()


def _load_rescue_cache(
    enrich_dir: Path, input_signature: str
) -> tuple[list[dict], list[dict]] | None:
    try:
        go_analysis = _read_json(enrich_dir / "go_rescue_analysis.json")
        kegg_analysis = _read_json(enrich_dir / "kegg_rescue_analysis.json")
        go_merged = _read_json(enrich_dir / "go_sig_merged.json")
        kegg_merged = _read_json(enrich_dir / "kegg_sig_merged.json")
    except (OSError, UnicodeError, ValueError, TypeError):
        return None
    analyses = (go_analysis, kegg_analysis)
    if not all(isinstance(analysis, dict) for analysis in analyses):
        return None
    if not all(
        analysis.get("pipeline_version") == RESCUE_CACHE_SCHEMA_VERSION
        and analysis.get("summary", {}).get("input_signature") == input_signature
        for analysis in analyses
    ):
        return None
    if not isinstance(go_merged, list) or not isinstance(kegg_merged, list):
        return None
    return go_merged, kegg_merged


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
        "species": resolved.get("species_name") or config.get("species", ""),
        "gokegg_csv": resolved["gokegg_path"],
    }


def _resolve_gprofiler_organism(species_id: str, fallback: str, table_path: str) -> str:
    table = _read_json(Path(table_path), {})
    return (table.get(str(species_id)) or {}).get("organism_code") or fallback


def _enrich_class():
    # Directories starting with a digit cannot be written as import statements;
    # use an importlib absolute dotted path (sys.modules caches automatically;
    # lazy import keeps torch load timing unchanged).
    module = importlib.import_module("agents.BioTheme_Agent.1_Enrich.enrich")
    return module.Enrich


def run_primary_enrichment(
    genes: list[str], resolved: dict[str, Any], config: dict[str, Any], enrich_dir: Path
) -> tuple[dict[str, list], Any, str]:
    paths = {
        "go_high": enrich_dir / "go_highlighted_terms.json",
        "go_sig": enrich_dir / "go_sig_terms.json",
        "go_nosig": enrich_dir / "go_nonsig_terms.json",
        "kegg_sig": enrich_dir / "kegg_sig_terms.json",
        "kegg_nosig": enrich_dir / "kegg_nonsig_terms.json",
    }
    rate_path = enrich_dir / "enrich_rate.csv"
    manifest_path = enrich_dir / "enrichment_cache_manifest.json"
    use_local_go, use_local_kegg = _backend_flags(config)
    gene_go_csv = config.get("gene_go_csv")
    kegg_pathway_csv = config.get("kegg_pathway_csv")
    gokegg_csv = Path(resolved["gokegg_csv"])
    if (use_local_go and not gene_go_csv) or (use_local_kegg and not kegg_pathway_csv):
        if not gokegg_csv.is_file():
            raise FileNotFoundError(
                f"Local enrichment annotation source does not exist: {gokegg_csv}"
            )
        from go_enrich.gokegg_adapter import to_gene_go_csv, to_kegg_pathway_csv
        cache_dir = Path(config.get("gokegg_dir", gokegg_csv.parent)) / "cache"
        # cache_key must contain both species_id and genome_token to uniquely identify
        # the cache:
        #  - genome_token only: ara(3702)/rice(39947) are both NCBI -> cross-species clash
        #  - species_id only:   maize v4 and NCBI (both 4577) -> same species, different
        #                       versions clash and caches overwrite each other
        token = f"{resolved['species_id']}_{resolved.get('genome_token') or 'NCBI'}"
        if use_local_go and not gene_go_csv:
            gene_go_csv = to_gene_go_csv(str(gokegg_csv), str(cache_dir), token)
        if use_local_kegg and not kegg_pathway_csv:
            kegg_pathway_csv = to_kegg_pathway_csv(
                str(gokegg_csv), str(cache_dir), token
            )

    if use_local_go and not _file_identity(gene_go_csv):
        raise FileNotFoundError(f"Local GO annotation file does not exist: {gene_go_csv}")
    if use_local_kegg and not _file_identity(kegg_pathway_csv):
        raise FileNotFoundError(
            f"Local KEGG annotation file does not exist: {kegg_pathway_csv}"
        )

    organism = resolved.get("species") or config.get("species", "athaliana")
    if not (use_local_go and use_local_kegg):
        organism = _resolve_gprofiler_organism(
            resolved["species_id"],
            organism,
            str(config.get("gprofiler_inputs_json", MAIN_DIR / "go_enrich" / "gprofiler_species_inputs.json")),
        )
    method = config.get("significance_threshold_method", "fdr")
    pval = float(config.get("pval_threshold", 0.05))
    fetch_kegg_names = _as_bool(config.get("fetch_kegg_names", True))
    input_signature = _primary_signature(
        resolved["converted_genes"],
        species_id=resolved["species_id"],
        genome_token=resolved.get("genome_token") or config.get("genome_token", ""),
        use_local_go_db=use_local_go,
        use_local_kegg_db=use_local_kegg,
        gene_go=_file_identity(gene_go_csv) if use_local_go else None,
        kegg=_file_identity(kegg_pathway_csv) if use_local_kegg else None,
        method=method,
        pval=pval,
        organism=organism,
        fetch_kegg_names=fetch_kegg_names,
    )
    enrich_class = _enrich_class()
    agent = enrich_class(
        genes=resolved["converted_genes"],
        species=organism,
        type="GO",
        medcpt_path=config.get("medcpt", str(MAIN_DIR / "embedding_model" / "medcpt")),
        species_id=resolved["species_id"],
        gene_go_csv=gene_go_csv,
        gene_id_csv=config.get("gene_id_csv"),
        use_local_go_db=use_local_go,
        use_local_kegg_db=use_local_kegg,
        kegg_pathway_csv=kegg_pathway_csv,
        significance_threshold_method=method,
        fetch_kegg_names=fetch_kegg_names,
        pval_threshold=pval,
    )
    cached = _load_primary_cache(paths, rate_path, manifest_path, input_signature)
    if cached is not None:
        return cached, agent, input_signature

    rate, go_high, go_sig, go_nosig, kegg_sig, kegg_nosig = agent.get_enrich_res()
    rate.to_csv(rate_path, index=False)
    result = {
        "go_high": go_high,
        "go_sig": go_sig,
        "go_nosig": go_nosig,
        "kegg_sig": kegg_sig,
        "kegg_nosig": kegg_nosig,
    }
    for key, path in paths.items():
        _write_json(path, result[key])
    _write_json(manifest_path, {
        "schema_version": PRIMARY_CACHE_SCHEMA_VERSION,
        "input_signature": input_signature,
    })
    return result, agent, input_signature


def _merge_unique(primary: list[dict], secondary: list[dict]) -> list[dict]:
    merged = []
    seen = set()
    for term in primary + secondary:
        term_id = term.get("native", "")
        if term_id not in seen:
            seen.add(term_id)
            merged.append(term)
    return merged


def filter_and_merge_terms(
    enrichment: dict[str, list], agent: Any, config: dict[str, Any], enrich_dir: Path
) -> tuple[list[dict], list[dict]]:
    go_merged_path = enrich_dir / "go_sig_merged.json"
    kegg_merged_path = enrich_dir / "kegg_sig_merged.json"
    go_analysis_path = enrich_dir / "go_rescue_analysis.json"
    kegg_analysis_path = enrich_dir / "kegg_rescue_analysis.json"
    rescue_signature = _rescue_signature(config)
    settings = _rescue_settings(config)
    cached = _load_rescue_cache(enrich_dir, rescue_signature)
    if cached is not None:
        return cached

    rescue = agent.rescue_nonsignificant_terms(
        enrichment["go_high"],
        enrichment["go_sig"],
        enrichment["go_nosig"],
        enrichment["kegg_sig"],
        enrichment["kegg_nosig"],
        go_obo_path=config.get("go_obo_path", MAIN_DIR / "go_graph" / "go-basic.obo"),
        go_sim_cut=settings["go_min_lin_similarity"],
        min_shared=settings["go_min_shared_deg"],
    )
    go_rescue = rescue["go"]
    kegg_rescue = rescue["kegg"]
    go_rescue.setdefault("summary", {})["input_signature"] = rescue_signature
    kegg_rescue.setdefault("summary", {})["input_signature"] = rescue_signature
    _write_json(go_analysis_path, go_rescue)
    _write_json(kegg_analysis_path, kegg_rescue)

    _write_json(enrich_dir / "go_sig_nonsig.json", {
        "description": "Quantitative GO rescue relationships using calibrated similarity and gene overlap.",
        "sig_terms": enrichment["go_high"],
        "highlighted_terms": enrichment["go_high"],
        "significant_terms": enrichment["go_sig"],
        "rescued_terms": go_rescue["rescued_terms"],
        "relationships": go_rescue.get("relationships", []),
        "exploratory_notice": go_rescue["exploratory_notice"],
    })
    _write_json(enrich_dir / "kegg_sig_nonsig.json", {
        "description": "Quantitative KEGG rescue relationships using calibrated similarity and gene overlap.",
        "sig_terms": enrichment["kegg_sig"],
        "significant_terms": enrichment["kegg_sig"],
        "rescued_terms": kegg_rescue["rescued_terms"],
        "relationships": kegg_rescue.get("relationships", []),
        "exploratory_notice": kegg_rescue["exploratory_notice"],
    })

    # go_sig_merged.json must be "all significant GO + rescued GO" for Thememiner/Evidence.
    # Previously go_high (the driver subset) was used by mistake -> many significant
    # terms and their genes were dropped before ever reaching Thememiner.
    go_merged = _merge_unique(enrichment["go_sig"], go_rescue["rescued_terms"])
    kegg_merged = _merge_unique(enrichment["kegg_sig"], kegg_rescue["rescued_terms"])
    _write_json(go_merged_path, go_merged)
    _write_json(kegg_merged_path, kegg_merged)
    return go_merged, kegg_merged


def run_enrich(config: dict[str, Any]) -> dict[str, Any]:
    genes = read_genes(config["input_genes"])
    resolved = resolve_genes(genes, config)
    output_base = Path(config.get("output_name", "gene_analysis"))
    enrich_dir = output_base / "enrich_agent"
    gokegg_dir = enrich_dir / "gokegg"
    rescue_filter_dir = enrich_dir / "rescue_filter"
    gokegg_dir.mkdir(parents=True, exist_ok=True)
    rescue_filter_dir.mkdir(parents=True, exist_ok=True)
    enrichment, agent, input_signature = run_primary_enrichment(
        genes, resolved, config, gokegg_dir
    )
    config = {**config, "input_signature": input_signature}
    go_merged, kegg_merged = filter_and_merge_terms(
        enrichment, agent, config, rescue_filter_dir
    )
    return {
        "genes": genes,
        "go_sig": enrichment["go_sig"],
        "kegg_sig": enrichment["kegg_sig"],
        "go_sig_merged": go_merged,
        "kegg_sig_merged": kegg_merged,
        "enrich_dir": str(enrich_dir),
        "gokegg_dir": str(gokegg_dir),
        "rescue_filter_dir": str(rescue_filter_dir),
        "output_base": str(output_base),
    }


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Run the Enrich Agent standalone")
    parser.add_argument("--input_genes", required=True, help="single-column, headerless gene CSV")
    parser.add_argument("--output_name", default="gene_analysis", help="output root directory")
    parser.add_argument("--species", default="athaliana")
    parser.add_argument("--species_id", default="3702")
    parser.add_argument("--genome_token", required=True, help="reference genome token, e.g. ZS11.v0 or NCBI")
    parser.add_argument("--medcpt", default=str(MAIN_DIR / "embedding_model" / "medcpt"))
    parser.add_argument("--gokegg_dir", default=str(MAIN_DIR / "species" / "gokegg"))
    parser.add_argument("--gene_info_dir", default=str(MAIN_DIR / "species" / "gene-info"))
    parser.add_argument("--id_xref_dir", default=str(MAIN_DIR / "species" / "id_xref"))
    parser.add_argument(
        "--species_ref_csv", default=str(MAIN_DIR / "species" / "species_reference_genomes.csv")
    )
    parser.add_argument(
        "--gprofiler_inputs_json",
        default=str(MAIN_DIR / "go_enrich" / "gprofiler_species_inputs.json"),
    )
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
    return parser


def main() -> None:
    config = vars(build_parser().parse_args())
    config["use_local_go_db"] = config["use_local_go_db"] == "true"
    if config["use_local_kegg_db"] is not None:
        config["use_local_kegg_db"] = config["use_local_kegg_db"] == "true"
    result = run_enrich(config)
    print(f"Enrich: {result['enrich_dir']}")


if __name__ == "__main__":
    main()
