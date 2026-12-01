#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""run_pipeline.py — full pipeline (InputParse → BioTheme → GenePrioritizer → Mechanism → Traceviz)

The preliminary InputParse_Agent stage always runs first: it detects the input CSV
type (gene_only/de/expression), splits out a single-column genes.csv (deduplicated,
order-preserving) and derived DE / expression tables (cached in <stem>.parsed/
next to the input file). BioTheme then consumes genes.csv, GenePrioritizer
consumes the DE/expression tables (expression leg), and Mechanism consumes only
the DE table (direction judgment).

Chains the 5 runners in the project root in order (inputparse is preliminary, the
last 4 are analysis stages); any failed analysis stage aborts immediately:

    0. run_InputParse_Agent.py        preliminary: detect input CSV type + split gene/DE/expression tables (cached)
    1. run_BioTheme_Agent.py        1_Enrich → 2_Themebuild → 3_Gene_annotate
                                    → 4_Evidence_map (enrichment + theme building + gene annotation
                                    + gene-theme evidence mapping, LLM naming)
    2. run_GenePrioritizer_Agent.py  1_PPI → 2_evidence → 3_rank
    3. run_Mechanism_Agent.py        mechanism regulatory network + mechanism explanation text (LLM Generator/Reviewer;
                                    literature extension enabled by default: four-source search + LLM screening/summary -> EV-LIT evidence;
                                    gene phenotype direction prediction runs after network generation -> 04_global/)
    4. run_Traceviz_Agent.py         gene provenance explainable network HTML (ECharts + LLM explanations)

Each runner is a thin CLI entry point; the orchestration drivers and analysis
functions live together under main/agents/<Agent>/<step>/ directories (e.g.
BioTheme_Agent/1_Enrich/enrich_driver.py + enrich.py,
BioTheme_Agent/3_Gene_annotate/geneprofiler_driver.py + gene_annotation.py,
GenePrioritizer_Agent/3_Gene_Rank/gene_rank.py); no legacy driver scripts remain under main/.

Each stage runs as an independent subprocess (sys.executable, cwd=repo root) with
stdout/stderr teed in real time to <output_name>/pipeline.log and also printed to
the terminal. Artifacts between stages are unified into the new layout via each
runner's adopt/publish mechanism (BioTheme_Agent/1_Enrich etc., mirroring main/agents/).

Usage example (Arabidopsis CB-ER stress dataset):
    python run_pipeline.py \
        --input_genes "input/DEG__cb-12-28-60.csv" \
        --background  "input/background.yaml" \
        --species athaliana --species_id 3702 --genome_token NCBI \
        --ppi_species athaliana --ppi_version TAIR10.1.NCBI \
        --deg_table "" \
        --output_name out/DEG__cb-12-28-60

Resume / single-stage debugging (each agent has internal cache signatures; completed computations are hit and skipped):
    python run_pipeline.py ... --from_stage mechanism     # jump to the Mechanism stage
    python run_pipeline.py ... --only traceviz            # run Traceviz only (the inputparse preliminary stage still runs)

    Note: --from_stage/--only/--to_stage apply only to the 4 analysis stages; the inputparse preliminary stage always runs

Notes:
  * --species/--species_id/--genome_token must match the input genes (used for
    species reference genome resolution, see main/species/species_reference_genomes.csv; NCBI aggregate records use token="NCBI").
  * --ppi_species/--ppi_version are the species name/version for the external PPI
    API. Endpoints and keys are paired line by line in
    main/agents/GenePrioritizer_Agent/1_Gene_PPI/.api_keys
    ("<base_url> <key>"), overridable via $PPI_API_URL; the supported list can be
    queried via GET <endpoint>/species. Before requesting, run_theme_ppi pre-checks
    whether the species/version is supported, and on failure reports available
    versions and other deployment hints.
  * --de_table: unspecified → automatically uses the InputParse_Agent-derived DE
    table / expression table; explicitly given and non-empty → forwarded to
    GenePrioritizer (--de_table) and Mechanism (--deg_table), enabling the
    expression RRA leg / expression direction extension;
    an empty string "" → Mechanism explicitly disables the DEG, GenePrioritizer does
    not forward it and its expression leg relies on gene matching (auto-degrades if
    no matching records).
  * --skip_ppi skips the external PPI API stage (takes hours with many themes); in
    that case GenePrioritizer's network leg and Mechanism's PPI edge building degrade automatically.
  * --no_literature disables Mechanism's literature extension (enabled by default:
    union search of the gene id ladder pool + bare symbol pool over Europe PMC /
    PubMed / OpenAlex / Crossref, LLM seven-boolean screening
    (reviews/irrelevant traits/different phenotype categories are vetoed outright;
    phenotype evidence classified direct/indirect, none never selected)/summary ->
    EV-LIT-<gene> evidence, requires internet; the literature cache <output>/Mechanism_Agent/
    00_literature/ is reused across runs; --no_symbol_online separately disables symbol online resolution).
  * --no_direction_predict disables the gene phenotype direction prediction in
    Mechanism's second step (enabled by default: gene_direction_predict.py runs
    after mechanism network generation, outputting positive/negative/unknown to
    <output>/Mechanism_Agent/04_global/; --direction_llm_workers/
    --direction_consistency_check/--direction_model control its behavior).
"""

from __future__ import annotations

import argparse
import json
import os
import re
import subprocess
import sys
import time
from pathlib import Path

ROOT_DIR = Path(__file__).resolve().parent

# Windows consoles default to GBK; force UTF-8 to avoid errors printing Chinese
for _stream in (sys.stdout, sys.stderr):
    try:
        _stream.reconfigure(encoding="utf-8")
    except (AttributeError, ValueError):
        pass

STAGES = ["biotheme", "geneprioritizer", "mechanism", "traceviz"]
INPUT_STAGE = "inputparse"

# root runner corresponding to each stage (same directory as this file)
RUNNERS = {
    INPUT_STAGE: "run_InputParse_Agent.py",
    "biotheme": "run_BioTheme_Agent.py",
    "geneprioritizer": "run_GenePrioritizer_Agent.py",
    "mechanism": "run_Mechanism_Agent.py",
    "traceviz": "run_Traceviz_Agent.py",
}


# =========================================================
# Stage argv assembly
# =========================================================
def _argv_inputparse(p: dict) -> list[str]:
    """Preliminary input parsing: always runs (skips in seconds on cache hits), manifest published by the runner."""
    argv = [
        "--input_genes", p["input_genes"],
        "--output_name", p["output_name"],
    ]
    for key, flag in (("input_type", "--input_type"), ("gene_col", "--gene_col"),
                      ("logfc_col", "--logfc_col"), ("padj_col", "--padj_col"),
                      ("expr_cols", "--expr_cols")):
        if p.get(key):
            argv += [flag, p[key]]
    if p.get("no_input_llm"):
        argv.append("--no_llm")
    if p.get("force_inputparse"):
        argv.append("--force")
    return argv


def _argv_biotheme(p: dict) -> list[str]:
    return [
        "--input_genes", p["input_genes"],
        "--output_name", p["output_name"],
        "--species", p["species"],
        "--species_id", p["species_id"],
        "--genome_token", p["genome_token"],
    ]


def _argv_geneprioritizer(p: dict) -> list[str]:
    # gene annotation/evidence mapping were merged into the biotheme stage; this stage only consumes
    # their artifacts and no longer needs the input gene table
    argv = [
        "--background", p["background"],
        "--output_name", p["output_name"],
        "--species", p["ppi_species"],
        "--species_id", p["species_id"],
        "--genome_token", p["genome_token"],
        "--ppi_species", p["ppi_species"],
        "--ppi_version", p["ppi_version"],
    ]
    if p.get("skip_ppi"):
        argv.append("--skip_ppi")
    # DE table: non-empty → forward; empty string "" → explicitly disable (pass --de_table '' to block manifest auto-discovery)
    if p.get("de_table"):
        argv += ["--de_table", p["de_table"]]
    elif p.get("de_table") is not None:
        argv += ["--de_table", ""]
    return argv


def _argv_mechanism(p: dict) -> list[str]:
    argv = [
        "--output_name", p["output_name"],
        "--background", p["background"],
    ]
    # forward only when --de_table is explicitly specified: an empty string disables the
    # expression direction extension, a non-empty string uses that table; unspecified → Mechanism
    # discovers the InputParse-derived DE table on its own (disabled if absent)
    if p.get("de_table") is not None:
        argv += ["--deg_table", p["de_table"]]
        # only InputParse_Agent-derived tables use canonical column names; a user-supplied --de_table keeps its own
        if p.get("de_table") == p.get("_derived_de_table"):
            argv += ["--gene_id_col", "gene", "--logfc_col", "logFC",
                     "--padj_col", "padj", "--basemean_col", "baseMean"]
    if p.get("top_n") is not None:
        argv += ["--top_n", str(p["top_n"])]
    # literature extension enabled by default (built into Mechanism); forwarded when explicitly disabled via --no_literature
    if p.get("no_literature"):
        argv.append("--no_literature")
    # symbol online resolution enabled by default (mygene/UniProt/KEGG GET chain); forwarded when explicitly disabled
    if p.get("no_symbol_online"):
        argv.append("--no_symbol_online")
    # gene phenotype direction prediction enabled by default (gene_direction_predict.py runs
    # after mechanism network generation, outputting 04_global/); forwarded when explicitly
    # disabled, and also forwarded when behavior arguments have values
    if p.get("no_direction_predict"):
        argv.append("--no_direction_predict")
    if p.get("direction_llm_workers") is not None:
        argv += ["--direction_llm_workers", str(p["direction_llm_workers"])]
    if p.get("direction_consistency_check"):
        argv.append("--direction_consistency_check")
    if p.get("direction_model"):
        argv += ["--direction_model", p["direction_model"]]
    return argv


def _argv_traceviz(p: dict) -> list[str]:
    argv = [
        "--output_name", p["output_name"],
        "--top", str(p.get("top_n") or 20),
    ]
    if p.get("no_llm"):
        argv.append("--no_llm")
    return argv


ARGV_FNS = {
    INPUT_STAGE: _argv_inputparse,
    "biotheme": _argv_biotheme,
    "geneprioritizer": _argv_geneprioritizer,
    "mechanism": _argv_mechanism,
    "traceviz": _argv_traceviz,
}


# =========================================================
# Subprocess execution (stdout/stderr teed in real time to pipeline.log + terminal)
# =========================================================
# each runner prints a `[timing] <Agent>/<step> <seconds>` marker line, captured line by line
_TIMING_RE = re.compile(r"^\[timing\] (\S+)\s+([0-9.]+)\s*$")


def run_stage(stage: str, argv: list[str], log_path: Path,
              step_timings: list[tuple[str, str, float]]) -> float:
    """Run one runner subprocess.

    Returns the stage's (runner process) total elapsed time; `[timing]` step
    durations captured along the way are appended to step_timings as
    (stage, step name, seconds)."""
    cmd = [sys.executable, str(ROOT_DIR / RUNNERS[stage]), *argv]
    t0 = time.time()
    print(f"\n{'=' * 64}\n[{stage}] start: {' '.join(cmd)}\n{'=' * 64}", flush=True)
    with open(log_path, "a", encoding="utf-8", buffering=1) as log:
        log.write(f"\n===== [{stage}] {time.strftime('%F %T')} {' '.join(cmd)}\n")
        proc = subprocess.Popen(
            cmd, cwd=str(ROOT_DIR),
            stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
            text=True, bufsize=1,
            env={**os.environ, "PYTHONUTF8": "1", "PYTHONUNBUFFERED": "1"},
        )
        assert proc.stdout is not None
        for line in proc.stdout:
            log.write(line)
            m = _TIMING_RE.match(line.strip())
            if m:
                step_timings.append((stage, m.group(1), float(m.group(2))))
            print(line, end="", flush=True)
        rc = proc.wait()
        elapsed = time.time() - t0
        log.write(f"===== [{stage}] rc={rc} elapsed {elapsed:.0f}s\n")
    if rc != 0:
        print(f"\n[pipeline] stage {stage} failed (rc={rc}), aborted. Log: {log_path}", flush=True)
        sys.exit(rc)
    print(f"\n[{stage}] done, took {elapsed:.0f}s", flush=True)
    return elapsed


# =========================================================
# Runtime summary -> <output_name>/timing_summary.{json,md}
# =========================================================
def write_timing_summary(
    output_base: Path, dataset: str, stages: list[str],
    stage_secs: dict[str, float], step_timings: list[tuple[str, str, float]],
    total_sec: float,
) -> Path:
    """Write stage (runner process) and step (agent analysis step) two-level timings as JSON + Markdown."""
    by_stage: dict[str, list[dict]] = {s: [] for s in stages}
    for stage, name, sec in step_timings:
        by_stage.setdefault(stage, []).append({"name": name, "seconds": round(sec, 1)})

    payload = {
        "generated_at": time.strftime("%Y-%m-%dT%H:%M:%S"),
        "dataset": dataset,
        "output_name": str(output_base),
        "total_seconds": round(total_sec, 1),
        "stages": [
            {"stage": s, "runner_seconds": round(stage_secs[s], 1), "steps": by_stage.get(s, [])}
            for s in stages
        ],
    }
    json_path = output_base / "timing_summary.json"
    json_path.write_text(json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8")

    def _pct(sec: float) -> str:
        return f"{sec / total_sec * 100:.1f}%" if total_sec > 0 else "-"

    lines = [
        "# Runtime statistics — analysis steps per Agent",
        "",
        f"- Dataset: `{dataset}`",
        f"- Output dir: `{output_base}`",
        f"- Total time: **{total_sec / 60:.1f} min** ({total_sec:.0f} s, incl. Python startup overhead between stages)",
        f"- Generated at: {time.strftime('%Y-%m-%d %H:%M:%S')}",
        "",
        "| Agent / analysis step | Time (s) | Time (min) | Share |",
        "|---|---:|---:|---:|",
        f"| **All (pipeline total)** | {total_sec:.0f} | {total_sec / 60:.1f} | 100.0% |",
    ]
    for s in stages:
        sec = stage_secs[s]
        lines.append(f"| **{s}** (runner process) | {sec:.0f} | {sec / 60:.1f} | {_pct(sec)} |")
        for step in by_stage.get(s, []):
            sc = step["seconds"]
            lines.append(f"| &nbsp;&nbsp;{step['name']} | {sc:.0f} | {sc / 60:.1f} | {_pct(sc)} |")
    lines += ["", "> Step durations come from the `[timing]` marker lines printed by each runner;",
              "> a stage row is the runner subprocess total (including imports/startup), slightly larger than the sum of its steps.", ""]
    md_path = output_base / "timing_summary.md"
    md_path.write_text("\n".join(lines), encoding="utf-8")
    return md_path


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="full pipeline: BioTheme → GenePrioritizer → Mechanism → Traceviz"
    )
    # --- input / output ---
    parser.add_argument("--input_genes", required=True,
                        help="input gene CSV/TSV (single column, DE table, or expression table all accepted; "
                             "auto-detected and split by InputParse_Agent)")
    # --- input parsing (InputParse_Agent) ---
    parser.add_argument("--no_input_llm", action="store_true",
                        help="disable LLM judgment in InputParse (code rules only; the fast path never calls the LLM anyway)")
    parser.add_argument("--force_inputparse", action="store_true",
                        help="InputParse ignores the cache and recomputes")
    parser.add_argument("--input_type", choices=["gene_only", "de", "expression"],
                        default=None, help="manually specify the input type (auto-detected by default)")
    parser.add_argument("--gene_col", default=None, help="manually specify the gene column name")
    parser.add_argument("--logfc_col", default=None, help="manually specify the logFC column name")
    parser.add_argument("--padj_col", default=None, help="manually specify the padj/FDR column name")
    parser.add_argument("--expr_cols", default=None,
                        help="manually specify expression column names (comma-separated, forces the full channel)")
    parser.add_argument("--background", default="input/background.yaml",
                        help="background phenotype YAML (used by GenePrioritizer scoring / Mechanism); "
                             "pass an empty string \"\" to skip the background → GenePrioritizer degrades to theme_evidence-only scoring")
    parser.add_argument("--output_name", default=None,
                        help="output root directory (defaults to out/<input filename without extension>)")
    # --- species (reference genome resolution + PPI API) ---
    parser.add_argument("--species", default="athaliana", help="species name")
    parser.add_argument("--species_id", default="3702", help="NCBI Taxonomy ID")
    parser.add_argument("--genome_token", default="NCBI",
                        help="reference genome token (e.g. ZS11.v0 / NCBI)")
    parser.add_argument("--ppi_species", default=None,
                        help="PPI API species (defaults to --species)")
    parser.add_argument("--ppi_version", default=None,
                        help="PPI API genome version (defaults to --genome_token)")
    # --- stage control ---
    parser.add_argument("--from_stage", dest="from_stage",
                        choices=STAGES, default=STAGES[0],
                        help="start from this stage (default biotheme)")
    parser.add_argument("--only", choices=STAGES, default=None,
                        help="run only this stage")
    parser.add_argument("--to_stage", choices=STAGES, default=None,
                        help="run up to and including this stage; combined with --from_stage to slice an interval, "
                             "e.g. --from_stage biotheme --to_stage geneprioritizer")
    parser.add_argument("--skip_ppi", action="store_true",
                        help="GenePrioritizer skips the external PPI API stage")
    # --- data options ---
    parser.add_argument("--de_table", default=None,
                        help='DE results CSV (with logFC); pass an empty string "" to disable expression direction')
    parser.add_argument("--top_n", type=int, default=None,
                        help="Mechanism takes the top-N ranked genes (agent built-in default 20); also used as Traceviz --top")
    parser.add_argument("--no_llm", action="store_true",
                        help="Traceviz skips the LLM explanation stage (other stages' LLM usage keeps their own defaults)")
    parser.add_argument("--no_literature", action="store_true",
                        help="Mechanism disables the literature search/summary extension (enabled by default: four-source search + "
                             "LLM screening/summary -> EV-LIT evidence; requires internet access to the literature APIs)")
    parser.add_argument("--no_symbol_online", action="store_true",
                        help="Mechanism disables online gene symbol resolution (enabled by default: the mygene/UniProt/KEGG GET "
                             "chain is used only when the local gene-info tables miss)")
    parser.add_argument("--no_direction_predict", action="store_true",
                        help="Mechanism disables gene phenotype direction prediction (enabled by default: gene_direction_predict.py "
                             "runs after the mechanism network is generated, results written to "
                             "Mechanism_Agent/04_global/)")
    parser.add_argument("--direction_llm_workers", type=int, default=None,
                        help="number of concurrent LLM threads for direction prediction (default 6, built into the Mechanism runner)")
    parser.add_argument("--direction_consistency_check", action="store_true",
                        help="direction prediction: shuffle the literature order and re-judge once; inconsistent directions -> unknown")
    parser.add_argument("--direction_model", default=None,
                        help="model used for direction prediction (defaults to GLM_MODEL_NAME in main/.env)")
    return parser


def main() -> None:
    args = build_parser().parse_args()
    p = vars(args)
    p["ppi_species"] = p["ppi_species"] or p["species"]
    p["ppi_version"] = p["ppi_version"] or p["genome_token"]
    if not p["output_name"]:
        p["output_name"] = str(Path("out") / Path(p["input_genes"]).stem)

    in_genes = Path(p["input_genes"])
    if not in_genes.is_file():
        sys.exit(f"[pipeline] input gene file does not exist: {in_genes}")
    background = Path(p["background"]) if p["background"] else None
    if background is not None and not background.is_file():
        sys.exit(f"[pipeline] background phenotype file does not exist: {background}")

    output_base = Path(p["output_name"])
    output_base.mkdir(parents=True, exist_ok=True)
    log_path = output_base / "pipeline.log"

    # stage selection: --only takes priority, otherwise run from --from_stage up to --to_stage (default to the last)
    if args.only:
        stages = [args.only]
    else:
        lo = STAGES.index(args.from_stage)
        hi = STAGES.index(args.to_stage) if args.to_stage else len(STAGES) - 1
        if lo > hi:
            sys.exit(f"[pipeline] --from_stage {args.from_stage} comes after --to_stage {args.to_stage}")
        stages = STAGES[lo:hi + 1]

    print(f"[pipeline] input genes : {in_genes}")
    print(f"[pipeline] background  : {background or '(not provided → GenePrioritizer degrades to theme_evidence only)'}")
    print(f"[pipeline] output dir  : {output_base}")
    print(f"[pipeline] species     : {p['species']} (taxid={p['species_id']}, token={p['genome_token']}, "
          f"PPI={p['ppi_species']}/{p['ppi_version']})")
    print(f"[pipeline] stages      : {' → '.join(stages)}"
          + ("  [--skip_ppi]" if args.skip_ppi else ""))
    print(f"[pipeline] log         : {log_path}", flush=True)

    t0 = time.time()
    timings: dict[str, float] = {}
    step_timings: list[tuple[str, str, float]] = []

    # --- preliminary step: InputParse_Agent (always runs, skips in seconds on cache hits) ---
    print(f"\n{'=' * 64}\n[inputparse] detecting input type and splitting ...\n{'=' * 64}", flush=True)
    timings[INPUT_STAGE] = run_stage(
        INPUT_STAGE, ARGV_FNS[INPUT_STAGE](p), log_path, step_timings)
    manifest_path = output_base / "InputParse_Agent" / "input_profile.json"
    if not manifest_path.is_file():
        sys.exit(f"[pipeline] InputParse did not produce a manifest: {manifest_path}")
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    detection = manifest["detection"]
    genes_csv = manifest["outputs"]["genes_csv"]
    p["input_genes"] = genes_csv               # BioTheme reads the pure gene table from here on
    manifest_de = (manifest["outputs"].get("de_table")
                   or manifest["outputs"].get("expression_table"))
    # when --de_table is explicit (including empty-string disable), keep the user's choice; otherwise use the derived table
    if p.get("de_table") is None and manifest_de:
        p["de_table"] = manifest_de
        p["_derived_de_table"] = manifest_de   # mark the origin to ease column-name forwarding decisions
    print(f"[pipeline] input parse : type={detection['final']['input_type']} "
          f"({detection['resolution']}), {manifest['stats']['n_genes']} genes"
          + (f" (up {manifest['stats']['n_up']} / down {manifest['stats']['n_down']})"
             if "n_up" in manifest["stats"] else ""))

    for stage in stages:
        timings[stage] = run_stage(stage, ARGV_FNS[stage](p), log_path, step_timings)

    total = time.time() - t0

    # step-level timing summary (each runner's [timing] marker lines) -> timing_summary.{json,md}
    md_path = write_timing_summary(
        output_base, str(in_genes), [INPUT_STAGE, *stages], timings, step_timings, total)

    print(f"\n{'=' * 64}\n[pipeline] all done, total {total / 60:.1f} min")
    print(f"  {INPUT_STAGE:<16} {timings[INPUT_STAGE] / 60:7.1f} min")
    for stage in stages:
        print(f"  {stage:<16} {timings[stage] / 60:7.1f} min")
        for st, name, sec in step_timings:
            if st == stage:
                print(f"    · {name:<44} {sec / 60:5.1f} min")
    print(f"\n[pipeline] runtime statistics: {output_base / 'timing_summary.json'}")
    print(f"                      {md_path}")
    print(f"[pipeline] output dir: {output_base}")
    print(f"  BioTheme_Agent/2_Themebuild/Thememiner.json          (themes)")
    print(f"  BioTheme_Agent/4_Evidence_map/                       (gene-theme mappings)")
    print(f"  GenePrioritizer_Agent/3_Gene_Rank/                   (RRA ranking)")
    print(f"  Mechanism_Agent/directed_network.tsv + mechanism_text.md")
    print(f"  Mechanism_Agent/04_global/gene_direction_prediction_direct.csv  (phenotype direction prediction)")
    print(f"  Traceviz_Agent/trace_network.html                     (provenance network)")
    print(f"[pipeline] log: {log_path}", flush=True)


if __name__ == "__main__":
    main()
