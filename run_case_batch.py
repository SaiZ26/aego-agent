#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""run_case_batch.py — batch-run run_pipeline.py over each dataset under case/data

Scans every subfolder of case/data/ (named like erfVII_vs_WT_Hypo/, containing
<subfolder>.csv + background.yaml, all Arabidopsis data), and invokes
run_pipeline.py in the project root for each one to run the specified stages
(by default only the first two sub-agents: BioTheme → GenePrioritizer;
--stages all restores all four stages, including Mechanism/Traceviz).
Results are saved to case/out/<subfolder>/.

Input adaptation (the case CSV is a multi-column DEG table, while run_pipeline
expects a single-column gene table):
    case/data/<name>/<name>.csv
        ├── GeneID column        → case/out/_derived/<name>/input_genes.csv (single gene column)
        └── <contrast>_FC column → case/out/_derived/<name>/de_table.csv
                               (columns gene,combined_logFC; FC values passed through
                                as-is; downstream only uses their sign for direction,
                                absolute values feed the expression ranking)

Usage:
    python run_case_batch.py                     # all datasets × (biotheme, geneprioritizer)
    python run_case_batch.py --dry_run           # only print the commands that would run
    python run_case_batch.py --datasets erfVII_vs_WT_Hypo,TBHP_vs_mock_WT
    python run_case_batch.py --stages all        # all four stages (incl. Mechanism/Traceviz)
    python run_case_batch.py --skip_ppi          # skip the external PPI API (saves time)

Stage execution: all four stages in order → a single run_pipeline call; any
other subset → per-stage --only calls (stages are chained via artifacts in the
output directory; the first failed stage stops that dataset and moves on to the
next one).

Completion detection: if case/out/<name>/timing_summary.json exists (written at
the end of every run_pipeline call, i.e. once the last stage finishes), the
dataset is skipped; --force forces a rerun. A single dataset failure does not
abort the batch; a summary is printed at the end and written to
case/out/batch_summary.md.
"""

from __future__ import annotations

import argparse
import csv
import os
import subprocess
import sys
import time
from pathlib import Path

ROOT_DIR = Path(__file__).resolve().parent
DATA_DIR = ROOT_DIR / "case" / "data"
OUT_DIR = ROOT_DIR / "case" / "out"
DERIVED_DIRNAME = "_derived"          # derived inputs go to case/out/_derived/<name>/
SUMMARY_NAME = "timing_summary.json"  # written at the end of every run_pipeline call → completion marker
STAGE_ORDER = ["biotheme", "geneprioritizer", "mechanism", "traceviz"]
DEFAULT_STAGES = "biotheme,geneprioritizer"  # run only the first two sub-agents

# Arabidopsis thaliana species parameters, see the run_pipeline.py doc example
SPECIES_ARGS = [
    "--species", "athaliana", "--species_id", "3702", "--genome_token", "NCBI",
    "--ppi_species", "athaliana", "--ppi_version", "TAIR10.1.NCBI",
]

# All LLM traffic goes through the GLM section of main/.env
# (GLM_BASE_URL/GLM_API_KEY/GLM_MODEL_NAME).
# Some subprocesses (e.g. GenePrioritizer evidence_score) only read os.environ
# without loading the .env file, so we export here; only GLM_* keys are
# exported, leaving the legacy keys in the deepseek section at the top of .env untouched.
GLM_ENV_KEYS = ("GLM_BASE_URL", "GLM_API_KEY", "GLM_MODEL_NAME", "GLM_THINKING")


def export_glm_env(main_env: Path) -> None:
    """Export the GLM_* settings from main/.env as environment variables (existing real variables are not overwritten)."""
    if not main_env.is_file():
        print(f"[case-batch] warning: {main_env} not found; subprocess LLM config falls back to component defaults")
        return
    for raw in main_env.read_text(encoding="utf-8").splitlines():
        line = raw.strip()
        if not line or line.startswith("#") or "=" not in line:
            continue
        k, v = line.split("=", 1)
        k, v = k.strip(), v.strip().strip('"').strip("'")
        if k in GLM_ENV_KEYS and v and not os.environ.get(k):
            os.environ[k] = v
    print(f"[case-batch] LLM = GLM ({os.environ.get('GLM_MODEL_NAME', '?')} @ "
          f"{os.environ.get('GLM_BASE_URL', '?')})")


# =========================================================
# Dataset discovery and input derivation
# =========================================================
def find_datasets(data_dir: Path) -> list[Path]:
    """Return subfolders under case/data that contain a CSV + background.yaml (sorted by name)."""
    if not data_dir.is_dir():
        sys.exit(f"[case-batch] data directory does not exist: {data_dir}")
    datasets = []
    for sub in sorted(data_dir.iterdir()):
        if not sub.is_dir() or sub.name.startswith("."):
            continue
        csvs = list(sub.glob("*.csv"))
        if csvs and (sub / "background.yaml").is_file():
            datasets.append(sub)
        else:
            print(f"[case-batch] skipping {sub.name}/ (missing CSV or background.yaml)")
    if not datasets:
        sys.exit(f"[case-batch] no valid dataset subfolders found under {data_dir}")
    return datasets


def derive_inputs(csv_path: Path, derive_dir: Path) -> tuple[Path, Path | None, int]:
    """Derive the two inputs run_pipeline needs from the multi-column DEG CSV.

    Returns (single-column gene table, DE table or None, gene count). The DE
    table's columns are named gene/combined_logFC — GenePrioritizer detects it
    by the "logfc" substring in column names, and Mechanism defaults to
    logfc_col=combined_logFC, so one table serves both sides."""
    with csv_path.open(newline="", encoding="utf-8-sig") as fh:
        rows = list(csv.reader(fh))
    if len(rows) < 2:
        sys.exit(f"[case-batch] CSV has no data rows: {csv_path}")
    header = [h.strip() for h in rows[0]]

    # gene column: prefer common gene-list headers, otherwise fall back to the first column
    gi = next((i for i, h in enumerate(header)
               if h.lower() in ("geneid", "gene_id", "gene", "id")), 0)
    # FC column: header ends with _FC (each dataset has a different prefix, e.g. erfVII vs WT (Hypo)_FC)
    fi = next((i for i, h in enumerate(header)
               if h.lower().endswith("_fc") and "logfc" not in h.lower()), None)

    genes: list[str] = []
    de_rows: list[tuple[str, str]] = []
    for r in rows[1:]:
        if len(r) <= gi or not r[gi].strip():
            continue
        g = r[gi].strip()
        genes.append(g)
        if fi is not None and len(r) > fi and r[fi].strip():
            de_rows.append((g, r[fi].strip()))

    derive_dir.mkdir(parents=True, exist_ok=True)
    genes_csv = derive_dir / "input_genes.csv"
    genes_csv.write_text("gene\n" + "\n".join(genes) + "\n", encoding="utf-8")

    de_csv: Path | None = None
    if de_rows:
        de_csv = derive_dir / "de_table.csv"
        with de_csv.open("w", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh)
            w.writerow(["gene", "combined_logFC"])
            w.writerows(de_rows)
    return genes_csv, de_csv, len(genes)


# =========================================================
# Batch execution
# =========================================================
def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="batch-run run_pipeline.py over each dataset under case/data, results saved to case/out/")
    parser.add_argument("--data_dir", default=str(DATA_DIR), help="data root directory (default case/data)")
    parser.add_argument("--out_dir", default=str(OUT_DIR), help="output root directory (default case/out)")
    parser.add_argument("--datasets", default=None,
                        help="run only the given datasets (comma-separated subfolder names, default all)")
    parser.add_argument("--python", default=sys.executable,
                        help="interpreter used to run run_pipeline.py (default the current Python)")
    parser.add_argument("--force", action="store_true",
                        help=f"ignore the completion marker ({SUMMARY_NAME}) and force a rerun")
    parser.add_argument("--dry_run", action="store_true", help="only print commands, do not execute")
    parser.add_argument("--no_de_table", action="store_true",
                        help="do not derive/pass the DE table (disables the expression leg and expression-direction extension)")
    # ---- passed through to run_pipeline.py ----
    parser.add_argument("--skip_ppi", action="store_true", help="pass-through: skip the external PPI API stage")
    parser.add_argument("--stages", default=DEFAULT_STAGES,
                        help="stages to run, comma-separated and executed in the given order (options: "
                             "biotheme/geneprioritizer/mechanism/traceviz, all=all four stages; "
                             f"default {DEFAULT_STAGES} runs only the first two sub-agents)")
    parser.add_argument("--top_n", type=int, default=None,
                        help="pass-through: Mechanism takes the top-N ranked genes (also used as Traceviz --top)")
    return parser


def main() -> None:
    args = build_parser().parse_args()
    data_dir, out_dir = Path(args.data_dir), Path(args.out_dir)
    datasets = find_datasets(data_dir)

    # stage parsing: all = all four stages; otherwise a comma-separated subset executed in the given order
    if args.stages.lower() == "all":
        stages = list(STAGE_ORDER)
    else:
        stages = [s.strip() for s in args.stages.split(",") if s.strip()]
        bad = [s for s in stages if s not in STAGE_ORDER]
        if bad or not stages:
            sys.exit(f"[case-batch] invalid --stages: {args.stages!r}; options: "
                     f"{'/'.join(STAGE_ORDER)} or all")

    if args.datasets:
        want = {s.strip() for s in args.datasets.split(",") if s.strip()}
        missing = want - {d.name for d in datasets}
        if missing:
            sys.exit(f"[case-batch] unknown datasets: {', '.join(sorted(missing))}")
        datasets = [d for d in datasets if d.name in want]

    out_dir.mkdir(parents=True, exist_ok=True)
    export_glm_env(ROOT_DIR / "main" / ".env")
    print(f"[case-batch] data dir   : {data_dir}  ({len(datasets)} datasets)")
    print(f"[case-batch] output dir : {out_dir}")
    print(f"[case-batch] stages     : {' → '.join(stages)}")
    print(f"[case-batch] datasets   : {', '.join(d.name for d in datasets)}\n", flush=True)

    results: list[dict] = []
    for idx, sub in enumerate(datasets, 1):
        name = sub.name
        output_base = out_dir / name
        tag = f"[{idx}/{len(datasets)}] {name}"

        if not args.force and (output_base / SUMMARY_NAME).is_file():
            print(f"{tag} already done ({SUMMARY_NAME} exists), skipping; add --force to rerun\n", flush=True)
            results.append({"name": name, "status": "skipped", "sec": 0.0})
            continue

        csv_path = next(sub.glob("*.csv"))
        try:
            genes_csv, de_csv, n_genes = derive_inputs(csv_path, out_dir / DERIVED_DIRNAME / name)
        except SystemExit:
            raise
        except Exception as exc:  # derivation failure affects only this dataset
            print(f"{tag} input derivation failed: {exc}\n", flush=True)
            results.append({"name": name, "status": "derive-failed", "sec": 0.0})
            continue

        base = [
            args.python, str(ROOT_DIR / "run_pipeline.py"),
            "--input_genes", str(genes_csv),
            "--background", str(sub / "background.yaml"),
            *SPECIES_ARGS,
            "--output_name", str(output_base),
        ]
        if de_csv and not args.no_de_table:
            base += ["--de_table", str(de_csv)]
        if args.skip_ppi:
            base.append("--skip_ppi")
        if args.top_n is not None:
            base += ["--top_n", str(args.top_n)]
        # all four stages in order → a single run_pipeline call (full timing summary); any
        # other subset → per-stage --only calls chained via artifacts in the output directory
        cmds = [base] if stages == STAGE_ORDER else [base + ["--only", s] for s in stages]

        print(f"{tag} input genes: {n_genes}" + (f", DE table rows: {len(de_csv.read_text().splitlines()) - 1}" if de_csv and not args.no_de_table else ""))
        for c in cmds:
            print(f"{tag} command: {' '.join(c)}")
        print(flush=True)
        if args.dry_run:
            results.append({"name": name, "status": "dry-run", "sec": 0.0})
            continue

        t0 = time.time()
        rc = 0
        for c in cmds:
            rc = subprocess.call(c, cwd=str(ROOT_DIR))
            if rc != 0:
                break  # later stages depend on earlier artifacts, stop this dataset here
        sec = time.time() - t0
        status = "ok" if rc == 0 else f"failed(rc={rc})"
        print(f"\n{tag} finished: {status}, took {sec / 60:.1f} min\n", flush=True)
        results.append({"name": name, "status": status, "sec": sec})
        # a failure does not abort the batch; continue with the next dataset

    # ---- summary ----
    total_min = sum(r["sec"] for r in results) / 60
    lines = [
        "# case batch run summary", "",
        f"- Generated at: {time.strftime('%Y-%m-%d %H:%M:%S')}",
        f"- Data dir: `{data_dir}` → output dir: `{out_dir}`",
        f"- Total time: {total_min:.1f} min (excluding skipped)", "",
        "| Dataset | Status | Time (min) |",
        "|---|---|---:|",
    ]
    for r in results:
        lines.append(f"| {r['name']} | {r['status']} | {r['sec'] / 60:.1f} |")
    print("=" * 64)
    print(f"[case-batch] all done, {len(results)} datasets, total {total_min:.1f} min")
    for r in results:
        print(f"  {r['status']:<14} {r['name']}")
    if not args.dry_run:
        summary_path = out_dir / "batch_summary.md"
        summary_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
        print(f"[case-batch] summary written: {summary_path}", flush=True)
    if any(r["status"].startswith(("failed", "derive-failed")) for r in results):
        sys.exit(1)


if __name__ == "__main__":
    main()
