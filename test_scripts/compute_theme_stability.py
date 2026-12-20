#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
Theme-name stability across 10 replicates — multi-species / multi-set.

Auto-discovers every `<species>/<article>/run_NN` group under `--out-root`
(the out-repeat layout: each article folder groups run_01..run_NN replicate
directories). Each species/article pair is treated as one set. For each set:
  - Read Thememiner.json from every `*_run<i>` directory
  - Concatenate the (ordered) theme_name values into a single document per run
  - Embed each run's document with the local MedCPT encoder
    (mean-pooled last_hidden_state, L2-normalised — same scheme as
    main/go_graph/test/eval_similarity.py)
  - Compute the N x N pairwise cosine similarity matrix (default N=10)

Outputs (per set, written to <out-dir>/data/):
  - theme_similarity_matrix_<set>.csv          (long form: run_i, run_j, cosine)
  - theme_similarity_matrix_<set>.wide.csv     (N x N wide form for heatmap)
  - theme_run_meta_<set>.csv                    (per-run n_themes, doc_len)
"""
from __future__ import annotations

import argparse
import json
import re
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd


# ----------------------------------------------------------------------------
# Theme-name loading
# ----------------------------------------------------------------------------
def load_theme_names(thememiner_json_path: Path) -> list[str]:
    """Return the ordered list of `theme_name` from a Thememiner.json."""
    with open(thememiner_json_path, "r", encoding="utf-8") as fh:
        data = json.load(fh)
    # Preserve the file's order — this is the canonical order written by the
    # thememiner agent and is what we want to compare across replicates.
    return [entry.get("theme_name", "") or "" for entry in data]


def concatenate_run_themes(theme_names: list[str]) -> str:
    """Join a run's ordered theme names into a single document.

    Using a ". "-joined string keeps the relative position of every theme
    visible to the encoder (the order is what we want stability on).
    """
    return ". ".join(t.strip() for t in theme_names if t and t.strip())


# ----------------------------------------------------------------------------
# MedCPT encoder (loaded once, reused)
# ----------------------------------------------------------------------------
class MedCPTEncoder:
    """Minimal MedCPT encoder — same scheme as main/go_graph/test/eval_similarity.py."""

    def __init__(self, model_dir: Path, device: str | None = None):
        import torch
        import torch.nn.functional as F
        from transformers import AutoTokenizer, AutoModel

        self.torch = torch
        self.F = F
        self.device = (
            torch.device(device)
            if device
            else torch.device("cuda" if torch.cuda.is_available() else "cpu")
        )
        self.tokenizer = AutoTokenizer.from_pretrained(str(model_dir))
        self.model = AutoModel.from_pretrained(str(model_dir)).to(self.device)
        self.model.eval()

    def encode(self, texts: list[str], batch_size: int = 8, max_length: int = 512) -> np.ndarray:
        embs = []
        for i in range(0, len(texts), batch_size):
            batch = texts[i : i + batch_size]
            inputs = self.tokenizer(
                batch,
                padding=True,
                truncation=True,
                max_length=max_length,
                return_tensors="pt",
            ).to(self.device)
            with self.torch.no_grad():
                out = self.model(**inputs)
            v = out.last_hidden_state.mean(dim=1)
            v = self.F.normalize(v, p=2, dim=1)
            embs.append(v.cpu().numpy())
        return np.concatenate(embs, axis=0)


def cosine_matrix(emb: np.ndarray) -> np.ndarray:
    """emb is already L2-normalised, so cosine = emb @ emb.T."""
    return emb @ emb.T


def off_diag_mean(m: np.ndarray) -> float:
    n = m.shape[0]
    iu = np.triu_indices(n, k=1)
    return float(np.mean(m[iu]))


# ----------------------------------------------------------------------------
# Auto-discovery of (species -> set -> [run dirs])
# ----------------------------------------------------------------------------
RUN_DIR_RE = re.compile(r"^run_\d+$")


def discover_sets(out_root: Path) -> dict[str, dict[str, list[Path]]]:
    """Walk <out_root>/<species>/<article>/run_NN/...

    The out-repeat layout: each <article> folder contains run_01..run_NN
    replicate directories. Each species/article pair is treated as one set.

    Returns: {species: {article: [run_dir, run_dir, ...]}} with runs sorted.
    """
    structure: dict[str, dict[str, list[Path]]] = defaultdict(lambda: defaultdict(list))
    if not out_root.exists():
        raise FileNotFoundError(f"out_root not found: {out_root}")

    for species_dir in sorted(p for p in out_root.iterdir() if p.is_dir()):
        for article_dir in sorted(p for p in species_dir.iterdir() if p.is_dir()):
            runs = sorted(
                d for d in article_dir.iterdir()
                if d.is_dir() and RUN_DIR_RE.match(d.name)
            )
            if runs:
                structure[species_dir.name][article_dir.name].extend(runs)

    # Drop any set with fewer than 2 runs (cannot build a similarity matrix)
    cleaned: dict[str, dict[str, list[Path]]] = {}
    for sp, sets in structure.items():
        kept = {s: sorted(runs) for s, runs in sets.items() if len(runs) >= 2}
        if kept:
            cleaned[sp] = kept
    return cleaned


# ----------------------------------------------------------------------------
# Per-set pipeline
# ----------------------------------------------------------------------------
def run_set(
    set_label: str,
    run_dirs: list[Path],
    out_dir: Path,
    encoder: MedCPTEncoder,
) -> tuple[Path, Path]:
    """Compute & save the NxN similarity matrix for one set."""
    docs, meta = [], []
    for i, rd in enumerate(run_dirs, start=1):
        tm_path = rd / "thememiner_agent" / "Thememiner.json"
        if not tm_path.exists():
            raise FileNotFoundError(f"[{set_label}] Missing {tm_path}")
        names = load_theme_names(tm_path)
        docs.append(concatenate_run_themes(names))
        meta.append({"run": i, "run_dir": rd.name, "n_themes": len(names), "doc_len": len(docs[-1])})

    print(f"[{set_label}] encoding {len(docs)} runs ...")
    emb = encoder.encode(docs)
    sim = cosine_matrix(emb)

    n = len(run_dirs)
    run_labels = [f"run{i}" for i in range(1, n + 1)]
    wide_df = pd.DataFrame(sim, index=run_labels, columns=run_labels)
    wide_df.index.name = "run"

    long_df = (
        wide_df.reset_index()
        .melt(id_vars="run", var_name="run_j", value_name="cosine")
        .rename(columns={"run": "run_i"})
    )

    wide_path = out_dir / f"theme_similarity_matrix_{set_label}.wide.csv"
    long_path = out_dir / f"theme_similarity_matrix_{set_label}.csv"
    wide_df.to_csv(wide_path)
    long_df.to_csv(long_path, index=False)

    meta_df = pd.DataFrame(meta)
    meta_df.to_csv(out_dir / f"theme_run_meta_{set_label}.csv", index=False)

    print(
        f"[{set_label}] mean off-diagonal cosine = "
        f"{off_diag_mean(sim):.4f}  ->  {wide_path.name}, {long_path.name}"
    )
    return wide_path, long_path


# ----------------------------------------------------------------------------
# CLI
# ----------------------------------------------------------------------------
def main(argv: list[str] | None = None) -> int:
    here = Path(__file__).resolve().parent
    repo = here.parents[2]  # .../agent-new-2

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--out-root",
        default=str(repo / "out-repeat"),
        help="Root containing <species>/<article>/run_NN/ subdirs",
    )
    p.add_argument(
        "--medcpt",
        default=str(repo / "main" / "embedding_model" / "medcpt"),
        help="Path to local MedCPT model dir",
    )
    p.add_argument(
        "--out-dir",
        default=str(here),
        help="Where to write CSV outputs (default: this script's dir)",
    )
    p.add_argument(
        "--species",
        nargs="+",
        default=None,
        help="Optional subset of species folder names to process (default: all)",
    )
    args = p.parse_args(argv)

    out_root = Path(args.out_root)
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    structure = discover_sets(out_root)
    if args.species:
        structure = {sp: structure[sp] for sp in args.species if sp in structure}

    if not structure:
        print(f"[WARN] no <article>/run_NN groups found under {out_root}")
        return 1

    print(f"[INFO] loading MedCPT from {args.medcpt}")
    encoder = MedCPTEncoder(Path(args.medcpt))

    total = sum(len(sets) for sets in structure.values())
    print(f"[INFO] discovered {total} sets across {len(structure)} species")
    done = 0
    for species, sets in structure.items():
        for set_label, run_dirs in sets.items():
            # Prefix with species when the set name itself isn't unique
            # (avoids bnapus_M_vs_CK colliding with anything else).
            label = set_label if set_label.startswith(f"{species}_") else f"{species}_{set_label}"
            run_set(label, run_dirs, out_dir, encoder)
            done += 1

    print(f"[OK] {done} sets done.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
