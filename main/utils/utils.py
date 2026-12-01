#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
PlantGeneAgent shared utility functions
========================================
Provides the generic gene ID resolver GeneIdResolver (converting arbitrary input namespaces to
the gokegg gene_id) and its helpers, plus the timestamped logging function log.
"""

import csv
import os
import re
from datetime import datetime
from typing import Any, Dict, List, Optional, Tuple

import pandas as pd


def log(msg: str) -> None:
    """Timestamped log output"""
    ts = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
    print(f"[{ts}] {msg}", flush=True)


# ---------------------------------------------------------------------------
# Gene ID isoform normalization (input carries a protein isoform suffix .n.m; stripped when the reference is gene-level .n)
# ---------------------------------------------------------------------------
def load_gokegg_gene_ids(gokegg_csv) -> set:
    """Load the gene_id column of the gokegg csv into a set (reference namespace)."""
    out: set = set()
    try:
        with open(gokegg_csv, encoding="utf-8-sig") as f:
            for row in csv.DictReader(f):
                g = (row.get("gene_id") or "").strip()
                if g and g != "nan":
                    out.add(g)
    except OSError:
        pass
    return out


def isoform_match_rate(genes, ref_set) -> float:
    """Hit rate of genes against the reference namespace (isoform-suffix tolerant): both exact hits and hits after stripping the last segment count."""
    if not genes:
        return 0.0
    hit = sum(1 for g in genes
              if g in ref_set or ("." in g and g.rsplit(".", 1)[0] in ref_set))
    return hit / len(genes)


def normalize_genes_to_ref(genes, ref_set):
    """Normalize gene IDs to the reference namespace: when the raw value is not in ref, use the
    value stripped of its last .segment (isoform) if that hits ref.
    Returns (normalized_list, n_changed). No-op when ref_set is empty."""
    norm: list = []
    changed = 0
    for g in genes:
        if not ref_set or g in ref_set:
            norm.append(g)
        elif "." in g:
            s = g.rsplit(".", 1)[0]
            if s in ref_set:
                norm.append(s)
                changed += 1
            else:
                norm.append(g)
        else:
            norm.append(g)
    return norm, changed


# =========================================================
# Generic gene ID resolver GeneIdResolver
# =========================================================
# Design goals:
#   Given species_id, automatically locate species/gokegg/<taxid>.csv (the target namespace,
#   i.e. the directly analyzable gene_id) and species/id_xref/<taxid>.csv (the ID mapping table).
#   Using "column overlap", auto-detect which id_xref column the input genes belong to (the source
#   column) and which column corresponds to the target namespace (the target column), thereby
#   converting any input namespace to gokegg's gene_id.
#
#   - If the input mostly already falls in the target namespace → treat as directly usable, no
#     conversion (identity).
#   - If the species has no id_xref file (e.g. 3702 Arabidopsis, 3847 soybean) and the input does
#     not match the target → return identity with a warning (conversion impossible).
#
# Key correction: maize (4577)'s gokegg gene_id is the NCBI LOC, so the target column is chosen
#   as ncbi_gene_id automatically (rather than the old v4→v5); both v4/LOC inputs resolve correctly.

# 10 crop taxids → names (consistent with crop_species_mapping.tsv)
SPECIES_NAMES: Dict[str, str] = {
    "3702": "Arabidopsis thaliana",
    "39947": "Oryza sativa (Rice)",
    "4072": "Capsicum annuum (Pepper)",
    "3847": "Glycine max (Soybean)",
    "3635": "Gossypium hirsutum (Cotton)",
    "3708": "Brassica napus (Rape)",
    "4565": "Triticum aestivum (Wheat)",
    "4081": "Solanum lycopersicum (Tomato)",
    "4113": "Solanum tuberosum (Potato)",
    "4577": "Zea mays (Maize)",
}


def _peek_has_header(path: str, sep: str = ",", nrows: int = 5) -> bool:
    """Detect whether the CSV first line is a header.

    Heuristic: compare the fraction of digit-bearing cells between the first and second rows.
    A header row usually has fewer digit-bearing cells than data rows.
    If the second row's digit fraction > the first row's → the first row is judged a header.
    """
    try:
        peek = pd.read_csv(path, sep=sep, header=None, nrows=nrows, encoding='utf-8-sig', dtype=str)
    except Exception:
        return True  # on read failure, conservatively assume a header
    if peek.empty or peek.shape[0] < 2:
        return True

    def digit_frac(cells):
        vals = [str(v) for v in cells if str(v).strip() and str(v) != 'nan']
        if not vals:
            return 0.0
        return sum(1 for v in vals if re.search(r'\d', v) is not None) / len(vals)

    first = peek.iloc[0].tolist()
    second = peek.iloc[1].tolist()
    return digit_frac(second) > digit_frac(first)


def _expand_values(series: pd.Series) -> set:
    """Expand a column (which may contain comma-joined multi-value cells) into a deduplicated set."""
    out: set = set()
    for v in series.dropna().astype(str):
        if v == 'nan':
            continue
        for tok in v.split(','):
            tok = tok.strip()
            if tok:
                out.add(tok)
    return out


# protein isoform decimal suffix, e.g. A01p00010.1_BnaDAR / AT1G12345.1 → strip the .N suffix
_ISOFORM_RE = re.compile(r"\.\d+(?=_|$)")


def _normalize_isoform(tok: str) -> str:
    """Strip the protein isoform decimal suffix (.N), for cross-namespace matching.

    Examples: 'A01p00010.1_BnaDAR' -> 'A01p00010_BnaDAR'; 'AT1G12345.2' -> 'AT1G12345'.
    Only strips .N before _ or at end of string; IDs without the pattern are returned as-is.
    """
    return _ISOFORM_RE.sub("", tok)


class GeneIdResolver:
    """Generic gene ID resolver: converts input gene IDs into gokegg's gene_id namespace."""

    def __init__(self, species_id: str, gokegg_dir: str, id_xref_dir: str,
                 no_convert_frac: float = 0.5, only_first: bool = True):
        self.species_id = str(species_id)
        self.gokegg_dir = gokegg_dir
        self.id_xref_dir = id_xref_dir
        self.no_convert_frac = no_convert_frac
        self.only_first = only_first
        self.species_name = SPECIES_NAMES.get(self.species_id, self.species_id)
        # whether to isoform-normalize the target column (auto-enabled when exact overlap is
        # insufficient; see _detect_columns)
        self._normalize_dst = False

    # ---- path location ----
    def gokegg_path(self) -> str:
        return os.path.join(self.gokegg_dir, f"{self.species_id}.csv")

    def id_xref_path(self) -> Optional[str]:
        p = os.path.join(self.id_xref_dir, f"{self.species_id}.csv")
        return p if os.path.exists(p) else None

    # ---- load the target namespace ----
    def _load_target_set(self) -> Optional[set]:
        path = self.gokegg_path()
        if not os.path.exists(path):
            log(f"⚠️  [Resolver] gokegg file not found: {path}")
            return None
        try:
            df = pd.read_csv(path, usecols=['gene_id'], dtype=str, encoding='utf-8-sig')
        except Exception:
            df = pd.read_csv(path, dtype=str, encoding='utf-8-sig')
            if 'gene_id' not in df.columns:
                df.columns = ['gene_id'] + list(df.columns[1:])
        return set(df['gene_id'].dropna().astype(str).str.strip()) - {''}

    # ---- load id_xref ----
    def _load_id_xref(self) -> Optional[pd.DataFrame]:
        path = self.id_xref_path()
        if not path:
            return None
        has_header = _peek_has_header(path)
        df = pd.read_csv(path, header=0 if has_header else None,
                         dtype=str, encoding='utf-8-sig', keep_default_na=False)
        if not has_header:
            df.columns = [f"col{i}" for i in range(df.shape[1])]
        return df

    # ---- main entry ----
    def resolve(self, input_genes: List[str]) -> Tuple[List[str], List[Dict[str, Any]]]:
        """
        Resolve and convert the input gene list.

        Returns:
            (converted_genes, mapping)
            - converted_genes: converted gene ID list, same length and aligned with the input
              (unmatched entries keep their original value).
            - mapping: [{"input_gene": ..., "converted_gene": ..., "converted": bool}, ...] (in input order).
        """
        inputs = [str(g).strip() for g in (input_genes or [])]
        input_set = set(inputs)

        target_set = self._load_target_set()
        if target_set is None:
            # no gokegg target set; cannot judge, identity directly
            log(f"⚠️  [Resolver] No gokegg target set; species {self.species_id} skips ID conversion")
            return self._identity(inputs)

        if inputs:
            frac = len(input_set & target_set) / len(input_set)
        else:
            frac = 0.0
        log(f"🧬 [Resolver] species {self.species_id} ({self.species_name}) | "
            f"{len(inputs)} input entries | {frac*100:.1f}% directly matching the gokegg target namespace")

        # Case 1: the input mostly already falls in the target namespace → use directly
        if frac >= self.no_convert_frac:
            log(f"✅ [Resolver] Input is already in the directly analyzable namespace; no conversion needed")
            return self._identity(inputs)

        # Case 2: conversion via id_xref required
        xref = self._load_id_xref()
        if xref is None or xref.empty:
            log(f"⚠️  [Resolver] Species {self.species_id} has no id_xref mapping file; "
                f"cannot convert the input to the gokegg namespace, keeping original IDs (may hurt enrichment hit rate)")
            return self._identity(inputs)

        src_col, dst_col = self._detect_columns(xref, input_set, target_set)
        if not src_col or not dst_col:
            log(f"⚠️  [Resolver] Cannot locate source/target columns in id_xref; keeping original IDs")
            return self._identity(inputs)

        src_map = self._build_src_to_dst(xref, src_col, dst_col)
        converted = []
        mapping = []
        hit = 0
        for g in inputs:
            c = src_map.get(g)
            if c:
                hit += 1
                converted.append(c)
                mapping.append({"input_gene": g, "converted_gene": c, "converted": True})
            else:
                converted.append(g)
                mapping.append({"input_gene": g, "converted_gene": g, "converted": False})
        log(f"🔁 [Resolver] {src_col} → {dst_col}: converted {hit}/{len(inputs)} entries")
        return converted, mapping

    # ---- helpers ----
    def _identity(self, inputs: List[str]) -> Tuple[List[str], List[Dict[str, Any]]]:
        converted = list(inputs)
        mapping = [{"input_gene": g, "converted_gene": g, "converted": False} for g in inputs]
        return converted, mapping

    def _detect_columns(self, xref: pd.DataFrame, input_set: set, target_set: set) -> Tuple[Optional[str], Optional[str]]:
        """Select the source column (largest overlap with input) and target column (largest overlap with target) by column overlap.

        The target side first tries exact overlap; if exact overlap is 0 (common when id_xref uses
        the isoform decimal `A01p00010.1_BnaDAR` while the gokegg target has no decimal
        `A01p00010_BnaDAR`), fall back to overlap comparison after isoform normalization and set
        self._normalize_dst=True, so _build_src_to_dst's output values land in the gokegg namespace.
        """
        src_col, src_best = None, 0
        dst_col, dst_best = None, 0
        for col in xref.columns:
            vals = _expand_values(xref[col])
            if not vals:
                continue
            s = len(vals & input_set)
            if s > src_best:
                src_best, src_col = s, col
            d = len(vals & target_set)
            if d > dst_best:
                dst_best, dst_col = d, col
        if src_best == 0:
            src_col = None
        # insufficient exact target overlap → try overlap after isoform normalization (the target itself usually has no decimals)
        if dst_best == 0 and target_set:
            norm_target = {_normalize_isoform(t) for t in target_set}
            for col in xref.columns:
                vals = _expand_values(xref[col])
                if not vals:
                    continue
                d = len({_normalize_isoform(v) for v in vals} & norm_target)
                if d > dst_best:
                    dst_best, dst_col = d, col
            if dst_col is not None:
                self._normalize_dst = True
        else:
            self._normalize_dst = False
        if dst_best == 0:
            dst_col = None
        return src_col, dst_col

    def _build_src_to_dst(self, xref: pd.DataFrame, src_col: str, dst_col: str) -> Dict[str, str]:
        """Build a source → target dictionary. The source column supports comma multi-values (each token
        maps); when the target column is multi-valued, only_first takes the first value.

        If _detect_columns enabled isoform normalization, target values also have their .N decimal
        suffix stripped, so conversion results land in the gokegg target namespace (no decimals).
        """
        out: Dict[str, str] = {}
        for _, row in xref.iterrows():
            dst_raw = str(row.get(dst_col, '')).strip()
            if not dst_raw or dst_raw == 'nan':
                continue
            if self.only_first:
                dst_val = dst_raw.split(',')[0].strip()
            else:
                dst_val = dst_raw
            if not dst_val:
                continue
            if self._normalize_dst:
                dst_val = _normalize_isoform(dst_val)
            src_raw = str(row.get(src_col, '')).strip()
            if not src_raw or src_raw == 'nan':
                continue
            for tok in src_raw.split(','):
                tok = tok.strip()
                if tok and tok not in out:
                    out[tok] = dst_val
        return out
