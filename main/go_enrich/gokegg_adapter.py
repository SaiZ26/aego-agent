#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
gokegg adapter (dual-schema aware)
===================================
Expands the wide tables under species/gokegg into the 2-column long tables required by local
enrichment analysis:

- local_go_enrichment  needs: [go_id, gene_id]
- local_kegg_enrichment needs: [pathway_id, gene_id]

Two schemas are supported (auto-detected):
  1) Aggregated/NCBI wide table: gene_id, go_terms, kegg_pathway (GO/KEGG joined by ';')
  2) Per-reference-genome wide table: protein_id, gene_id, GO, KEGG, KEGG_Pathway
     (GO joined by ',' with quoted fields; pathways use the KEGG_Pathway column, joined by ',')

Also provides multi-file merge variants (to_*_csv_multi): expanding the two gokegg tables —
per-genome + NCBI — and concatenating them into one long table, for enrichment over mixed
namespaces (some genes via per-genome annotation, some via the NCBI fallback).

The 3rd positional argument cache_key (old callers passed species_id, used as the cache file name
prefix) remains compatible.
"""

import os
from typing import List, Optional

import pandas as pd


def _split_terms(value, sep: str = ";") -> List[str]:
    s = "" if pd.isna(value) else str(value).strip()
    if not s or s == "nan":
        return []
    return [t.strip() for t in s.split(sep) if t.strip()]


def _detect_schema(df: pd.DataFrame):
    """Return (go_col, go_sep, kegg_col, kegg_sep); None when a column is absent."""
    cols = {str(c).strip() for c in df.columns}
    if "GO" in cols:
        go_col, go_sep = "GO", ","
    elif "go_terms" in cols:
        go_col, go_sep = "go_terms", ";"
    else:
        go_col, go_sep = None, ";"
    if "KEGG_Pathway" in cols:
        kegg_col, kegg_sep = "KEGG_Pathway", ","
    elif "kegg_pathway" in cols:
        kegg_col, kegg_sep = "kegg_pathway", ";"
    else:
        kegg_col, kegg_sep = None, ";"
    return go_col, go_sep, kegg_col, kegg_sep


def _read_gokegg(gokegg_csv: str) -> pd.DataFrame:
    df = pd.read_csv(gokegg_csv, low_memory=False, encoding='utf-8-sig')
    df.columns = [str(c).strip() for c in df.columns]
    return df


def explode_gokegg_to_gene_go(gokegg_csv: str) -> pd.DataFrame:
    """gene_id,GO/go_terms → [go_id, gene_id] long table (auto-detects column name and delimiter)."""
    df = _read_gokegg(gokegg_csv)
    go_col, go_sep, _, _ = _detect_schema(df)
    records = []
    if go_col:
        for _, row in df.iterrows():
            gene = str(row.get("gene_id", "")).strip()
            if not gene or gene == "nan":
                continue
            for go in _split_terms(row.get(go_col), go_sep):
                records.append({"go_id": go, "gene_id": gene})
    return pd.DataFrame(records, columns=["go_id", "gene_id"])


def explode_gokegg_to_kegg(gokegg_csv: str) -> pd.DataFrame:
    """gene_id,KEGG_Pathway/kegg_pathway → [pathway_id, gene_id] long table."""
    df = _read_gokegg(gokegg_csv)
    _, _, kegg_col, kegg_sep = _detect_schema(df)
    records = []
    if kegg_col:
        for _, row in df.iterrows():
            gene = str(row.get("gene_id", "")).strip()
            if not gene or gene == "nan":
                continue
            for pw in _split_terms(row.get(kegg_col), kegg_sep):
                records.append({"pathway_id": pw, "gene_id": gene})
    return pd.DataFrame(records, columns=["pathway_id", "gene_id"])


def _cache_is_fresh(cache_path: str, source_path: str) -> bool:
    """Return True when the cache exists and its mtime is not older than the source gokegg file (reusable as-is)."""
    return (os.path.exists(cache_path)
            and os.path.exists(source_path)
            and os.path.getmtime(cache_path) >= os.path.getmtime(source_path))


def _resolve_key(cache_key: Optional[str], gokegg_csv: str) -> str:
    if cache_key:
        return cache_key
    return os.path.splitext(os.path.basename(gokegg_csv))[0]


def to_gene_go_csv(gokegg_csv: str, out_dir: str, cache_key: Optional[str] = None) -> str:
    """Expand a single gokegg file's GO annotations into a 2-column CSV on disk and return the path.

    cache_key serves as the cache file name prefix (old callers passed species_id, equivalent to the cache key).
    """
    os.makedirs(out_dir, exist_ok=True)
    key = _resolve_key(cache_key, gokegg_csv)
    out_path = os.path.join(out_dir, f"{key}_gene_go_from_gokegg.csv")
    if _cache_is_fresh(out_path, gokegg_csv):
        return out_path
    df = explode_gokegg_to_gene_go(gokegg_csv)
    df.to_csv(out_path, index=False)
    return out_path


def to_kegg_pathway_csv(gokegg_csv: str, out_dir: str, cache_key: Optional[str] = None) -> str:
    """Expand a single gokegg file's KEGG pathways into a 2-column CSV on disk and return the path."""
    os.makedirs(out_dir, exist_ok=True)
    key = _resolve_key(cache_key, gokegg_csv)
    out_path = os.path.join(out_dir, f"{key}_kegg_from_gokegg.csv")
    if _cache_is_fresh(out_path, gokegg_csv):
        return out_path
    df = explode_gokegg_to_kegg(gokegg_csv)
    df.to_csv(out_path, index=False)
    return out_path


def to_gene_go_csv_multi(gokegg_csv_list: List[str], out_dir: str, cache_key: str) -> str:
    """Expand multiple gokegg files (e.g. per-genome + NCBI) and concat into one GO long table, cached."""
    os.makedirs(out_dir, exist_ok=True)
    out_path = os.path.join(out_dir, f"{cache_key}_gene_go_from_gokegg.csv")
    sources = [p for p in gokegg_csv_list if p and os.path.exists(p)]
    newest = max((os.path.getmtime(p) for p in sources), default=0)
    if sources and os.path.exists(out_path) and os.path.getmtime(out_path) >= newest:
        return out_path
    frames = [f for f in (explode_gokegg_to_gene_go(p) for p in sources) if not f.empty]
    if not frames:
        pd.DataFrame(columns=["go_id", "gene_id"]).to_csv(out_path, index=False)
    else:
        pd.concat(frames, ignore_index=True).to_csv(out_path, index=False)
    return out_path


def to_kegg_pathway_csv_multi(gokegg_csv_list: List[str], out_dir: str, cache_key: str) -> str:
    """Expand multiple gokegg files and concat into one KEGG long table, cached."""
    os.makedirs(out_dir, exist_ok=True)
    out_path = os.path.join(out_dir, f"{cache_key}_kegg_from_gokegg.csv")
    sources = [p for p in gokegg_csv_list if p and os.path.exists(p)]
    newest = max((os.path.getmtime(p) for p in sources), default=0)
    if sources and os.path.exists(out_path) and os.path.getmtime(out_path) >= newest:
        return out_path
    frames = [f for f in (explode_gokegg_to_kegg(p) for p in sources) if not f.empty]
    if not frames:
        pd.DataFrame(columns=["pathway_id", "gene_id"]).to_csv(out_path, index=False)
    else:
        pd.concat(frames, ignore_index=True).to_csv(out_path, index=False)
    return out_path
