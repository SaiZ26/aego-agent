#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Reference genome resolver ReferenceGenomeResolver
=================================================
Selects the reference genome based on an explicitly provided species_id and genome_token, and
locates the corresponding data files under species/gene-info and species/gokegg.

Basis of determination: species/species_reference_genomes.csv (one row per "species × reference
genome", with a gokegg_file column pointing to species/gokegg/<file>). The resolver only accepts
exact-matching combinations and no longer infers the reference genome from input gene IDs.

Non-NCBI tokens use the corresponding per-genome files directly; the public token ``NCBI``
corresponds to the NCBI aggregate record in the original table, and converts to the NCBI
namespace via GeneIdResolver.

The returned dict contains taxid, reference genome, data file paths, converted_genes,
gene_id_mapping, n_matched and n_convert.
"""

from __future__ import annotations

import csv
import os
from typing import Any, Dict, List, Optional

from utils import GeneIdResolver, load_gokegg_gene_ids, log, normalize_genes_to_ref

class ReferenceGenomeResolver:
    NCBI_LABEL = "NCBI reference genome"
    NCBI_TOKEN = "NCBI"

    def __init__(self, species_ref_csv: str, gokegg_dir: str, gene_info_dir: str,
                 id_xref_dir: str, species_id: Optional[str] = None,
                 genome_token: Optional[str] = None):
        self.species_ref_csv = species_ref_csv
        self.gokegg_dir = gokegg_dir
        self.gene_info_dir = gene_info_dir
        self.id_xref_dir = id_xref_dir
        self.species_id = str(species_id).strip() if species_id else None
        self.genome_token = str(genome_token).strip() if genome_token else None

    # ------------------------------------------------------------------ load
    def _load_ref_rows(self) -> List[Dict[str, Any]]:
        if not os.path.exists(self.species_ref_csv):
            log(f"⚠️  [GenomeResolver] Reference genome table not found: {self.species_ref_csv}")
            return []
        rows: List[Dict[str, Any]] = []
        with open(self.species_ref_csv, encoding="utf-8-sig", newline="") as f:
            for r in csv.DictReader(f):
                rows.append({
                    "taxid": (r.get("taxid") or "").strip(),
                    "species_name": (r.get("species_common_cn")
                                     or r.get("species_latin") or "").strip(),
                    "reference_genome": (r.get("reference_genome") or "").strip(),
                    "genome_token": (r.get("genome_token") or "").strip(),
                    "gokegg_file": (r.get("gokegg_file") or "").strip(),
                    "gene_id_example": (r.get("gene_id_example") or "").strip(),
                    "is_ncbi": (r.get("gokegg_file") or "").strip() == f"{(r.get('taxid') or '').strip()}.csv",
                })
        return rows

    # ---------------------------------------------------------------- resolve
    def resolve(self, input_genes: List[str]) -> Dict[str, Any]:
        inputs = [str(g).strip() for g in (input_genes or []) if str(g).strip()]
        if not self.species_id:
            raise ValueError("species_id is required for reference genome selection")
        if not self.genome_token:
            raise ValueError("genome_token is required for reference genome selection")

        rows = self._load_ref_rows()
        species_rows = [row for row in rows if row["taxid"] == self.species_id]
        if not species_rows:
            raise ValueError(f"species_id {self.species_id} is not present in {self.species_ref_csv}")

        def public_token(row: Dict[str, Any]) -> str:
            return self.NCBI_TOKEN if row["is_ncbi"] else row["genome_token"]

        selected = next((row for row in species_rows
                         if public_token(row) == self.genome_token), None)
        if selected is None:
            available = ", ".join(public_token(row) for row in species_rows)
            raise ValueError(
                f"genome_token {self.genome_token!r} is invalid for species_id "
                f"{self.species_id}; available tokens: {available}"
            )

        taxid = selected["taxid"]
        species_name = selected.get("species_name", "") or taxid
        gokegg_file = selected.get("gokegg_file") or f"{taxid}.csv"
        gene_info_path = os.path.join(self.gene_info_dir, gokegg_file)
        gokegg_path = os.path.join(self.gokegg_dir, gokegg_file)

        if not selected["is_ncbi"]:
            mode = "direct"
            genome_token = selected["genome_token"]
            reference_genome = selected["reference_genome"]
            # isoform normalization: when the input carries a protein isoform suffix (.n.m) that
            # does not match the gokegg reference (.n), strip the last segment
            ref_set = load_gokegg_gene_ids(gokegg_path)
            converted_genes, n_convert = (normalize_genes_to_ref(inputs, ref_set)
                                          if ref_set else (list(inputs), 0))
            gene_id_mapping = [{"input_gene": g, "converted_gene": cg,
                                "namespace": "genome", "converted": (g != cg)}
                               for g, cg in zip(inputs, converted_genes)]
            n_matched = len(inputs)
        else:
            mode = "convert"
            genome_token = self.NCBI_TOKEN
            reference_genome = self.NCBI_LABEL
            if inputs:
                resolver = GeneIdResolver(taxid, self.gokegg_dir, self.id_xref_dir)
                converted_genes, mapping = resolver.resolve(inputs)
            else:
                converted_genes = list(inputs)
                mapping = [{"input_gene": g, "converted_gene": g, "converted": False} for g in inputs]
            gene_id_mapping = [{**m, "namespace": "ncbi"} for m in mapping]
            n_matched, n_convert = 0, sum(1 for m in mapping if m.get("converted"))

        return {
            "mode": mode,
            "taxid": taxid,
            "species_name": species_name,
            "genome_token": genome_token,
            "reference_genome": reference_genome,
            "gene_info_path": gene_info_path,
            "gokegg_path": gokegg_path,
            "converted_genes": converted_genes,
            "gene_id_mapping": gene_id_mapping,
            "n_matched": n_matched,
            "n_convert": n_convert,
        }
