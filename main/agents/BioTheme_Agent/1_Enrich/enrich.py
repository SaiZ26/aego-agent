"""GO/KEGG enrichment agent."""

import csv
import json
import os
import requests
import pandas as pd
import numpy as np
import torch

# Local GO enrichment analysis
from go_enrich.local_go_enrich import local_go_enrichment, get_gene_go_csv
# g:Profiler online-API GO enrichment analysis
from go_enrich.gproflier import get_go_enrichment as gprofiler_go_enrichment
# Local KEGG enrichment analysis
from go_enrich.local_kegg_enrich import local_kegg_enrichment

# GO namespace -> source short code (consistent with g:Profiler's BP/MF/CC
# sub-ontology convention). Local enrichment results are labeled with a
# per-term namespace-derived source rather than a uniform "GO"; as a fallback,
# the rare namespaces that remain empty (neither in the graph nor an alt_id)
# are labeled "GO".
_GO_NS_TO_SOURCE = {
    "biological_process": "BP",
    "molecular_function": "MF",
    "cellular_component": "CC",
}


class Enrich:
    def __init__(self, genes, species, type, medcpt_path,
                 species_id=None, gene_go_csv=None, gene_id_csv=None,
                 use_local_go_db=True, use_local_kegg_db=False,
                 kegg_pathway_csv=None, significance_threshold_method="fdr",
                 fetch_kegg_names=True, pval_threshold=0.05):
        self.genes = genes
        self.species = species
        self.type = type
        self.medcpt_path = medcpt_path
        self.medcpt_batch_size = 64
        self.use_local_go_db = use_local_go_db
        # Multiple-testing correction method (g:Profiler naming): default fdr (BH);
        # alternatives are g_SCS (local -> BH approximation) and bonferroni
        self.significance_threshold_method = significance_threshold_method
        self.pval_threshold = float(pval_threshold)
        # The KEGG backend is decided explicitly by use_local_kegg_db (stage1 already
        # passes it aligned with use_local_go_db; in online mode both are False ->
        # GO and KEGG both go through g:Profiler online)
        self.use_local_kegg_db = bool(use_local_kegg_db)
        self.kegg_pathway_csv = kegg_pathway_csv
        # Whether local KEGG results resolve ko ids into pathway names via
        # rest.kegg.jp before output (falls back to the id on failure)
        self.fetch_kegg_names = bool(fetch_kegg_names)

        # Local enrichment path parameters
        # Priority: explicit gene_go_csv > automatic resolution via species_id
        self.species_id = species_id
        if gene_go_csv:
            self.gene_go_csv = gene_go_csv
        elif species_id:
            try:
                self.gene_go_csv = get_gene_go_csv(species_id)
            except FileNotFoundError:
                # Older go_database missing this species' file -> degrade to None
                # (handled by g:Profiler or the gokegg adapter output)
                self.gene_go_csv = None
        else:
            self.gene_go_csv = None
        self.gene_id_csv = gene_id_csv  # default None

        # Shared MedCPT encoder (built lazily by _encoder(); see medcpt.py).
        self._medcpt = None

    def get_go_enrichment(self, gene, specie, pval=0.05, highlight=True, all_results=False):
        """
        GO enrichment analysis: chooses the local database or the g:Profiler online
        API based on the use_local_go_db parameter.

        Args:
            gene: gene list
            specie: species name (for the g:Profiler API)
            pval: p-value threshold
            highlight: whether to highlight significant terms
            all_results: whether to return all results (including non-significant)

        Returns:
            list: GO enrichment analysis result list
        """
        if self.use_local_go_db:
            if not self.gene_go_csv:
                raise FileNotFoundError("Local GO annotation CSV is required")
            return self._get_go_enrichment_local(gene, pval, highlight, all_results)
        else:
            return self._get_go_enrichment_gprofiler(gene, specie, pval, highlight, all_results)

    def _get_go_enrichment_local(self, gene, pval=0.05, highlight=True, all_results=False):
        """
        GO enrichment analysis against the local database.
        """
        kwargs = {
            "gene_list": gene,
            "pval_threshold": pval,
            "highlight": highlight,
            "all_results": all_results,
            "significance_threshold_method": self.significance_threshold_method,
        }
        if self.gene_go_csv:
            kwargs["gene_go_csv"] = self.gene_go_csv
        if self.gene_id_csv:
            kwargs["gene_id_csv"] = self.gene_id_csv

        df_result = local_go_enrichment(**kwargs)

        # Convert the DataFrame into a dict-list format compatible with the g:Profiler API
        results = []
        for _, row in df_result.iterrows():
            intersections_str = row.get("intersections", "")
            intersection_genes = intersections_str.split(",") if intersections_str else []

            term_dict = {
                "description": row.get("go_name", ""),
                "name": row.get("go_name", ""),
                "native": row.get("go_id", ""),
                "parents": [],
                "term_size": int(row.get("term_size", 0)),
                "query_size": int(row.get("query_size", 0)),
                "p_value": float(row.get("p_value", 1.0)),
                "source": _GO_NS_TO_SOURCE.get(row.get("namespace", ""), "GO"),
                "intersection_size": int(row.get("intersection_size", 0)),
                "significant": float(row.get("p_adjusted", 1.0)) < pval,
                "namespace": row.get("namespace", ""),
                "p_adjusted": float(row.get("p_adjusted", 1.0)),
                "enrichment_ratio": float(row.get("enrichment_ratio", 0)),
                "intersections": intersection_genes,
            }
            if highlight and "highlighted" in row.index:
                term_dict["highlighted"] = bool(row["highlighted"])
            results.append(term_dict)

        return results

    def _get_go_enrichment_gprofiler(self, gene, specie, pval=0.05, highlight=True, all_results=False):
        """
        GO enrichment analysis via the g:Profiler online API.
        """
        results_raw = gprofiler_go_enrichment(
            gene=gene, specie=specie, pval=pval,
            highlight=highlight, all_results=all_results
        )

        # g:Profiler results may already be in dict-list format and can be returned
        # directly; however, make sure each term carries a "genes" field compatible
        # with later processing
        results = []
        for item in results_raw:
            term_dict = {
                "description": item.get("name", ""),
                "name": item.get("name", ""),
                "native": item.get("native", ""),
                "parents": item.get("parents", []),
                "term_size": int(item.get("term_size", 0)),
                "query_size": int(item.get("query_size", 0)),
                "p_value": (
                    float(item["p_value"])
                    if item.get("p_value") is not None
                    else None
                ),
                "source": item.get("source", "GO"),
                "intersection_size": int(item.get("intersection_size", 0)),
                "significant": item.get("significant", True),
                "namespace": item.get("namespace", ""),
                "p_adjusted": float(item.get("p_adjusted", 1.0)),
                "enrichment_ratio": float(item.get("enrichment_ratio", 0)),
                "intersections": item.get("intersections", []),
            }
            if highlight:
                term_dict["highlighted"] = item.get("highlighted", True)
            results.append(term_dict)

        return results

    def get_kegg_enrichment(self, gene, specie, pval=0.05, highlight=True, all_results=False):
        """KEGG enrichment analysis: chooses local or the g:Profiler online API based on use_local_kegg_db."""
        if self.use_local_kegg_db:
            if not self.kegg_pathway_csv:
                raise FileNotFoundError("Local KEGG annotation CSV is required")
            return self._get_kegg_enrichment_local(gene, pval, all_results)
        return self._get_kegg_enrichment_gprofiler(gene, specie, pval, highlight, all_results)

    def _get_kegg_enrichment_local(self, gene, pval=0.05, all_results=False):
        """KEGG enrichment analysis against the local database."""
        df_result = local_kegg_enrichment(
            gene_list=gene,
            kegg_pathway_csv=self.kegg_pathway_csv,
            pval_threshold=pval,
            significance_threshold_method=self.significance_threshold_method,
            all_results=all_results,
        )
        results = []
        for _, row in df_result.iterrows():
            intersections_str = row.get("intersections", "")
            intersection_genes = intersections_str.split(",") if intersections_str else []
            results.append({
                "description": row.get("pathway_id", ""),
                "name": row.get("pathway_id", ""),
                "native": row.get("pathway_id", ""),
                "parents": [],
                "term_size": int(row.get("term_size", 0)),
                "query_size": int(row.get("query_size", 0)),
                "p_value": float(row.get("p_adjusted", 1.0)),
                "source": "KEGG",
                "intersection_size": int(row.get("intersection_size", 0)),
                # Local KEGG uses only `significant` (p_adjusted < pval, same
                # semantics as g:Profiler); no highlighted flag
                "significant": float(row.get("p_adjusted", 1.0)) < pval,
                "namespace": "",
                "p_adjusted": float(row.get("p_adjusted", 1.0)),
                "enrichment_ratio": float(row.get("enrichment_ratio", 0)),
                "intersections": intersection_genes,
            })
        # Before output, resolve ko ids into KEGG pathway names to fill
        # description / name (native keeps the id).
        self._annotate_kegg_names(results)
        return results

    def _annotate_kegg_names(self, results):
        """Fill in the KEGG pathway names for description / name of local KEGG results in place.
        native (stable id used for matching/dedup) keeps the ko id; entries without a
        resolvable name fall back to the original id."""
        if not results:
            return
        ids = [r.get("native") or r.get("name") or "" for r in results]
        try:
            from go_enrich.kegg_names import fetch_kegg_pathway_names
            names = fetch_kegg_pathway_names(ids, enabled=self.fetch_kegg_names)
        except Exception as e:
            print(f"⚠️  [Enrich] Failed to resolve KEGG pathway names, falling back to ko ids: {e}")
            names = {}
        for r in results:
            nm = names.get(r.get("native") or "")
            if nm:
                r["description"] = nm
                r["name"] = nm

    def _get_kegg_enrichment_gprofiler(self, gene, specie, pval=0.05, highlight=True, all_results=False):
        """KEGG enrichment analysis (via the g:Profiler online API)."""
        url = "https://biit.cs.ut.ee/gprofiler/api/gost/profile/"
        headers = {"Content-Type": "application/json"}
        payload = {
            "organism": specie,
            "query": gene,
            "sources": ["KEGG"],
            "user_threshold": pval,
            'significance_threshold_method': "fdr",
            "ordered": False,
            'no_evidences': False,
            'no_iea': False,
            "domain_scope": "annotated",
            "highlight": highlight,
            "all_results": all_results,
            "numeric_ns": "ENTREZGENE_ACC",
        }
        response = requests.post(url, headers=headers, data=json.dumps(payload))
        if response.status_code != 200:
            print(f"⚠️  [Enrich] g:Profiler KEGG request failed (organism={specie}): {response.text.strip()}")
            print(f"⚠️  [Enrich] KEGG enrichment analysis will be skipped")
            return []
        return response.json().get("result", [])

    def get_term_genes(self, term):
        # Local enrichment directly returns gene ID lists; no index mapping needed
        intersections = term.get("intersections", [])
        if intersections and isinstance(intersections[0], str):
            # New format: intersections is already a list of gene IDs
            return [g for g in intersections if g]
        # Compatibility with the old g:Profiler format: intersections is a list of
        # positional indices (ints); use the index values (not the enumeration
        # subscripts) to fetch the corresponding genes from self.genes
        new_genes = []
        for idx in intersections:
            if isinstance(idx, int) and idx < len(self.genes):
                new_genes.append(self.genes[idx])
        return new_genes
    
    def split_by_significance(self, enrich_results, type=None):
        current_type = type if type else self.type
        significant = []
        non_significant = []
        if current_type == "GO":
            for term in enrich_results:
                if term.get("significant", True):
                    significant.append(term)
                else:
                    non_significant.append(term)
            return significant, non_significant
        elif current_type == "KEGG":
            for term in enrich_results:
                if term.get("significant", True):
                    significant.append(term)
                else:
                    non_significant.append(term)
            return significant, non_significant
    
    def caculate_term_genes(self, term_list):
        # get gene set and calculate gene count
        gene_lists = [x.get("genes", []) for x in term_list]
        gene_count = [len(x) for x in gene_lists]
        unique_genes = list(set(gene for sublist in gene_lists for gene in sublist))
        return unique_genes, gene_count

    def process(self, highlight=True, all_results=False, enrich_type=None):
        current_type = enrich_type if enrich_type else self.type
        pval = getattr(self, "pval_threshold", 0.05)
        if current_type == "GO":
            results = self.get_go_enrichment(gene=self.genes, specie=self.species, pval=pval, highlight=highlight, all_results=all_results)
        elif current_type == "KEGG":
            results = self.get_kegg_enrichment(gene=self.genes, specie=self.species, pval=pval, highlight=highlight, all_results=all_results)
        else:
            raise ValueError("type must be GO or KEGG")
        
        # p_value keeps the original enrichment p-value; p_adjusted keeps the
        # multiple-testing corrected value. The significant/non-significant and
        # highlighted filtering still relies on p_adjusted.
        keys_to_keep = {"description", "name", "native", "parents", "term_size",
                        "p_value", "p_adjusted",
                        "source", "intersection_size", "genes", "significant", "highlighted"}
        filtered = []
        for item in results:
            item["genes"] = self.get_term_genes(item)
            filtered.append({k: v for k, v in item.items() if k in keys_to_keep})
            
        return filtered
    
    def _encoder(self):
        """Lazily build and cache the shared MedCPT encoder (see medcpt.py)."""
        if self._medcpt is None:
            from .medcpt import MedCPTEncoder
            self._medcpt = MedCPTEncoder(
                self.medcpt_path,
                batch_size=getattr(self, "medcpt_batch_size", 64),
            )
        return self._medcpt

    def _ensure_medcpt(self):
        # Eagerly load the model via the shared encoder — preserves the former
        # load-on-demand semantics relied on by calculate_similarity_with_medcpt
        # and the rescue path (incl. enrich_driver's external call).
        self._encoder()._load()

    def _encode_medcpt(self, terms):
        return self._encoder().encode(list(terms))

    def calculate_similarity_with_medcpt(self, sig_terms, nosig_terms):
        if not sig_terms or not nosig_terms:
            return np.array([])
        self._ensure_medcpt()
        embeddings1 = self._encode_medcpt(sig_terms)
        embeddings2 = self._encode_medcpt(nosig_terms)
        return torch.mm(embeddings1, embeddings2.t()).cpu().numpy()

    def rescue_nonsignificant_terms(
        self,
        go_high,
        go_sig,
        go_nosig,
        kegg_sig,
        kegg_nosig,
        go_obo_path=None,
        kegg_text_csv=None,
        go_sim_cut=0.70,
        kegg_cos_cut=0.844,
        kappa_cut=0.35,
        min_hits=3,
        min_shared=3,
    ):
        """v5 two-step cascade rescue (semantic gate + kappa gene gate).

        See ``rescue_design_v5.md``. ``self.genes`` is the DEG list ``G`` (the
        kappa universe). KEGG MedCPT embeddings reuse the model already loaded
        on this instance; GO Wang similarity needs the OBO ontology.
        """
        from pathlib import Path

        from .rescue import (
            GOOntology,
            load_kegg_text_map,
            run_go_rescue,
            run_kegg_rescue,
        )

        # This file lives in main/agents/BioTheme_Agent/1_Enrich/; parents[3] is main/
        # (the vocabulary lives in main/go_graph/; parents[2] points to main/agents/
        #  which is an invalid internal default, usually overridden at runtime by the
        #  driver's go_obo_path)
        main_dir = Path(__file__).resolve().parents[3]
        obo_path = go_obo_path or (main_dir / "go_graph" / "go-basic.obo")
        try:
            ontology = GOOntology.from_obo(obo_path)
        except (OSError, ValueError):
            ontology = None

        kegg_text_csv = kegg_text_csv or (main_dir / "go_graph" / "kegg-filter" / "kegg_ath.csv")
        try:
            kegg_text_map = load_kegg_text_map(kegg_text_csv)
        except (OSError, UnicodeError, csv.Error, ValueError):
            kegg_text_map = {}

        # Reuse the instance's MedCPT model (avoid loading a second copy).
        try:
            self._ensure_medcpt()
            encode_fn = lambda texts: self._encode_medcpt(list(texts)).cpu().numpy()
        except Exception:
            encode_fn = None

        deg_list = getattr(self, "genes", [])
        sig_terms = list(go_high) + [t for t in go_sig if t not in go_high]
        return {
            "go": run_go_rescue(
                sig_terms,
                go_nosig,
                ontology,
                deg_list=deg_list,
                go_sim_cut=go_sim_cut,
                kappa_cut=kappa_cut,
                min_hits=min_hits,
                min_shared=min_shared,
                obo_path=obo_path,   # fallback: rebuild from the path if the ontology object is invalid
            ),
            "kegg": run_kegg_rescue(
                kegg_sig,
                kegg_nosig,
                deg_list=deg_list,
                kegg_text_map=kegg_text_map,
                encode_fn=encode_fn,
                cos_cut=kegg_cos_cut,
                kappa_cut=kappa_cut,
                min_hits=min_hits,
                min_shared=min_shared,
            ),
        }

    def _collect_go_terms(self):
        """Collect full GO results and driver terms with one local calculation.

        Terms tied on adjusted p-value may have a different relative order than
        the former significant-only call because the local backend sorts after
        filtering. Term values and membership are unchanged.
        """
        if self.use_local_go_db:
            res_go = self.process(highlight=True, all_results=True)
            high_terms = [term for term in res_go if term.get("highlighted")]
            return res_go, high_terms

        res_go_high = self.process(highlight=True, all_results=False)
        res_go = self.process(highlight=False, all_results=True)
        high_terms = [term for term in res_go_high if term.get("highlighted")]
        return res_go, high_terms

    def get_enrich_res(self):
    
        # --- GO Enrichment ---
        res_go, high_terms = self._collect_go_terms()
        res_go_split = [
            {key: value for key, value in term.items() if key != "highlighted"}
            for term in res_go
        ]
        go_sig_terms, go_nonsig_terms = self.split_by_significance(res_go_split)

        # GO enrichment rate now uses genes covered by sig terms (previously highlighted terms)
        go_genes, _ = self.caculate_term_genes(go_sig_terms)

        gene_count = len(self.genes) if self.genes else 1
        go_enrichment_rate = len(go_genes) / gene_count

        # --- KEGG Enrichment ---
        res_kegg = self.process(enrich_type="KEGG", highlight=False, all_results=True)
        kegg_sig_terms, kegg_nonsig_terms = self.split_by_significance(res_kegg, type="KEGG")
        kegg_genes, _ = self.caculate_term_genes(kegg_sig_terms)
        kegg_enrichment_rate = len(kegg_genes) / gene_count

        # --- Combined Enrichment ---
        over_genes = list(set(go_genes + kegg_genes))
        over_enrichment_rate = len(over_genes) / gene_count

        df_rate = pd.DataFrame({
            "Enrichment Rate": [go_enrichment_rate, kegg_enrichment_rate, over_enrichment_rate],
            "Term Type": ["GO", "KEGG", "Combined"]
        })
        return df_rate, high_terms, go_sig_terms, go_nonsig_terms, kegg_sig_terms, kegg_nonsig_terms
    

