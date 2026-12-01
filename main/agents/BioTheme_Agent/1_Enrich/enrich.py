"""GO/KEGG enrichment agent."""

import csv
import json
import os
import requests
import pandas as pd
import numpy as np
import torch

# 导入本地 GO 富集分析
from go_enrich.local_go_enrich import local_go_enrichment, get_gene_go_csv
# 导入 g:Profiler 在线 API GO 富集分析
from go_enrich.gproflier import get_go_enrichment as gprofiler_go_enrichment
# 导入本地 KEGG 富集分析
from go_enrich.local_kegg_enrich import local_kegg_enrichment

# GO namespace -> source 简码（与 g:Profiler 的 BP/MF/CC 子本体口径一致）。
# 本地富集结果按每个 term 的 namespace 分别标注 source，而非统一的 "GO"；
# 极少数 namespace 仍为空（既不在图中也不是 alt_id）时兜底为 "GO"。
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
        # 多重检验校正方法（g:Profiler 命名）：默认 fdr（BH），可选 g_SCS(本地→BH 近似) / bonferroni
        self.significance_threshold_method = significance_threshold_method
        self.pval_threshold = float(pval_threshold)
        # KEGG 后端由 use_local_kegg_db 显式决定（stage1 已与 use_local_go_db 对齐传入；
        # 在线模式两者都为 False → GO 与 KEGG 均走 g:Profiler 在线）
        self.use_local_kegg_db = bool(use_local_kegg_db)
        self.kegg_pathway_csv = kegg_pathway_csv
        # 本地 KEGG 结果输出前，是否用 rest.kegg.jp 把 ko id 解析为通路名（失败回退为 id）
        self.fetch_kegg_names = bool(fetch_kegg_names)

        # 本地富集分析路径参数
        # 优先级：gene_go_csv 显式指定 > species_id 自动解析
        self.species_id = species_id
        if gene_go_csv:
            self.gene_go_csv = gene_go_csv
        elif species_id:
            try:
                self.gene_go_csv = get_gene_go_csv(species_id)
            except FileNotFoundError:
                # 旧 go_database 缺该物种文件时，退化为 None（交由 g:Profiler 或 gokegg 适配输出处理）
                self.gene_go_csv = None
        else:
            self.gene_go_csv = None
        self.gene_id_csv = gene_id_csv  # 默认 None

        # Shared MedCPT encoder (built lazily by _encoder(); see medcpt.py).
        self._medcpt = None

    def get_go_enrichment(self, gene, specie, pval=0.05, highlight=True, all_results=False):
        """
        GO 富集分析：根据 use_local_go_db 参数选择本地数据库或 g:Profiler 在线 API。
        
        Args:
            gene: 基因列表
            specie: 物种名称 (用于 g:Profiler API)
            pval: p 值阈值
            highlight: 是否高亮显著 term
            all_results: 是否返回所有结果（含不显著的）
        
        Returns:
            list: GO 富集分析结果列表
        """
        if self.use_local_go_db:
            if not self.gene_go_csv:
                raise FileNotFoundError("Local GO annotation CSV is required")
            return self._get_go_enrichment_local(gene, pval, highlight, all_results)
        else:
            return self._get_go_enrichment_gprofiler(gene, specie, pval, highlight, all_results)

    def _get_go_enrichment_local(self, gene, pval=0.05, highlight=True, all_results=False):
        """
        使用本地数据库进行 GO 富集分析。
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

        # 将 DataFrame 转换为与 g:Profiler API 兼容的字典列表格式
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
        使用 g:Profiler 在线 API 进行 GO 富集分析。
        """
        results_raw = gprofiler_go_enrichment(
            gene=gene, specie=specie, pval=pval,
            highlight=highlight, all_results=all_results
        )

        # g:Profiler 返回的结果可能已经是字典列表格式，直接返回
        # 但需要确保每个 term 包含 "genes" 字段兼容后续处理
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
        """KEGG 富集分析：根据 use_local_kegg_db 选择本地或 g:Profiler 在线 API。"""
        if self.use_local_kegg_db:
            if not self.kegg_pathway_csv:
                raise FileNotFoundError("Local KEGG annotation CSV is required")
            return self._get_kegg_enrichment_local(gene, pval, all_results)
        return self._get_kegg_enrichment_gprofiler(gene, specie, pval, highlight, all_results)

    def _get_kegg_enrichment_local(self, gene, pval=0.05, all_results=False):
        """使用本地数据库进行 KEGG 富集分析。"""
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
                # 本地 KEGG 只用 significant（p_adjusted < pval，与 g:Profiler 同语义），无 highlighted
                "significant": float(row.get("p_adjusted", 1.0)) < pval,
                "namespace": "",
                "p_adjusted": float(row.get("p_adjusted", 1.0)),
                "enrichment_ratio": float(row.get("enrichment_ratio", 0)),
                "intersections": intersection_genes,
            })
        # 输出前把 ko id 解析为 KEGG 通路名，填充 description / name（native 保持 id）。
        self._annotate_kegg_names(results)
        return results

    def _annotate_kegg_names(self, results):
        """就地给本地 KEGG 结果的 description / name 填上 KEGG 通路名。
        native（稳定 id，用于匹配/去重）保持 ko id 不变；拿不到 name 的回退为原 id。"""
        if not results:
            return
        ids = [r.get("native") or r.get("name") or "" for r in results]
        try:
            from go_enrich.kegg_names import fetch_kegg_pathway_names
            names = fetch_kegg_pathway_names(ids, enabled=self.fetch_kegg_names)
        except Exception as e:
            print(f"⚠️  [Enrich] KEGG 通路名解析失败，回退为 ko id: {e}")
            names = {}
        for r in results:
            nm = names.get(r.get("native") or "")
            if nm:
                r["description"] = nm
                r["name"] = nm

    def _get_kegg_enrichment_gprofiler(self, gene, specie, pval=0.05, highlight=True, all_results=False):
        """KEGG 富集分析（通过 g:Profiler 在线 API）。"""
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
            print(f"⚠️  [Enrich] g:Profiler KEGG 请求失败 (organism={specie}): {response.text.strip()}")
            print(f"⚠️  [Enrich] KEGG 富集分析将被跳过")
            return []
        return response.json().get("result", [])

    def get_term_genes(self, term):
        # 本地富集分析直接返回基因 ID 列表，无需再通过索引映射
        intersections = term.get("intersections", [])
        if intersections and isinstance(intersections[0], str):
            # 新格式：intersections 已经是基因 ID 列表
            return [g for g in intersections if g]
        # 兼容旧 g:Profiler 格式：intersections 是位置索引列表（整数），
        # 用索引值（而非枚举下标）从 self.genes 取对应基因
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
        
        # p_value 保留原始富集 p 值；p_adjusted 保留多重检验校正值。
        # 显著/不显著与 highlighted 的筛选仍基于 p_adjusted。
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

        # 本文件位于 main/agents/BioTheme_Agent/1_Enrich/, parents[3] 才是 main/
        # (词库在 main/go_graph/; parents[2] 指向 main/agents/ 是无效内部默认,
        #  运行期通常被 driver 的 go_obo_path 覆盖)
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
                obo_path=obo_path,   # 兜底: ontology 对象无效时可由路径重建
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

        # GO enrichment 比率改用 sig term 覆盖的基因 (原为 highlighted term)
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
    

