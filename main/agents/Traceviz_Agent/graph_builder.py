# -*- coding: utf-8 -*-
"""graph_builder.py — build the provenance network (nodes / edges / info payloads).

Graph shape (展示层合并后):
  n nodes = gene + 2 component (Score + PPI degree) per gene + theme + GO/KEGG agg
  edges   = 2 score_component + gene_theme + theme_terms
  (+ LLM 阶段后 attach_card_nodes 为带解释的基因补挂 lit/mech 卡片节点与 card_link 边)

新连线设计 (用户指定, 2026-10 更新):
  gene -> Score(绿三角) / PPI degree(黄菱形); Score -> theme(#E77BA3 正方形);
  theme -> GO/KEGG(绿正方形, 单节点合并); mech(红三角) -> gene, mech -> lit(灰正方形),
  lit -> gene。此外 Mechanism_Agent top-N 基因互作边 (gene<->gene) 重新上画布:
  证据边实线 (携带 relation/tier/evidence_types), rank_boost 引导边虚线浅灰
  (零证据, 仅维持 top 基因中心性, 不作机制归因)。

Node id scheme:
  gene:<GENE>                comp:<GENE>:score | comp:<GENE>:ppi
  theme:<M01>                gokegg:<M01>（GO + KEGG 合并节点）
  lit:<GENE> (文献卡片)      mech:<GENE> (机制卡片)
 = 'Phenotype relevance' 与 'Theme evidence' 合并为单个 Score 节点：
   每个基因只连 2 个点（Score + PPI support）；两分量在 Score 节点内部并列展示。

GO aggregate term lists come from Thememiner.json term_ids ONLY (GO-only, 104 total);
01_term_table rows in M06/M09 that are ko:* belong to the KEGG side, never GO.

排序感知同步 (2026-10, 与 Mechanism_Agent/GenePrioritizer_Agent 更新对齐):
  - 基因排名统一用 RRA 排名 (stage2_final_ranking.csv, payload.rank == rra_rank),
    已删除「各打分相加后排序」(final_score) 的名次来源; RRA 未覆盖的基因按
    genes_order 顺序垫底仅作回退。genes_order 亦按 rra_rank 排序——Top-N 视图
    与 Mechanism 的 top-N 锚定基因一致; 无 RRA 数据时才回退 final_score 序。
  - 基因 payload 携带 rank/rra_rank / display_id / mech(度数, hub, module)。
  - 机制网络数据加载 (伙伴计分/度数), 且 top-N 基因互作边 (gene<->gene)
    绘制上画布: 证据边实线, rank_boost 引导边虚线浅灰 (零证据)。
"""
from __future__ import annotations

import re
from collections import Counter
from datetime import datetime, timezone

import provenance as prov
from data_loading import to_float

CATEGORIES = [
    {"name": "Gene"},
    {"name": "Evidence score"},
    {"name": "PPI degree"},
    {"name": "Theme"},
    {"name": "GO/KEGG terms"},
    {"name": "Literature"},
    {"name": "Mechanism"},
]
CAT_GENE, CAT_SCORE, CAT_PPI, CAT_THEME, CAT_GOKEGG, CAT_LIT, CAT_MECH = range(7)

NODE_SIZE = 22  # uniform size for every node shape (user requirement)

# 新排序算法（同步自 GenePrioritizer_Agent, SCORE_VERSION=deterministic-medcpt-
# twofactor-v3）：双因子融合 final = 0.50×gene_relevance + 0.50×theme_evidence，
# 排序键 (-final_score, -gene_relevance, -theme_evidence, gene_id)；PPI 已抽离到
# Gene_PPI_net，不再参与评分（数据集 fusion_weights 仍含 ppi_support 时按数据展示）。
# 公式全部逐字取自 GenePrioritizer_Agent/2_Gene_evidence/evidence_score.py 与
# 1_Gene_PPI/build_ppi_features.py（本可视化须与产分代码完全一致）：
#   gene_relevance  = mean(view_similarities) × evidence_coefficient
#   theme_weight    = 0.70 × semantic_similarity + 0.30 × mean_mapping_confidence
#   theme_evidence  = 0.70 × max(confidence_i × theme_weight_i) + 0.30 × mean(…)
#   final_score     = w_rel×gene_relevance + w_evi×theme_evidence  （权重见 fusion_weights）
#   ppi_core_score  = percentile_rank_T(weighted_degree(g,T))；weighted_degree=Σ score(g,h)
#   ppi_support     = max_T(ppi_core_score(g,T))
# 展示层把 gene_relevance 与 theme_evidence 合并为「Score」节点（基因只连 2 个点：
# Score + PPI support）；两个分量在 Score 节点内分别列出。
REL_FORMULA = "gene_relevance = mean(view_similarities) × evidence_coefficient"
TW_FORMULA = "theme_weight = 0.70 × semantic_similarity + 0.30 × mean_mapping_confidence"
EVI_FORMULA = "theme_evidence = 0.70 × max(confidence_i × theme_weight_i) + 0.30 × mean(…)"
FINAL_FORMULA = "final_score = w_relevance × gene_relevance + w_theme_evidence × theme_evidence"
PPI_FORMULA = ("ppi_core_score(g,T) = percentile_rank_T(weighted_degree(g,T)); "
               "weighted_degree(g,T) = Σ_h score(g,h); ppi_support(g) = max_T(ppi_core_score(g,T))")
# 基因位次统一用 RRA 排名 (stage2_final_ranking.csv)；不再有「各打分相加后排序」
# 的 sort key（final_score 仍作为分值展示，但不决定基因排名）。


def _score_formula(fw: dict) -> str:
    """final 公式按数据集 params.fusion_weights 生成（缺省 = 双因子 0.5/0.5）。"""
    parts = []
    for k in ("gene_relevance", "theme_evidence", "ppi_support"):
        w = to_float(fw.get(k))
        if w is not None:
            parts.append(f"{w:g}×{k}")
    return "final = " + (" + ".join(parts) if parts else "0.5×gene_relevance + 0.5×theme_evidence")


def _norm(v, lo, hi):
    if hi is None or lo is None or hi <= lo:
        return 0.5
    v = min(max(v, lo), hi)
    return (v - lo) / (hi - lo)


def _gene_payload(gene: dict, rank: int, profiler_row: dict | None,
                  ppi_partners: dict, fusion_weights: dict, best_terms: dict,
                  rra: dict | None = None, mech: dict | None = None,
                  gene_meta: dict | None = None, rra_n_total: int = 0,
                  partners_panel: list | None = None,
                  literature: dict | None = None) -> dict:
    gid = gene["gene_id"]
    # slim theme list kept for the LLM gene prompt (panel no longer shows it)
    themes_slim = [{
        "theme_id": t.get("theme_id"),
        "theme_name": t.get("theme_name"),
        "confidence": to_float(t.get("confidence")),
        "mapping_source": t.get("mapping_source", ""),
    } for t in gene.get("themes", [])]
    rra = rra or {}
    # 基因位次统一用 RRA 排名：RRA 覆盖时取 rra_rank，未覆盖时回退为传入的
    # genes_order 顺序位次（rank 参数已由 build_graph 统一为 RRA 语义）。
    rra_rank = rra.get("rra_rank") or rank
    # ---- 基因悬浮窗 Overview 卡片（mockup 样式）的新增三块 ---------------------
    # rra: 三腿（Evidence / PPI network / Expression）逐腿位次 + used 标记。
    # used 判定：把各腿归一化位次 rank/n 升序取前 rra_best_k 个（Kolde RRA 的
    # 最小次序统计量），只有这些腿驱动了该基因的 RRA p 值，其余可用腿标
    # "not used"；in_network/has_de 为 0 的腿根本没参与该腿排名（"no data"）。
    rra_block = None
    if rra:
        legs_def = [
            ("evidence", "rank_evidence", "evidence_raw", True),
            ("network", "rank_network", "network_degree", rra.get("in_network")),
            ("expression", "rank_expression", "expression_raw", rra.get("has_de")),
        ]
        legs = [{
            "leg": leg, "rank": to_float(rra.get(rk)), "raw": to_float(rra.get(raw)),
            "available": bool(avail),
        } for leg, rk, raw, avail in legs_def]
        avail_norms = sorted(l["rank"] / rra_n_total for l in legs
                             if l["available"] and l["rank"] and rra_n_total)
        bk = rra.get("rra_best_k")
        thr = avail_norms[bk - 1] if bk and 0 < bk <= len(avail_norms) else None
        for l in legs:
            l["used"] = bool(
                thr is not None and l["available"] and l["rank"] and rra_n_total
                and (l["rank"] / rra_n_total) <= thr + 1e-12)
        rra_block = {
            "p": rra.get("rra_p"),
            "rho": rra.get("rra_rho"),
            "best_k": bk,
            "n_total": rra_n_total or None,
            "legs": legs,
        }
    # partners: 悬浮窗 PPI 行 top-4（机制网络真实证据边伙伴按逐对最优 ESMAraPPI
    # 分排序；无机制伙伴时回退全库 PPI top-4），display 用展示名映射。
    # literature: Mechanism_Agent 检索文献（v6：全部论文 + abstract，供 LLM 总结
    # Reported evidence；abstract 在渲染 HTML 前由 _strip_lit_abstracts 剥掉）。
    lit_slim = None
    if literature and (literature.get("papers") or literature.get("summary_text")):
        lit_slim = {
            "papers": literature.get("papers") or [],
            "summary": (literature.get("summary_text") or "")[:900],
        }
    return {
        "gene_id": gid,
        "rank": rra_rank,
        # 排序感知同步：RRA 排名（全管线统一优先级）+ 展示名（可为空）
        "rra_rank": rra_rank,
        # display_id: 用户映射表（top20_gene_symbols.csv）优先，回退 stage2 CSV 的显示名；
        # 用作基因节点标签与前端搜索/表格展示名（Top-N 基因 id 以 display_id 代替）。
        "display_id": (gene_meta or {}).get("display_id") or rra.get("display_id") or "",
        # symbol: 映射表提供的额外符号列（如 WRKY40 / NBS）
        "symbol": (gene_meta or {}).get("symbol") or "",
        "chromosome": (gene_meta or {}).get("chromosome") or "",
        "rra_p": rra.get("rra_p"),
        "mech": mech,   # {degree, hub_rank, module} | None（Mechanism 阶段未跑时）
        "go_count": gene.get("go_count"),
        "kegg_term_count": len((profiler_row or {}).get("kegg_pathway") or []),
        "unique_theme_count": gene.get("unique_theme_count"),
        "top_conf_theme_id": gene.get("top_conf_theme_id"),
        "top_conf_theme_name": gene.get("top_conf_theme_name"),
        "top_conf_theme_confidence": to_float(gene.get("top_conf_theme_confidence")),
        "final_score": to_float(gene.get("final_score")),
        "relevance_score": to_float(gene.get("relevance_score")),
        "theme_evidence_score": to_float(gene.get("theme_evidence_score")),
        "ppi_support": to_float(gene.get("ppi_support")),
        "fusion_weights": fusion_weights,
        "view_similarities": {k: to_float(v) for k, v in (gene.get("view_similarities") or {}).items()},
        "themes_slim": themes_slim,
        "ppi_slim": {
            "best_theme_id": gene.get("ppi_best_theme_id"),
            "core_score": to_float(gene.get("ppi_core_score_in_best_theme")),
            "weighted_degree": to_float(gene.get("ppi_weighted_degree_in_best_theme")),
        },
        # Gene evidence panel (family/domains/location + most-significant GO/KEGG) + LLM input (function)
        "profiler": {
            "family": (profiler_row or {}).get("family", []),
            "domains": (profiler_row or {}).get("domains", []),
            "subcellular_location": (profiler_row or {}).get("subcellular_location", []),
            "kegg_pathway": (profiler_row or {}).get("kegg_pathway", []),
        },
        # most-significant enriched GO / KEGG term containing this gene (None if not covered)
        "go_best": (best_terms.get(gid) or {}).get("go"),
        "kegg_best": (best_terms.get(gid) or {}).get("kegg"),
        "function": gene.get("function", ""),
        # 基因悬浮窗 Overview 卡片（mockup 样式）：RRA 三腿块 / PPI 伙伴 top-4 / 检索文献
        "rra": rra_block,
        "partners": partners_panel or [],
        "literature": lit_slim,
        "llm": None,  # filled by llm_explain.run_llm_stage
    }


def _conf_level(v) -> str:
    """置信度分档（展示标签，不改变任何数值）。"""
    v = to_float(v)
    if v is None:
        return "—"
    if v >= 0.7:
        return "high"
    if v >= 0.4:
        return "medium"
    return "low"


def _format_rows(gene: dict, theme_weights: dict) -> list[dict]:
    """theme_evidence 的计算数据记录（每主题一行）：confidence、theme_weight、
    theme_confidence_score = confidence × theme_weight，并标注 max 行。"""
    rows = []
    for t in gene.get("themes", []):
        conf = to_float(t.get("confidence")) or 0.0
        tw = to_float(theme_weights.get(t.get("theme_id"))) or 0.0
        rows.append({
            "theme_id": t.get("theme_id"),
            "theme_name": t.get("theme_name"),
            "confidence": conf,
            "theme_weight": tw,
            # 每主题置信贡献（与 GenePrioritizer 新算法同名同值）
            "theme_confidence_score": round(conf * tw, 6),
            "is_max": False,
        })
    if rows:
        imax = max(range(len(rows)), key=lambda i: rows[i]["theme_confidence_score"])
        rows[imax]["is_max"] = True
    return rows


def _analysis_result(rel, evi, final, w_rel, w_evi, rows) -> dict:
    """Score 节点的分析结果：分量贡献、主导项、主题数、置信分布。"""
    contrib_rel = round((w_rel or 0.0) * (rel or 0.0), 6)
    contrib_evi = round((w_evi or 0.0) * (evi or 0.0), 6)
    total = contrib_rel + contrib_evi
    if total > 0:
        dominant = "gene_relevance" if contrib_rel >= contrib_evi else "theme_evidence"
    else:
        dominant = "—"
    confs = [r["confidence"] for r in rows]
    return {
        "gene_relevance": {"score": to_float(rel), "weight": w_rel, "contribution": contrib_rel},
        "theme_evidence": {"score": to_float(evi), "weight": w_evi, "contribution": contrib_evi},
        "final_score": to_float(final),
        "final_from_parts": round(total, 6),
        "dominant": dominant,
        "n_themes": len(rows),
        "confidence": {
            "min": round(min(confs), 4) if confs else None,
            "max": round(max(confs), 4) if confs else None,
            "mean": round(sum(confs) / len(confs), 4) if confs else None,
            "level": _conf_level(sum(confs) / len(confs) if confs else None),
        },
    }


def _score_payload(gene: dict, theme_weights: dict, fusion_weights: dict) -> dict:
    """合并节点 payload：完整公式 + 数据记录 + 分析结果（gene_relevance 与
    theme_evidence 两个分量都给出各自的公式/数值/记录）。"""
    rel = to_float(gene.get("relevance_score"))
    evi = to_float(gene.get("theme_evidence_score"))
    final = to_float(gene.get("final_score"))
    w_rel = to_float(fusion_weights.get("gene_relevance"), 0.5)
    w_evi = to_float(fusion_weights.get("theme_evidence"), 0.5)
    views = {k: to_float(v) for k, v in (gene.get("view_similarities") or {}).items()}
    rows = _format_rows(gene, theme_weights)
    coef = to_float(gene.get("evidence_coefficient"))
    mean_sim = round(sum(v for v in views.values() if v is not None) / len(views), 6) if views else 0.0
    return {
        "gene_id": gene["gene_id"],
        "score": evi,                       # 节点值 = theme_evidence（分量之一，保留旧语义）
        "formula": EVI_FORMULA,
        "formulas": {
            "final": FINAL_FORMULA,
            "gene_relevance": REL_FORMULA,
            "theme_weight": TW_FORMULA,
            "theme_evidence": EVI_FORMULA,
        },
        "fusion_weights": {"gene_relevance": w_rel, "theme_evidence": w_evi},
        # 数据记录
        "gene_relevance": {
            "score": rel,
            "evidence_coefficient": coef,
            "evidence_category": gene.get("evidence_category"),
            "view_similarities": views,
            "mean_similarity": mean_sim,
        },
        "terms": rows,                      # theme_evidence 的逐主题数据记录（保留键名）
        # 分析结果
        "analysis": _analysis_result(rel, evi, final, w_rel, w_evi, rows),
    }


def _ppi_payload(gene: dict, ppi_partners: dict, rra: dict | None = None) -> dict:
    """PPI degree 节点 payload：Degree of <gene> = RRA network 腿连接度打分
    （stage2_final_ranking.csv 的 network_degree），外加迷你 PPI 网络伙伴（top-8）。"""
    gid = gene["gene_id"]
    degree = to_float((rra or {}).get("network_degree"))
    return {
        "gene_id": gid,
        # PPI degree = RRA 排序 network 腿的原始连接度（用户指定的「连接度打分」）
        "degree": degree,
        "degree_source": "rra_ranking.network_degree" if degree is not None else "unavailable",
        # ppi_support（STRING/ESMAraPPI 分数）保留作回退展示（无 RRA 数据的旧数据集）
        "score": to_float(gene.get("ppi_support")),
        # 迷你 PPI 网络：以该基因为中心，其余伙伴仅画节点（不显示标签）
        "partners": ppi_partners.get(gid, []),
    }


def _go_terms_payload(theme: dict, go_stats: dict, term_table: dict) -> dict:
    terms = []
    for tid in theme["term_ids"]:  # Thememiner.json order; GO-only authority
        st = go_stats.get(tid, {})
        tt = term_table.get(tid, {})
        terms.append({
            "term_id": tid,
            "name": st.get("name") or tt.get("description") or tid,
            "description": st.get("description", tt.get("description", "")),
            "source": st.get("source") or tt.get("source") or "",
            "p_value": to_float(st.get("p_value", tt.get("p_value"))),
            "p_adjusted": to_float(st.get("p_adjusted", tt.get("p_adjusted"))),
            "term_size": to_float(st.get("term_size", tt.get("term_size"))),
            "intersection_size": to_float(st.get("intersection_size")),
            "significant": st.get("significant", tt.get("significant")),
            "n_gene": tt.get("n_gene"),
            "rescued": tt.get("rescued"),
            "genes": tt.get("genes", []),
        })
    return {"count": len(terms), "terms": terms}


def _kegg_terms_payload(theme: dict, kegg_stats: dict) -> dict:
    members = set(theme["member_gene_ids"])
    rows: dict[str, dict] = {}

    def _row(native: str, anchor: bool) -> dict:
        st = kegg_stats.get(native, {})
        hit = [g for g in st.get("genes", []) if g in members]
        return {
            "term_id": native,
            "name": st.get("name") or native,
            "description": st.get("description", ""),
            "p_value": to_float(st.get("p_value")),
            "p_adjusted": to_float(st.get("p_adjusted")),
            "term_size": to_float(st.get("term_size")),
            "intersection_size": to_float(st.get("intersection_size")),
            "significant": st.get("significant"),
            "n_gene_in_theme": len(hit),
            "hit_genes": hit[:50],
            "anchor": anchor,
        }

    for native in theme["kegg_pathways"]:  # thememiner anchors
        rows[native] = _row(native, anchor=True)
    for native, st in kegg_stats.items():  # enrichment-derived overlap
        hit = [g for g in st.get("genes", []) if g in members]
        if not hit:
            continue
        if native in rows:
            rows[native]["n_gene_in_theme"] = len(hit)
            rows[native]["hit_genes"] = hit[:50]
        else:
            rows[native] = _row(native, anchor=False)
    ordered = sorted(rows.values(), key=lambda r: (not r["anchor"], -r["n_gene_in_theme"], r["p_value"] or 1.0))
    return {"count": len(ordered), "terms": ordered}


def _gokegg_payload(theme: dict, go_stats: dict, term_table: dict, kegg_stats: dict) -> dict:
    """GO/KEGG 合并节点 payload（单节点承载原 go:/kegg: 两个节点的全部内容）。"""
    return {
        "theme_id": theme["theme_id"],
        "theme_name": theme["name_en"],
        "go": _go_terms_payload(theme, go_stats, term_table),
        "kegg": _kegg_terms_payload(theme, kegg_stats),
    }


def _theme_payload(theme: dict, genes_by_id: dict, mapping: dict,
                   gene_meta: dict | None = None) -> dict:
    gm = gene_meta or {}
    members = []
    for gid in theme["member_gene_ids"]:
        g = genes_by_id.get(gid)
        members.append({
            "gene_id": gid,
            # display_id 供主题成员表展示；未映射时回退 gene_id
            "display_id": (gm.get(gid) or {}).get("display_id") or gid,
            "rank": (g or {}).get("_rank"),
            "final_score": to_float((g or {}).get("final_score")),
            "confidence": to_float(mapping.get((gid, theme["theme_id"]), {}).get("confidence")),
            "in_ranking": g is not None,
        })
    members.sort(key=lambda m: (m["rank"] is None, m["rank"] or 0))
    return {
        "theme_id": theme["theme_id"],
        "name_en": theme["name_en"],
        # name_zh (Chinese label) intentionally NOT embedded: the HTML must be
        # English-only and the front-end never displays it.
        "weight": theme["weight"],
        "gene_count": theme["gene_count_scores"] or len(theme["member_gene_ids"]),
        "coherent": theme["coherent"],
        "n_core": theme["n_core"],
        "rationale": theme["rationale"],  # thememiner 原始依据
        "member_genes": members,
        "llm": None,  # filled by llm_explain.run_llm_stage
    }


def build_graph(data: dict) -> dict:
    ranking = data["ranking"]
    fusion_weights = data["fusion_weights"]
    # 双因子缺省 0.5/0.5（与 deterministic-medcpt-twofactor-v3 一致）
    w_rel = to_float(fusion_weights.get("gene_relevance"), 0.5)
    w_evi = to_float(fusion_weights.get("theme_evidence"), 0.5)
    # PPI 腿缺省权重 0.0：fusion_weights 无 ppi_support 即表示该次 ranking 运行
    # 未融合 PPI（如 out/bnapus），不得虚构 0.2 —— PPI 分数仍展示（回填自
    # ppi_gene_features.json），但如实标注其未参与 final_score。
    w_ppi = to_float(fusion_weights.get("ppi_support"), 0.0)

    genes_by_id = data["genes_by_id"]
    # 展示名/符号映射表（用户提供, 见 data_loading.load_gene_symbol_map）
    gene_meta_by_gene = data.get("gene_meta") or {}

    def _gene_display(gid: str) -> str:
        """基因展示名：映射表 display_id 优先，回退 gene_id。"""
        return (gene_meta_by_gene.get(gid) or {}).get("display_id") or gid

    # --- 排序感知同步：RRA 作为唯一位次来源 ------------------------------------
    # 基因排名统一使用 RRA 排名 (stage2_final_ranking.csv, 1 = 最高), 与其他
    # agent (Mechanism/GenePrioritizer) 的基因优先级一致。这里不再保留
    # 「各打分相加后排序」(final_score) 的名次逻辑: 位次只来自 RRA。
    # genes_order 决定 Top-N 视图取哪些基因（以及基因环的排布顺序）: RRA 排名
    # 可用时按 rra_rank 升序（与 Mechanism_Agent 的 top-N 锚定集合一致），
    # RRA 未覆盖的基因按 final_score 名次垫底（仅作回退，不改其位次语义）。
    rra_by_gene: dict = data.get("rra_by_gene") or {}
    score_order = {g["gene_id"]: i for i, g in enumerate(ranking)}
    genes_order = sorted(
        score_order,
        key=lambda g: (rra_by_gene.get(g, {}).get("rra_rank") or len(ranking) + 1,
                       score_order[g]),
    ) if rra_by_gene else list(score_order)
    # rank_of: 统一基因位次（RRA 排名; 未被 RRA 覆盖者按 genes_order 顺序垫底）。
    rank_of: dict[str, int] = {
        gid: (rra_by_gene.get(gid, {}).get("rra_rank") or (i + 1))
        for i, gid in enumerate(genes_order)
    }
    for g in ranking:
        g["_rank"] = rank_of.get(g["gene_id"], len(ranking) + 1)  # internal, stripped before embedding

    themes = data["themes"]

    # --- 排序感知同步：Mechanism_Agent 网络索引 --------------------------------
    mech_data: dict = data.get("mechanism") or {}
    mech_available = bool(mech_data.get("available"))
    mech_edges: list[dict] = []
    mech_degree: dict[str, int] = {}
    mech_partners: dict[str, list[dict]] = {}
    mech_skipped = 0
    if mech_available:
        hub_rank = {h.get("gene_id"): i + 1 for i, h in enumerate(mech_data.get("hubs") or [])}
        module_of: dict[str, str] = {}
        for m in mech_data.get("modules") or []:
            for g in m.get("genes") or []:
                module_of[g] = m.get("module_id") or ""
        mech_module = module_of
        for e in mech_data.get("edges") or []:
            s, t = e["source"], e["target"]
            if s not in genes_by_id or t not in genes_by_id:
                mech_skipped += 1     # 端点基因不在 ranking（如扩展的低分基因）
                continue
            mech_edges.append(e)
            mech_degree[s] = mech_degree.get(s, 0) + 1
            mech_degree[t] = mech_degree.get(t, 0) + 1
            mech_partners.setdefault(s, []).append({"gene": t, **{k: e[k] for k in ("relation", "tier", "evidence_types", "rank_boost")}})
            mech_partners.setdefault(t, []).append({"gene": s, **{k: e[k] for k in ("relation", "tier", "evidence_types", "rank_boost")}})
    else:
        hub_rank, mech_module = {}, {}
    # 机制网络数据加载（伙伴计分/度数），top-N 基因互作边在下方绘制上画布；
    # 此处统计加载量供 rank_aware 快照与构建期自检核对。
    mech_rank_boost_loaded = sum(1 for e in mech_edges if e.get("rank_boost"))

    # --- 基因悬浮窗 PPI 行伙伴表（mockup 样式）---------------------------------
    # 规则：机制网络「真实证据边」伙伴（rank_boost 引导边除外）按逐对最优
    # ESMAraPPI 分（跨主题最大值）降序；同一染色体只保留得分最高的一个
    # （甘蓝型油菜 AACC 多倍体，按染色体去重让每条目提供独立的基因组背景，
    # 与 mockup 的选取一致），再取 top-4；不在机制网络或无可分伙伴时回退
    # 全库 PPI top-4。分数仅来自 all_themes_ppi_edges，不虚构。
    pair_best: dict[str, float] = data.get("ppi_pair_best") or {}
    ppi_partners_all: dict = data.get("ppi_partners") or {}
    lit_by_gene: dict = data.get("literature_by_gene") or {}
    rra_n_total: int = data.get("rra_n_total") or 0

    def _chrom_key(display: str, gene_id: str) -> str:
        """展示名染色体后缀（BnaWRKY40.C06 → C06）；解析不出时以基因自身为键（不去重）。"""
        m = re.search(r"\.([AC]\d{1,2})$", display or "")
        return m.group(1) if m else f"@{gene_id}"

    def _panel_partners(gid: str) -> list[dict]:
        scored: list[tuple[float, str]] = []
        for p in (mech_partners.get(gid) or []):
            if p.get("rank_boost"):
                continue
            sc = pair_best.get("|".join(sorted((gid, p["gene"]))))
            if sc is not None:
                scored.append((float(sc), p["gene"]))
        if not scored:  # 回退：全库 PPI top 伙伴
            scored = [(float(p.get("score") or 0.0), p["gene"])
                      for p in ppi_partners_all.get(gid, [])]
        scored.sort(key=lambda x: -x[0])
        picked: list[tuple[float, str]] = []
        seen_chrom: set[str] = set()
        for sc, g in scored:
            ck = _chrom_key(_gene_display(g), g)
            if ck in seen_chrom:
                continue   # 同染色体已有更强伙伴
            seen_chrom.add(ck)
            picked.append((sc, g))
            if len(picked) == 4:
                break
        return [{"gene": g, "display": _gene_display(g), "score": round(sc, 4)}
                for sc, g in picked]


    # --- 方案 A：审计索引准备 ---------------------------------------------------
    # term_index 用「全集并集」版本（go_stats_all/kegg_stats_all），
    # 优先级版本会让部分 term 的 genes 缺失 -> 假 unsupported。
    alias_map = data.get("gene_alias_map")
    term_index = prov.build_term_index(
        data.get("go_stats_all") or data["go_stats"],
        data.get("kegg_stats_all") or data["kegg_stats"],
        alias_map,
    )
    themes_by_id = {t["theme_id"]: t for t in themes}
    audit_records = {"edges": [], "themes": {}, "genes": []}   # 汇总给 meta.audit 用

    nodes: list[dict] = []
    edges: list[dict] = []
    gene_themes: dict[str, list[str]] = {}

    # 节点打标：字段名用短名 prov（整份 JSON 内嵌进 HTML，长字段名白白增大体积）
    def _node(nid, name, cat, value, payload, label=True):
        node = {
            "id": nid, "name": name, "category": cat,
            "symbolSize": NODE_SIZE, "value": value,
            "label": {"show": label},
            "payload": payload,
            "prov": prov.NODE_PROV_BY_CATEGORY[cat],
        }
        nodes.append(node)
        return node

    def _edge(src, dst, etype, value, extra: dict | None = None):
        e = {"source": src, "target": dst, "etype": etype, "value": round(value, 6),
             "prov": prov.EDGE_PROV_BY_TYPE.get(etype, prov.PROV_DERIVED)}
        if extra:
            e.update(extra)
        edges.append(e)

    # --- gene + component nodes -------------------------------------------------
    for i, gene in enumerate(ranking):
        gid = gene["gene_id"]
        rank = rank_of.get(gid, i + 1)   # RRA 位次（统一）; 未覆盖者 genes_order 垫底顺位
        fs = to_float(gene.get("final_score")) or 0.0
        profiler_row = data["profiler"].get(gid)
        mech_info = ({
            "degree": mech_degree.get(gid, 0),
            "hub_rank": hub_rank.get(gid),
            "module": mech_module.get(gid, ""),
        } if mech_available else None)
        # 基因节点标签用 display_id（Top-N 基因 id 以 display_id 代替）；节点 id 仍为 gene:<gene_id>
        gene_node = _node(f"gene:{gid}", _gene_display(gid), CAT_GENE, fs,
                          _gene_payload(gene, rank, profiler_row, data["ppi_partners"], fusion_weights,
                                        data["gene_best_terms"], rra_by_gene.get(gid), mech_info,
                                        gene_meta_by_gene.get(gid),
                                        rra_n_total=rra_n_total,
                                        partners_panel=_panel_partners(gid),
                                        literature=lit_by_gene.get(gid)))
        # 一个基因只连两个点：Score（融合得分）+ PPI support
        _edge(f"gene:{gid}", f"comp:{gid}:score", "score_component", w_evi)
        _edge(f"gene:{gid}", f"comp:{gid}:ppi", "score_component", w_ppi)

        # LLM 依赖度：final_score 中可追溯至 LLM 判定的比例
        # （ranking 行字段名 relevance_score/theme_evidence_score/ppi_support）
        dep = prov.llm_dependency(
            {
                "gene_relevance": gene.get("relevance_score"),
                "theme_evidence": gene.get("theme_evidence_score"),
                "ppi_support": gene.get("ppi_support"),
            },
            fusion_weights,
        )
        gene_node["payload"]["llm_dependency"] = dep
        gene_node["dep"] = dep["dependency"]      # 顶层短字段，供前端视觉编码
        audit_records["genes"].append({
            "gene": gid, "rank": rank,
            "final_score": gene.get("final_score"),
            "relevance": gene.get("relevance_score"),
            "evidence": gene.get("theme_evidence_score"),
            "ppi": gene.get("ppi_support"),
            **dep,
        })

        # Evidence score 节点：合并 Phenotype relevance + Theme evidence 的展示（含分量公式/数值/分析）
        _node(f"comp:{gid}:score", "Evidence score", CAT_SCORE, to_float(gene.get("theme_evidence_score")),
              _score_payload(gene, data["theme_weights"], fusion_weights), label=False)
        # PPI degree 节点：RRA network 腿连接度 + 迷你 PPI 网络（节点值 = network_degree）
        _node(f"comp:{gid}:ppi", "PPI degree", CAT_PPI,
              to_float((rra_by_gene.get(gid) or {}).get("network_degree"),
                       to_float(gene.get("ppi_support"))),
              _ppi_payload(gene, data["ppi_partners"], rra_by_gene.get(gid)), label=False)

        tids = []
        for t in gene.get("themes", []):
            tid = t.get("theme_id")
            tids.append(tid)
            conf = to_float(t.get("confidence")) or 0.0
            # 方案 A 核心：LLM 给出的 (gene, theme) 断言是否有富集统计支撑
            theme_rec = themes_by_id.get(tid, {})
            sup = prov.evaluate_support(
                gid,
                theme_rec.get("term_ids") or [],
                theme_rec.get("kegg_pathways") or [],
                term_index, conf, alias_map,
            )
            # Evidence score 节点 → 主题：与旧版 theme 边一致（箭头方向 evidence→theme）
            _edge(f"comp:{gid}:score", f"theme:{tid}", "gene_theme", conf, extra={
                "sup": sup["level"],               # 短字段给前端
                "flag": 1 if sup["flagged"] else 0,
                "payload": {"support": sup},
                # 常态下也生效的置信度线宽编码（1.0–4.0px）
                "lineStyle": {"width": round(1.0 + 3.0 * (conf or 0.0), 2)},
            })
            audit_records["edges"].append({
                "gene": gid, "theme": tid, "confidence": conf,
                "level": sup["level"], "flagged": sup["flagged"],
                "n_sig": sup["n_sig"], "n_weak": sup["n_weak"], "n_checked": sup["n_checked"],
                "sig_hits": sup["sig_hits"], "weak_hits": sup["weak_hits"],
            })
        gene_themes[gid] = tids

    # --- top-N 基因互作边（Mechanism_Agent directed_network，上画布）--------------
    # 证据边实线（携带 relation/tier/evidence_types 供悬浮窗展示）；
    # rank_boost 引导边虚线浅灰——零证据、仅维持 top 基因中心性，不作机制归因
    # （provenance 覆写为 derived）。互作为 undirected，边两端均不上箭头。
    for e in mech_edges:
        rb = bool(e.get("rank_boost"))
        _edge(f"gene:{e['source']}", f"gene:{e['target']}", "mechanism", 1.0, extra={
            "relation": e.get("relation", "undirected"),
            "tier": e.get("tier", "S0"),
            "ev": e.get("evidence_types") or [],
            "rb": 1 if rb else 0,
            "symbol": ["none", "none"],
            "lineStyle": (
                {"type": "dashed", "color": "#BBBBBB", "opacity": 0.55, "width": 1.2}
                if rb else
                {"type": "solid", "color": "#d62728", "opacity": 0.45,
                 "width": 1.6, "curveness": 0.15}
            ),
            **({"prov": prov.PROV_DERIVED} if rb else {}),
        })

    # --- 新连线设计：机制/文献卡片节点在 LLM 阶段后由 attach_card_nodes 补挂 -----

    # --- theme + aggregate nodes ------------------------------------------------
    theme_node_by_id: dict[str, dict] = {}
    for t in themes:
        tid = t["theme_id"]
        tw = t["weight"] or 0.0
        theme_node_by_id[tid] = _node(f"theme:{tid}", t["name_en"], CAT_THEME, tw,
                                      _theme_payload(t, genes_by_id, data["mapping"], gene_meta_by_gene))
        # GO/KEGG 合并节点（绿色正方形）：单节点承载原 go:/kegg: 两份内容
        gk = _gokegg_payload(t, data["go_stats"], data["term_table"], data["kegg_stats"])
        n_terms = gk["go"]["count"] + gk["kegg"]["count"]
        _node(f"gokegg:{tid}", f"{tid} GO/KEGG", CAT_GOKEGG, n_terms, gk)
        _edge(f"theme:{tid}", f"gokegg:{tid}", "theme_terms", n_terms)

    # --- 方案 A：主题级审计 + 回填主题节点 --------------------------------------
    for tid, theme_rec in themes_by_id.items():
        a = prov.audit_theme(theme_rec, theme_rec.get("term_ids") or [], term_index)
        a["flags"] = prov.theme_flags(a)
        audit_records["themes"][tid] = a
        tnode = theme_node_by_id.get(tid)
        if tnode is not None:
            tnode["payload"]["audit"] = a
            tnode["flag"] = 1 if a["flags"] else 0

    for g in ranking:
        g.pop("_rank", None)

    return {
        "categories": CATEGORIES,
        "nodes": nodes,
        "edges": edges,
        "gene_themes": gene_themes,   # gene_id -> [theme_id] for client-side Top-N subgraphs
        "genes_order": genes_order,   # RRA 排名优先（排序感知同步）；无 RRA 时 = final_score 序
        "audit": _summarize_audit(audit_records, gene_meta_by_gene),
        "meta": {
            "dataset_path": data["dataset_path"],
            "score_version": data["score_version"],
            "fusion_weights": fusion_weights,
            "formulas": {   # 新算法（deterministic-medcpt-twofactor-v3）公式快照
                "final": _score_formula(fusion_weights),
                "relevance": REL_FORMULA,
                "evidence": EVI_FORMULA,
                "theme_weight": TW_FORMULA,
            },
            "ppi_edges_total": data["counts"]["ppi_edges_total"],
            "built_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
            "rank_aware": {   # 排序感知同步的构建期快照（供 build_meta.json diff）
                "rra_available": bool(rra_by_gene),
                "rra_genes": len(rra_by_gene),
                "genes_order_by": "rra_rank" if rra_by_gene else "final_score",
                "mechanism_available": mech_available,
                # 机制边已上画布（counts.mechanism_edges）；此处记录原始加载量
                "mechanism_network_edges": len(mech_edges),
                "mechanism_rank_boost": mech_rank_boost_loaded,
                "mechanism_skipped_unranked": mech_skipped,
                "mechanism_stats": mech_data.get("stats") or {},
            },
            "counts": {
                "genes": sum(1 for n in nodes if n["category"] == CAT_GENE),
                "components": sum(1 for n in nodes if n["category"] in (CAT_SCORE, CAT_PPI)),
                "themes": sum(1 for n in nodes if n["category"] == CAT_THEME),
                "gokegg_aggs": sum(1 for n in nodes if n["category"] == CAT_GOKEGG),
                "nodes": len(nodes),
                "edges": len(edges),
                "gene_theme_edges": sum(1 for e in edges if e["etype"] == "gene_theme"),
                # top-N 基因互作边（上画布；rank_boost 虚线浅灰，加载量见 rank_aware）
                "mechanism_edges": sum(1 for e in edges if e["etype"] == "mechanism"),
            },
        },
    }


def attach_card_nodes(graph: dict) -> dict:
    """新连线设计：为带 LLM 基因解释（payload.llm 非空）的基因补挂两类卡片节点。

      lit:<gid>  文献节点（灰色正方形）——悬浮窗展示基因卡的 Reported evidence
                 内容（reported_evidence 总结 + 全部检索文献的引用行, v6）；
      mech:<gid> 机制节点（红色三角形）——悬浮窗展示基因卡 Top-confidence theme
                 以下的内容（功能注释/GO/KEGG/PPI 伙伴/文献/机制推断）。
    连线方向（card_link，溯源 = LLM）：机制 → 基因、机制 → 文献、文献 → 基因。

    卡片 payload 只带 gene_id/display_id，悬浮窗运行时回查基因节点 payload 渲染
    （避免整段复制内容、控制 HTML 体积）。返回计数并就地更新 meta.counts。
    --no-llm 或缓存未命中时无 payload.llm -> 不挂卡片节点。
    """
    n_lit = n_mech = n_edges = 0
    for n in graph["nodes"]:
        if n["category"] != CAT_GENE or not n["payload"].get("llm"):
            continue
        gid = n["payload"]["gene_id"]
        disp = n["payload"].get("display_id") or gid
        graph["nodes"].append({
            "id": f"lit:{gid}", "name": "Literature", "category": CAT_LIT,
            "symbolSize": NODE_SIZE, "value": 1, "label": {"show": False},
            "payload": {"gene_id": gid, "display_id": disp},
            "prov": prov.NODE_PROV_BY_CATEGORY[CAT_LIT],
        })
        graph["nodes"].append({
            "id": f"mech:{gid}", "name": "Mechanism", "category": CAT_MECH,
            "symbolSize": NODE_SIZE, "value": 1, "label": {"show": False},
            "payload": {"gene_id": gid, "display_id": disp},
            "prov": prov.NODE_PROV_BY_CATEGORY[CAT_MECH],
        })
        for src, dst, rel in (
            (f"mech:{gid}", f"gene:{gid}", "mechanism → gene"),
            (f"mech:{gid}", f"lit:{gid}", "mechanism → literature"),
            (f"lit:{gid}", f"gene:{gid}", "literature → gene"),
        ):
            graph["edges"].append({
                "source": src, "target": dst, "etype": "card_link", "value": 1.0,
                "prov": prov.EDGE_PROV_BY_TYPE.get("card_link", prov.PROV_LLM),
                "rel": rel,
            })
        n_lit += 1
        n_mech += 1
        n_edges += 3

    c = graph["meta"]["counts"]
    c["lit_cards"] = n_lit
    c["mech_cards"] = n_mech
    c["card_edges"] = n_edges
    c["nodes"] = len(graph["nodes"])
    c["edges"] = len(graph["edges"])
    return {"lit": n_lit, "mech": n_mech, "edges": n_edges}


def _summarize_audit(rec: dict, gene_meta: dict | None = None) -> dict:
    """audit_records -> meta.audit 摘要（无浏览器环境可直接 diff / 入 CI）。"""
    gm = gene_meta or {}

    def _disp(gid: str) -> str:
        return (gm.get(gid) or {}).get("display_id") or gid

    lv = Counter(e["level"] for e in rec["edges"])
    # flagged/deps 附 display_id：审计报告表展示名用 display_id（Top-N 基因 id 替换）
    flagged = [{**e, "display": _disp(e["gene"])} for e in rec["edges"] if e["flagged"]]
    deps = sorted(({**g, "display": _disp(g["gene"])} for g in rec["genes"]),
                  key=lambda g: -g["dependency"])
    n = len(deps) or 1
    vals = sorted(g["dependency"] for g in deps)
    return {
        "gene_theme_support": {
            "total": len(rec["edges"]),
            "corroborated": lv.get("corroborated", 0),
            "weak": lv.get("weak", 0),
            "unsupported": lv.get("unsupported", 0),
            "unknown": lv.get("unknown", 0),
            "flagged": len(flagged),
        },
        "flagged_edges": sorted(flagged, key=lambda e: -(e["confidence"] or 0))[:200],
        "themes": rec["themes"],
        "llm_dependency": {
            "mean": round(sum(vals) / n, 4),
            "median": vals[n // 2] if vals else 0.0,
            "p90": vals[int(n * 0.9)] if vals else 0.0,
            "top": deps[:30],
        },
        "component_taint": prov.COMPONENT_TAINT,
        "thresholds": {
            "sig_alpha": prov.SIG_ALPHA,
            "flag_confidence": prov.FLAG_CONFIDENCE,
        },
    }
