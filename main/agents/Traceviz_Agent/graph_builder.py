# -*- coding: utf-8 -*-
"""graph_builder.py — build the provenance network (nodes / edges / info payloads).

Graph shape (after display-layer merging):
  n nodes = gene + 2 component (Score + PPI degree) per gene + theme + GO/KEGG agg
  edges   = 2 score_component + gene_theme + theme_terms
  (+ after the LLM stage, attach_card_nodes hangs lit/mech card nodes and card_link
  edges off genes that carry explanations)

New edge design (user-specified, 2026-10 update):
  gene -> Score(green triangle) / PPI degree(yellow diamond); Score -> theme(#E77BA3 square);
  theme -> GO/KEGG(green square, merged into a single node); mech(red triangle) -> gene,
  mech -> lit(gray square), lit -> gene. In addition, Mechanism_Agent top-N gene
  interaction edges (gene<->gene) are drawn back on the canvas:
  evidence edges are solid (carrying relation/tier/evidence_types); rank_boost guidance
  edges are dashed light gray (zero evidence, only keeps top genes central, no mechanism attribution).

Node id scheme:
  gene:<GENE>                comp:<GENE>:score | comp:<GENE>:ppi
  theme:<M01>                gokegg:<M01> (merged GO + KEGG node)
  lit:<GENE> (literature card)   mech:<GENE> (mechanism card)
 'Phenotype relevance' and 'Theme evidence' are merged into a single Score node:
   each gene connects to only 2 points (Score + PPI support); the two components are
   shown side by side inside the Score node.

GO aggregate term lists come from Thememiner.json term_ids ONLY (GO-only, 104 total);
01_term_table rows in M06/M09 that are ko:* belong to the KEGG side, never GO.

Rank-aware sync (2026-10, aligned with the Mechanism_Agent/GenePrioritizer_Agent updates):
  - Gene ranking uniformly uses the RRA rank (stage2_final_ranking.csv, payload.rank == rra_rank);
    the "sum scores then sort" (final_score) rank source has been removed; genes not
    covered by RRA fall to the bottom in genes_order order as a fallback only.
    genes_order is also sorted by rra_rank — the Top-N view matches Mechanism's
    top-N anchored genes; the final_score order is used only when RRA data is absent.
  - Gene payload carries rank/rra_rank / display_id / mech (degree, hub, module).
  - Mechanism network data is loaded (partner scoring/degree), and top-N gene
    interaction edges (gene<->gene) are drawn on the canvas: evidence edges solid,
    rank_boost guidance edges dashed light gray (zero evidence).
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

# New scoring algorithm (synced from GenePrioritizer_Agent, SCORE_VERSION=deterministic-
# medcpt-twofactor-v3): two-factor fusion final = 0.50×gene_relevance + 0.50×theme_evidence,
# sort key (-final_score, -gene_relevance, -theme_evidence, gene_id); PPI has been split
# out into Gene_PPI_net and no longer participates in scoring (when the dataset's
# fusion_weights still contains ppi_support, it is displayed as-is from the data).
# All formulas are taken verbatim from GenePrioritizer_Agent/2_Gene_evidence/evidence_score.py
# and 1_Gene_PPI/build_ppi_features.py (this visualization must match the scoring code exactly):
#   gene_relevance  = mean(view_similarities) × evidence_coefficient
#   theme_weight    = 0.70 × semantic_similarity + 0.30 × mean_mapping_confidence
#   theme_evidence  = 0.70 × max(confidence_i × theme_weight_i) + 0.30 × mean(…)
#   final_score     = w_rel×gene_relevance + w_evi×theme_evidence  (weights in fusion_weights)
#   ppi_core_score  = percentile_rank_T(weighted_degree(g,T)); weighted_degree=Σ score(g,h)
#   ppi_support     = max_T(ppi_core_score(g,T))
# The display layer merges gene_relevance and theme_evidence into a single "Score" node
# (each gene connects to only 2 points: Score + PPI support); the two components are
# listed separately inside the Score node.
REL_FORMULA = "gene_relevance = mean(view_similarities) × evidence_coefficient"
TW_FORMULA = "theme_weight = 0.70 × semantic_similarity + 0.30 × mean_mapping_confidence"
EVI_FORMULA = "theme_evidence = 0.70 × max(confidence_i × theme_weight_i) + 0.30 × mean(…)"
FINAL_FORMULA = "final_score = w_relevance × gene_relevance + w_theme_evidence × theme_evidence"
PPI_FORMULA = ("ppi_core_score(g,T) = percentile_rank_T(weighted_degree(g,T)); "
               "weighted_degree(g,T) = Σ_h score(g,h); ppi_support(g) = max_T(ppi_core_score(g,T))")
# Gene rank uniformly uses the RRA rank (stage2_final_ranking.csv); there is no longer
# a "sum scores then sort" sort key (final_score is still shown as a score, but does not
# determine gene rank).


def _score_formula(fw: dict) -> str:
    """Build the final formula from the dataset's params.fusion_weights (default = two-factor 0.5/0.5)."""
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
    # Gene rank uniformly uses the RRA rank: when RRA covers the gene take rra_rank,
    # otherwise fall back to the genes_order position passed in (the rank parameter has
    # already been normalized to RRA semantics by build_graph).
    rra_rank = rra.get("rra_rank") or rank
    # ---- three new blocks for the gene hover Overview card (mockup style) -----
    # rra: per-leg rank (Evidence / PPI network / Expression) + used flags.
    # used determination: take the top rra_best_k legs by ascending normalized rank
    # rank/n (the minimum order statistics of Kolde's RRA); only these legs drive the
    # gene's RRA p-value, the other available legs are marked "not used"; legs with
    # in_network/has_de == 0 never joined that leg's ranking ("no data").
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
    # partners: hover PPI row top-4 (mechanism network real evidence-edge partners sorted
    # by per-pair best ESMAraPPI score; falls back to genome-wide PPI top-4 when there
    # are no mechanism partners), display mapped through display names.
    # literature: literature retrieved by Mechanism_Agent (v6: all papers + abstract, for
    # the LLM to summarize Reported evidence; abstracts are stripped by
    # _strip_lit_abstracts before HTML rendering).
    lit_slim = None
    if literature and (literature.get("papers") or literature.get("summary_text")):
        lit_slim = {
            "papers": literature.get("papers") or [],
            "summary": (literature.get("summary_text") or "")[:900],
        }
    return {
        "gene_id": gid,
        "rank": rra_rank,
        # rank-aware sync: RRA rank (unified pipeline priority) + display name (may be empty)
        "rra_rank": rra_rank,
        # display_id: user mapping table (top20_gene_symbols.csv) first, falling back to
        # the stage2 CSV display name; used as the gene node label and the front-end
        # search/table display name (Top-N gene ids replaced by display_id).
        "display_id": (gene_meta or {}).get("display_id") or rra.get("display_id") or "",
        # symbol: extra symbol column provided by the mapping table (e.g. WRKY40 / NBS)
        "symbol": (gene_meta or {}).get("symbol") or "",
        "chromosome": (gene_meta or {}).get("chromosome") or "",
        "rra_p": rra.get("rra_p"),
        "mech": mech,   # {degree, hub_rank, module} | None (when the Mechanism stage did not run)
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
        # gene hover Overview card (mockup style): RRA three-leg block / PPI partners top-4 / retrieved literature
        "rra": rra_block,
        "partners": partners_panel or [],
        "literature": lit_slim,
        "llm": None,  # filled by llm_explain.run_llm_stage
    }


def _conf_level(v) -> str:
    """Confidence banding (display label only, changes no values)."""
    v = to_float(v)
    if v is None:
        return "—"
    if v >= 0.7:
        return "high"
    if v >= 0.4:
        return "medium"
    return "low"


def _format_rows(gene: dict, theme_weights: dict) -> list[dict]:
    """Data records for the theme_evidence computation (one row per theme): confidence,
    theme_weight, theme_confidence_score = confidence × theme_weight, with the max row flagged."""
    rows = []
    for t in gene.get("themes", []):
        conf = to_float(t.get("confidence")) or 0.0
        tw = to_float(theme_weights.get(t.get("theme_id"))) or 0.0
        rows.append({
            "theme_id": t.get("theme_id"),
            "theme_name": t.get("theme_name"),
            "confidence": conf,
            "theme_weight": tw,
            # per-theme confidence contribution (same name and value as the GenePrioritizer new algorithm)
            "theme_confidence_score": round(conf * tw, 6),
            "is_max": False,
        })
    if rows:
        imax = max(range(len(rows)), key=lambda i: rows[i]["theme_confidence_score"])
        rows[imax]["is_max"] = True
    return rows


def _analysis_result(rel, evi, final, w_rel, w_evi, rows) -> dict:
    """Score node's analysis result: component contributions, dominant term, theme count, confidence distribution."""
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
    """Merged node payload: full formulas + data records + analysis result (both the
    gene_relevance and theme_evidence components get their own formulas/values/records)."""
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
        "score": evi,                       # node value = theme_evidence (one component, keeps old semantics)
        "formula": EVI_FORMULA,
        "formulas": {
            "final": FINAL_FORMULA,
            "gene_relevance": REL_FORMULA,
            "theme_weight": TW_FORMULA,
            "theme_evidence": EVI_FORMULA,
        },
        "fusion_weights": {"gene_relevance": w_rel, "theme_evidence": w_evi},
        # data records
        "gene_relevance": {
            "score": rel,
            "evidence_coefficient": coef,
            "evidence_category": gene.get("evidence_category"),
            "view_similarities": views,
            "mean_similarity": mean_sim,
        },
        "terms": rows,                      # per-theme data records for theme_evidence (key names kept)
        # analysis result
        "analysis": _analysis_result(rel, evi, final, w_rel, w_evi, rows),
    }


def _ppi_payload(gene: dict, ppi_partners: dict, rra: dict | None = None) -> dict:
    """PPI degree node payload: Degree of <gene> = connection score of the RRA network leg
    (network_degree from stage2_final_ranking.csv), plus mini PPI network partners (top-8)."""
    gid = gene["gene_id"]
    degree = to_float((rra or {}).get("network_degree"))
    return {
        "gene_id": gid,
        # PPI degree = raw connection degree of the RRA-ranking network leg (the user-specified "connection score")
        "degree": degree,
        "degree_source": "rra_ranking.network_degree" if degree is not None else "unavailable",
        # ppi_support (STRING/ESMAraPPI score) kept as fallback display (older datasets without RRA data)
        "score": to_float(gene.get("ppi_support")),
        # mini PPI network: centered on this gene, the other partners are drawn as nodes only (no labels)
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
    """Merged GO/KEGG node payload (a single node carrying all content of the former go:/kegg: nodes)."""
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
            # display_id for the theme member table display; falls back to gene_id when unmapped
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
        "rationale": theme["rationale"],  # original thememiner rationale
        "member_genes": members,
        "llm": None,  # filled by llm_explain.run_llm_stage
    }


def build_graph(data: dict) -> dict:
    ranking = data["ranking"]
    fusion_weights = data["fusion_weights"]
    # default two-factor weights 0.5/0.5 (consistent with deterministic-medcpt-twofactor-v3)
    w_rel = to_float(fusion_weights.get("gene_relevance"), 0.5)
    w_evi = to_float(fusion_weights.get("theme_evidence"), 0.5)
    # default PPI-leg weight 0.0: absence of ppi_support in fusion_weights means this
    # ranking run did not fuse PPI (e.g. out/bnapus); do not fabricate 0.2 — the PPI
    # score is still displayed (backfilled from ppi_gene_features.json) but honestly
    # flagged as not participating in final_score.
    w_ppi = to_float(fusion_weights.get("ppi_support"), 0.0)

    genes_by_id = data["genes_by_id"]
    # display-name/symbol mapping table (user-provided, see data_loading.load_gene_symbol_map)
    gene_meta_by_gene = data.get("gene_meta") or {}

    def _gene_display(gid: str) -> str:
        """Gene display name: mapping-table display_id first, falling back to gene_id."""
        return (gene_meta_by_gene.get(gid) or {}).get("display_id") or gid

    # --- rank-aware sync: RRA as the sole rank source ---------------------------
    # Gene ranking uniformly uses the RRA rank (stage2_final_ranking.csv, 1 = highest),
    # consistent with the gene priority of other agents (Mechanism/GenePrioritizer).
    # The "sum scores then sort" (final_score) rank logic is no longer kept:
    # ranks come only from RRA.
    # genes_order decides which genes enter the Top-N view (and the ring layout order):
    # by ascending rra_rank when RRA is available (matching Mechanism_Agent's top-N
    # anchored set); genes not covered by RRA sink to the bottom by final_score rank
    # (fallback only, without changing their rank semantics).
    rra_by_gene: dict = data.get("rra_by_gene") or {}
    score_order = {g["gene_id"]: i for i, g in enumerate(ranking)}
    genes_order = sorted(
        score_order,
        key=lambda g: (rra_by_gene.get(g, {}).get("rra_rank") or len(ranking) + 1,
                       score_order[g]),
    ) if rra_by_gene else list(score_order)
    # rank_of: unified gene rank (RRA rank; genes not covered by RRA sink to the bottom in genes_order order).
    rank_of: dict[str, int] = {
        gid: (rra_by_gene.get(gid, {}).get("rra_rank") or (i + 1))
        for i, gid in enumerate(genes_order)
    }
    for g in ranking:
        g["_rank"] = rank_of.get(g["gene_id"], len(ranking) + 1)  # internal, stripped before embedding

    themes = data["themes"]

    # --- rank-aware sync: Mechanism_Agent network index -------------------------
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
                mech_skipped += 1     # endpoint gene not in ranking (e.g. expanded low-score genes)
                continue
            mech_edges.append(e)
            mech_degree[s] = mech_degree.get(s, 0) + 1
            mech_degree[t] = mech_degree.get(t, 0) + 1
            mech_partners.setdefault(s, []).append({"gene": t, **{k: e[k] for k in ("relation", "tier", "evidence_types", "rank_boost")}})
            mech_partners.setdefault(t, []).append({"gene": s, **{k: e[k] for k in ("relation", "tier", "evidence_types", "rank_boost")}})
    else:
        hub_rank, mech_module = {}, {}
    # mechanism network data loaded (partner scoring/degree); top-N gene interaction edges
    # are drawn on the canvas below; counts here are logged for the rank_aware snapshot
    # and build-time self-checks.
    mech_rank_boost_loaded = sum(1 for e in mech_edges if e.get("rank_boost"))

    # --- gene hover PPI row partner table (mockup style) ------------------------
    # Rule: mechanism-network "real evidence edge" partners (excluding rank_boost guidance
    # edges) sorted descending by per-pair best ESMAraPPI score (max across themes); keep
    # only the best-scoring partner per chromosome (Brassica napus AACC polyploid;
    # dedup by chromosome gives each entry an independent genomic background, matching
    # the mockup selection), then take top-4; when the gene is not in the mechanism
    # network or no scoreable partners exist, fall back to genome-wide PPI top-4.
    # Scores come only from all_themes_ppi_edges, never fabricated.
    pair_best: dict[str, float] = data.get("ppi_pair_best") or {}
    ppi_partners_all: dict = data.get("ppi_partners") or {}
    lit_by_gene: dict = data.get("literature_by_gene") or {}
    rra_n_total: int = data.get("rra_n_total") or 0

    def _chrom_key(display: str, gene_id: str) -> str:
        """Chromosome suffix of the display name (BnaWRKY40.C06 → C06); falls back to the gene itself as key (no dedup) when unparseable."""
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
        if not scored:  # fallback: genome-wide PPI top partners
            scored = [(float(p.get("score") or 0.0), p["gene"])
                      for p in ppi_partners_all.get(gid, [])]
        scored.sort(key=lambda x: -x[0])
        picked: list[tuple[float, str]] = []
        seen_chrom: set[str] = set()
        for sc, g in scored:
            ck = _chrom_key(_gene_display(g), g)
            if ck in seen_chrom:
                continue   # a stronger partner already picked for this chromosome
            seen_chrom.add(ck)
            picked.append((sc, g))
            if len(picked) == 4:
                break
        return [{"gene": g, "display": _gene_display(g), "score": round(sc, 4)}
                for sc, g in picked]


    # --- Plan A: audit index preparation ----------------------------------------
    # term_index uses the "full-set union" version (go_stats_all/kegg_stats_all);
    # the priority version would leave some terms missing genes -> false unsupported.
    alias_map = data.get("gene_alias_map")
    term_index = prov.build_term_index(
        data.get("go_stats_all") or data["go_stats"],
        data.get("kegg_stats_all") or data["kegg_stats"],
        alias_map,
    )
    themes_by_id = {t["theme_id"]: t for t in themes}
    audit_records = {"edges": [], "themes": {}, "genes": []}   # aggregated for meta.audit

    nodes: list[dict] = []
    edges: list[dict] = []
    gene_themes: dict[str, list[str]] = {}

    # node tagging: field name is the short prov (the whole JSON is embedded in the HTML;
    # long field names would needlessly bloat its size)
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
        rank = rank_of.get(gid, i + 1)   # RRA rank (unified); genes not covered sink to the genes_order tail
        fs = to_float(gene.get("final_score")) or 0.0
        profiler_row = data["profiler"].get(gid)
        mech_info = ({
            "degree": mech_degree.get(gid, 0),
            "hub_rank": hub_rank.get(gid),
            "module": mech_module.get(gid, ""),
        } if mech_available else None)
        # gene node labels use display_id (Top-N gene ids replaced by display_id); node id remains gene:<gene_id>
        gene_node = _node(f"gene:{gid}", _gene_display(gid), CAT_GENE, fs,
                          _gene_payload(gene, rank, profiler_row, data["ppi_partners"], fusion_weights,
                                        data["gene_best_terms"], rra_by_gene.get(gid), mech_info,
                                        gene_meta_by_gene.get(gid),
                                        rra_n_total=rra_n_total,
                                        partners_panel=_panel_partners(gid),
                                        literature=lit_by_gene.get(gid)))
        # a gene connects to only two points: Score (fused score) + PPI support
        _edge(f"gene:{gid}", f"comp:{gid}:score", "score_component", w_evi)
        _edge(f"gene:{gid}", f"comp:{gid}:ppi", "score_component", w_ppi)

        # LLM dependency: fraction of final_score traceable to LLM judgments
        # (ranking row field names relevance_score/theme_evidence_score/ppi_support)
        dep = prov.llm_dependency(
            {
                "gene_relevance": gene.get("relevance_score"),
                "theme_evidence": gene.get("theme_evidence_score"),
                "ppi_support": gene.get("ppi_support"),
            },
            fusion_weights,
        )
        gene_node["payload"]["llm_dependency"] = dep
        gene_node["dep"] = dep["dependency"]      # top-level short field for front-end visual encoding
        audit_records["genes"].append({
            "gene": gid, "rank": rank,
            "final_score": gene.get("final_score"),
            "relevance": gene.get("relevance_score"),
            "evidence": gene.get("theme_evidence_score"),
            "ppi": gene.get("ppi_support"),
            **dep,
        })

        # Evidence score node: merged display of Phenotype relevance + Theme evidence (with component formulas/values/analysis)
        _node(f"comp:{gid}:score", "Evidence score", CAT_SCORE, to_float(gene.get("theme_evidence_score")),
              _score_payload(gene, data["theme_weights"], fusion_weights), label=False)
        # PPI degree node: RRA network-leg connection degree + mini PPI network (node value = network_degree)
        _node(f"comp:{gid}:ppi", "PPI degree", CAT_PPI,
              to_float((rra_by_gene.get(gid) or {}).get("network_degree"),
                       to_float(gene.get("ppi_support"))),
              _ppi_payload(gene, data["ppi_partners"], rra_by_gene.get(gid)), label=False)

        tids = []
        for t in gene.get("themes", []):
            tid = t.get("theme_id")
            tids.append(tid)
            conf = to_float(t.get("confidence")) or 0.0
            # Plan A core: whether the LLM's (gene, theme) assertion is backed by enrichment statistics
            theme_rec = themes_by_id.get(tid, {})
            sup = prov.evaluate_support(
                gid,
                theme_rec.get("term_ids") or [],
                theme_rec.get("kegg_pathways") or [],
                term_index, conf, alias_map,
            )
            # Evidence score node → theme: same as the legacy theme edge (arrow direction evidence→theme)
            _edge(f"comp:{gid}:score", f"theme:{tid}", "gene_theme", conf, extra={
                "sup": sup["level"],               # short field for the front-end
                "flag": 1 if sup["flagged"] else 0,
                "payload": {"support": sup},
                # confidence width encoding that also applies in normal mode (1.0–4.0px)
                "lineStyle": {"width": round(1.0 + 3.0 * (conf or 0.0), 2)},
            })
            audit_records["edges"].append({
                "gene": gid, "theme": tid, "confidence": conf,
                "level": sup["level"], "flagged": sup["flagged"],
                "n_sig": sup["n_sig"], "n_weak": sup["n_weak"], "n_checked": sup["n_checked"],
                "sig_hits": sup["sig_hits"], "weak_hits": sup["weak_hits"],
            })
        gene_themes[gid] = tids

    # --- top-N gene interaction edges (Mechanism_Agent directed_network, on canvas) ---
    # evidence edges solid (carrying relation/tier/evidence_types for hover display);
    # rank_boost guidance edges dashed light gray — zero evidence, only keeps top genes
    # central, no mechanism attribution (provenance overridden to derived).
    # Interactions are undirected; neither edge end gets an arrow.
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

    # --- new edge design: mechanism/literature card nodes are attached after the LLM stage by attach_card_nodes -----

    # --- theme + aggregate nodes ------------------------------------------------
    theme_node_by_id: dict[str, dict] = {}
    for t in themes:
        tid = t["theme_id"]
        tw = t["weight"] or 0.0
        theme_node_by_id[tid] = _node(f"theme:{tid}", t["name_en"], CAT_THEME, tw,
                                      _theme_payload(t, genes_by_id, data["mapping"], gene_meta_by_gene))
        # merged GO/KEGG node (green square): a single node carrying both former go:/kegg: contents
        gk = _gokegg_payload(t, data["go_stats"], data["term_table"], data["kegg_stats"])
        n_terms = gk["go"]["count"] + gk["kegg"]["count"]
        _node(f"gokegg:{tid}", f"{tid} GO/KEGG", CAT_GOKEGG, n_terms, gk)
        _edge(f"theme:{tid}", f"gokegg:{tid}", "theme_terms", n_terms)

    # --- Plan A: theme-level audit + backfill into theme nodes --------------------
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
        "genes_order": genes_order,   # RRA rank first (rank-aware sync); without RRA = final_score order
        "audit": _summarize_audit(audit_records, gene_meta_by_gene),
        "meta": {
            "dataset_path": data["dataset_path"],
            "score_version": data["score_version"],
            "fusion_weights": fusion_weights,
            "formulas": {   # formula snapshot of the new algorithm (deterministic-medcpt-twofactor-v3)
                "final": _score_formula(fusion_weights),
                "relevance": REL_FORMULA,
                "evidence": EVI_FORMULA,
                "theme_weight": TW_FORMULA,
            },
            "ppi_edges_total": data["counts"]["ppi_edges_total"],
            "built_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
            "rank_aware": {   # build-time snapshot of the rank-aware sync (for build_meta.json diff)
                "rra_available": bool(rra_by_gene),
                "rra_genes": len(rra_by_gene),
                "genes_order_by": "rra_rank" if rra_by_gene else "final_score",
                "mechanism_available": mech_available,
                # mechanism edges are on the canvas (counts.mechanism_edges); this logs the raw loaded count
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
                # top-N gene interaction edges (on canvas; rank_boost dashed light gray; loaded count in rank_aware)
                "mechanism_edges": sum(1 for e in edges if e["etype"] == "mechanism"),
            },
        },
    }


def attach_card_nodes(graph: dict) -> dict:
    """New edge design: attach two kinds of card nodes to genes carrying LLM explanations
    (payload.llm non-empty).

      lit:<gid>  literature node (gray square) — hover shows the gene card's Reported
                 evidence content (reported_evidence summary + citation lines for all
                 retrieved papers, v6);
      mech:<gid> mechanism node (red triangle) — hover shows everything below Top-confidence
                 theme on the gene card (function annotation / GO / KEGG / PPI partners /
                 literature / mechanism inference).
    Edge directions (card_link, provenance = LLM): mechanism → gene, mechanism → literature,
    literature → gene.

    Card payloads carry only gene_id/display_id; the hover looks up the gene node payload
    at render time (avoids duplicating whole content blocks, keeps HTML size down).
    Returns counts and updates meta.counts in place. With --no-llm or on cache misses
    there is no payload.llm -> no card nodes are attached.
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
    """audit_records -> meta.audit summary (diffable directly without a browser / CI-ready)."""
    gm = gene_meta or {}

    def _disp(gid: str) -> str:
        return (gm.get(gid) or {}).get("display_id") or gid

    lv = Counter(e["level"] for e in rec["edges"])
    # flagged/deps carry display_id: audit report tables show display names (Top-N gene ids replaced)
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
