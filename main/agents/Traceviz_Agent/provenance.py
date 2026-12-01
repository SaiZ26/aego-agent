# -*- coding: utf-8 -*-
"""
provenance.py — Plan A: auditable annotation layer for LLM decisions

Responsibilities:
  1. classify the information source of every node/edge (llm / hybrid / statistical / derived)
  2. cross-validate each gene_theme edge against enrichment statistics, yielding a support level
  3. compute the fraction of each gene's final_score traceable to LLM judgments (llm_dependency)

This module does not import graph_builder / data_loading; unit-testable standalone.
"""
from __future__ import annotations

import re
from typing import Any, Dict, List, Sequence

# ---------------- 1. provenance categories ----------------

PROV_LLM = "llm"
PROV_HYBRID = "hybrid"
PROV_STAT = "statistical"
PROV_DERIVED = "derived"

PROV_ORDER = [PROV_LLM, PROV_HYBRID, PROV_STAT, PROV_DERIVED]

PROV_LABEL = {
    PROV_LLM: "LLM judgement",
    PROV_HYBRID: "LLM scope + statistics",
    PROV_STAT: "Statistical",
    PROV_DERIVED: "Derived / config",
}

# node category index -> provenance (matches graph_builder's 7 categories)
# The display layer merged Phenotype relevance(stat) and Theme evidence(hybrid) into a
# single Score node: its theme_evidence component is driven by LLM confidence, so the
# merged node takes hybrid. The GO and KEGG aggregate nodes are also merged into a single
# gokegg node (term sets come from LLM clustering, statistics from enrichment -> hybrid).
NODE_PROV_BY_CATEGORY = {
    0: PROV_DERIVED,   # Gene: carrier of the ranking, contains no judgment itself
    1: PROV_HYBRID,    # Score = gene_relevance(stat) + theme_evidence(confidence×weight, LLM)
    2: PROV_STAT,      # PPI degree (STRING experimental/predicted evidence + RRA degree, no LLM input)
    3: PROV_LLM,       # Theme: clustering, EN/ZH naming, rationale all LLM output
    4: PROV_HYBRID,    # merged GO/KEGG aggregate: term set/anchors from LLM, statistics from enrichment
    5: PROV_LLM,       # Literature card node: Reported evidence/citations arranged by the LLM from retrieved literature
    6: PROV_HYBRID,    # Mechanism card node: LLM mechanism inference + statistical/data annotation rows (lower gene-card half)
}

EDGE_PROV_BY_TYPE = {
    "score_component": PROV_DERIVED,   # value = fusion_weights, config constant
    "gene_theme": PROV_LLM,            # value = confidence, given directly by the LLM
    "theme_terms": PROV_HYBRID,
    # card links (new edge design): mechanism→gene / mechanism→literature / literature→gene,
    # carrying the LLM gene-explanation card content
    "card_link": PROV_LLM,
    # mechanism interaction edges between top-N genes (Mechanism_Agent directed_network): evidence edges =
    # literature/database evidence arranged by the LLM + expression consistency -> hybrid; rank_boost guidance
    # edges are programmatically added edges (zero evidence), overwritten to derived per-edge at build time
    "mechanism": PROV_HYBRID,
}

# ---------------- 2. LLM taint coefficients ----------------
# final_score = Σ wᵢ·sᵢ; taintᵢ ∈ [0,1] expresses how much the component depends on LLM judgment.
#   theme_evidence: confidence is given by the LLM (Stage1_core_term/semantic mapping) -> 1.0
#   ppi_support   : STRING data, unrelated to the LLM                              -> 0.0
#   gene_relevance: view_similarities (function/go views) compared against Thememiner theme
#       description text — the comparison target contains LLM-written parts, take the
#       conservative midpoint 0.5.
#       Taint values are written into build_meta.json and shown explicitly in the front-end
#       panel, so they can be reweighed at will.
COMPONENT_TAINT = {
    "gene_relevance": 0.5,
    "theme_evidence": 1.0,
    "ppi_support": 0.0,
}

# ---------------- 3. thresholds ----------------

SIG_ALPHA = 0.05            # term significance threshold (on p_adjusted, falls back to p_value when missing)
FLAG_CONFIDENCE = 0.70      # high-confidence threshold: ≥ this value with zero hits -> flagged
UNSUPPORTED_WARN_RATIO = 0.30
RESCUED_WARN_RATIO = 0.50
DEPENDENCY_WARN = 0.60

# ---------------- 4. gene-name normalization ----------------

_ISOFORM_RE = re.compile(r"\.\d+$")


def normalize_gene(name: Any, alias_map: Dict[str, str] | None = None) -> str:
    """Case-insensitive + strip isoform suffix + optional alias mapping.

    Keeps the same rule set as the front-end's three-level lookup strategy, so
    front-end and back-end hits stay consistent.
    """
    if name is None:
        return ""
    g = _ISOFORM_RE.sub("", str(name).strip().upper())
    if alias_map:
        g = alias_map.get(g, g)
    return g


# ---------------- 5. term index ----------------

def _to_float(v):
    try:
        if v is None or isinstance(v, bool):
            return None
        return float(v)
    except (TypeError, ValueError):
        return None


def build_term_index(
    go_stats: Dict[str, dict],
    kegg_stats: Dict[str, dict],
    alias_map: Dict[str, str] | None = None,
) -> Dict[str, dict]:
    """term_id -> {kind, genes(set, normalized), p_adjusted, p_value, sig, rescued, term_size}

    go_stats / kegg_stats must be the "full-set union" version (data_loading.go_stats_all /
    kegg_stats_all); otherwise priority-based overwrite leaves some terms missing genes,
    producing false unsupported.
    """
    index: Dict[str, dict] = {}
    for kind, stats in (("GO", go_stats), ("KEGG", kegg_stats)):
        for tid, rec in (stats or {}).items():
            padj = _to_float(rec.get("p_adjusted"))
            pval = _to_float(rec.get("p_value"))
            eff = padj if padj is not None else pval
            index[tid] = {
                "kind": kind,
                "genes": {normalize_gene(g, alias_map) for g in (rec.get("genes") or [])},
                "p_adjusted": padj,
                "p_value": pval,
                "sig": (eff is not None and eff < SIG_ALPHA),
                "rescued": bool(rec.get("rescued", False)),
                "term_size": rec.get("term_size"),
                "name": rec.get("name") or rec.get("term_name") or tid,
            }
    return index


# ---------------- 6. statistical cross-validation of gene_theme edges ----------------

def evaluate_support(
    gene: str,
    term_ids: Sequence[str],
    kegg_ids: Sequence[str],
    term_index: Dict[str, dict],
    confidence: float | None,
    alias_map: Dict[str, str] | None = None,
) -> dict:
    """Decide whether the LLM's (gene, theme) association has enrichment-statistics support.

    level:
      corroborated — at least 1 significant term hit (gene in the term's genes list and padj<α)
      weak         — only non-significant / rescued hits
      unsupported  — the gene is missing from the genes list of every term under the theme
      unknown      — no term under the theme name is in term_index (index gap, not negative evidence)

    Note: unsupported ≠ wrong. Zero hits only means "the claim lacks independent evidence
    within this pipeline" — it may come from the LLM's genuine prior knowledge (beyond
    enrichment coverage) or be a hallucination — left to human judgment; this module does
    not adjudicate.
    """
    g = normalize_gene(gene, alias_map)
    sig_hits: List[str] = []
    weak_hits: List[str] = []
    checked = 0
    for tid in list(term_ids or []) + list(kegg_ids or []):
        rec = term_index.get(tid)
        if rec is None:
            continue
        checked += 1
        if g in rec["genes"]:
            (sig_hits if rec["sig"] else weak_hits).append(tid)

    if checked == 0:
        level = "unknown"
    elif sig_hits:
        level = "corroborated"
    elif weak_hits:
        level = "weak"
    else:
        level = "unsupported"

    conf = _to_float(confidence) or 0.0
    return {
        "level": level,
        "sig_hits": sig_hits[:8],
        "weak_hits": weak_hits[:8],
        "n_sig": len(sig_hits),
        "n_weak": len(weak_hits),
        "n_checked": checked,
        "flagged": bool(level == "unsupported" and conf >= FLAG_CONFIDENCE),
    }


# ---------------- 7. gene LLM dependency ----------------

def llm_dependency(scores: Dict[str, float], weights: Dict[str, float]) -> dict:
    """Fraction of final_score traceable to LLM judgments.

    dep = Σ wᵢ·sᵢ·taintᵢ / Σ wᵢ·sᵢ
    """
    parts, total, tainted = {}, 0.0, 0.0
    for key, taint in COMPONENT_TAINT.items():
        w = _to_float(weights.get(key)) or 0.0
        s = _to_float(scores.get(key)) or 0.0
        contrib = w * s
        parts[key] = contrib
        total += contrib
        tainted += contrib * taint
    dep = (tainted / total) if total > 0 else 0.0
    return {
        "dependency": round(dep, 4),
        "contributions": {k: round(v, 6) for k, v in parts.items()},
        "total": round(total, 6),
    }


# ---------------- 8. theme-level audit ----------------

def audit_theme(theme: dict, term_ids: Sequence[str], term_index: Dict[str, dict]) -> dict:
    """Whether the theme's statistical grounding is solid."""
    n = len(term_ids or [])
    known = [term_index[t] for t in (term_ids or []) if t in term_index]
    n_rescued = sum(1 for r in known if r["rescued"])
    n_sig = sum(1 for r in known if r["sig"])
    n_missing = n - len(known)
    return {
        "n_terms": n,
        "n_indexed": len(known),
        "n_missing_from_index": n_missing,
        "n_sig": n_sig,
        "n_rescued": n_rescued,
        "rescued_ratio": round(n_rescued / n, 4) if n else 0.0,
        "sig_ratio": round(n_sig / n, 4) if n else 0.0,
        "semantic_similarity": _to_float(theme.get("semantic_similarity")),
        "theme_confidence": _to_float(theme.get("theme_confidence")),
        "coherent": theme.get("coherent"),
    }


def theme_flags(audit: dict) -> List[str]:
    """Translate theme audit results into readable warning labels."""
    flags = []
    if audit["rescued_ratio"] > RESCUED_WARN_RATIO:
        flags.append("rescue-heavy")
    if audit["n_terms"] and audit["sig_ratio"] == 0.0:
        flags.append("no-significant-term")
    conf, sim = audit["theme_confidence"], audit["semantic_similarity"]
    if conf is not None and sim is not None and conf >= 0.7 and sim < 0.3:
        flags.append("confidence-similarity-gap")
    if audit["coherent"] is False and (conf or 0) >= 0.7:
        flags.append("incoherent-but-confident")
    if audit["n_missing_from_index"] > 0:
        flags.append("terms-missing-from-enrichment")
    return flags
