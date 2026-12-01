# -*- coding: utf-8 -*-
"""
provenance.py —— 方案 A：LLM 决策的可审计标注层

职责：
  1. 判定每个 node/edge 的信息来源类别（llm / hybrid / statistical / derived）
  2. 对每条 gene_theme 边做富集统计交叉验证，给出支撑等级
  3. 计算每个基因 final_score 中来自 LLM 判定的比例（llm_dependency）

本模块不 import graph_builder / data_loading，可独立单测。
"""
from __future__ import annotations

import re
from typing import Any, Dict, List, Sequence

# ---------------- 1. provenance 类别 ----------------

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

# 节点 category index -> provenance（对应 graph_builder 的 7 类）
# 展示层已把 Phenotype relevance(stat) 与 Theme evidence(hybrid) 合并为单个
# Score 节点：其 theme_evidence 分量由 LLM confidence 驱动，故合并节点取 hybrid。
# GO 与 KEGG 两个聚合节点也已合并为单个 gokegg 节点（term 集合来自 LLM 聚类，
# 统计量来自富集 -> hybrid）。
NODE_PROV_BY_CATEGORY = {
    0: PROV_DERIVED,   # Gene：ranking 的载体，本身不含判断
    1: PROV_HYBRID,    # Score = gene_relevance(stat) + theme_evidence(confidence×weight, LLM)
    2: PROV_STAT,      # PPI degree（STRING 实验/预测证据 + RRA 度数，无 LLM 输入）
    3: PROV_LLM,       # Theme：聚类、中英命名、rationale 全部 LLM 产出
    4: PROV_HYBRID,    # GO/KEGG 合并聚合：term 集合/anchor 来自 LLM，统计量来自富集
    5: PROV_LLM,       # Literature 卡片节点：Reported evidence/文献引用由 LLM 整理自检索文献
    6: PROV_HYBRID,    # Mechanism 卡片节点：LLM 机制推断 + 统计/数据注释行（基因卡下半段）
}

EDGE_PROV_BY_TYPE = {
    "score_component": PROV_DERIVED,   # value = fusion_weights，配置常数
    "gene_theme": PROV_LLM,            # value = confidence，LLM 直接给出
    "theme_terms": PROV_HYBRID,
    # 卡片连线（新连线设计）：机制→基因 / 机制→文献 / 文献→基因，
    # 承载的是 LLM 基因解释卡片内容
    "card_link": PROV_LLM,
    # top-N 基因间的机制互作边（Mechanism_Agent directed_network）：证据边 =
    # LLM 整理的文献/数据库证据 + 表达一致性 -> hybrid；rank_boost 引导边为
    # 程序化补边（零证据），构建期逐边覆写为 derived
    "mechanism": PROV_HYBRID,
}

# ---------------- 2. LLM 污染系数 ----------------
# final_score = Σ wᵢ·sᵢ；taintᵢ ∈ [0,1] 表示该分量多大程度依赖 LLM 判定。
#   theme_evidence：confidence 由 LLM 给出（Stage1_core_term/语义映射） -> 1.0
#   ppi_support   ：STRING 数据，与 LLM 无关                              -> 0.0
#   gene_relevance：view_similarities（function/go 视图）与 Thememiner 主题
#       描述文本比对——比对对象含 LLM 撰写成分，取保守中间值 0.5。
#       taint 值会写进 build_meta.json 并在前端面板显式展示，可自行折算。
COMPONENT_TAINT = {
    "gene_relevance": 0.5,
    "theme_evidence": 1.0,
    "ppi_support": 0.0,
}

# ---------------- 3. 阈值 ----------------

SIG_ALPHA = 0.05            # 条目显著性阈值（作用于 p_adjusted，缺失回退 p_value）
FLAG_CONFIDENCE = 0.70      # 高置信阈值：≥ 此值且零命中 -> flagged
UNSUPPORTED_WARN_RATIO = 0.30
RESCUED_WARN_RATIO = 0.50
DEPENDENCY_WARN = 0.60

# ---------------- 4. 基因名归一化 ----------------

_ISOFORM_RE = re.compile(r"\.\d+$")


def normalize_gene(name: Any, alias_map: Dict[str, str] | None = None) -> str:
    """大小写不敏感 + 去 isoform 后缀 + 可选别名映射。

    与前端三级查找策略保持同一套规则，避免前后端命中不一致。
    """
    if name is None:
        return ""
    g = _ISOFORM_RE.sub("", str(name).strip().upper())
    if alias_map:
        g = alias_map.get(g, g)
    return g


# ---------------- 5. term 索引 ----------------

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

    go_stats / kegg_stats 需为「全集并集」版本（data_loading.go_stats_all /
    kegg_stats_all），否则优先级覆盖会让部分 term 的 genes 列表缺失，
    造成假的 unsupported。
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


# ---------------- 6. gene_theme 边的统计交叉验证 ----------------

def evaluate_support(
    gene: str,
    term_ids: Sequence[str],
    kegg_ids: Sequence[str],
    term_index: Dict[str, dict],
    confidence: float | None,
    alias_map: Dict[str, str] | None = None,
) -> dict:
    """判定 LLM 给出的 (gene, theme) 关联是否有富集统计支撑。

    level:
      corroborated —— 至少命中 1 个显著条目（genes 列表含该基因且 padj<α）
      weak         —— 仅命中非显著 / rescued 条目
      unsupported  —— 该主题全部条目的 genes 列表中都找不到该基因
      unknown      —— 主题名下没有任何条目落在 term_index 里（索引缺失，非阴性证据）

    注意：unsupported ≠ 错误。零命中只表示「该主张缺少本管线内的独立证据」，
    可能来自 LLM 的真实先验知识（富集分析覆盖不到），也可能是幻觉——
    交给人工判断，本模块不做裁决。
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


# ---------------- 7. 基因的 LLM 依赖度 ----------------

def llm_dependency(scores: Dict[str, float], weights: Dict[str, float]) -> dict:
    """final_score 中来自 LLM 判定的比例。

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


# ---------------- 8. 主题级审计 ----------------

def audit_theme(theme: dict, term_ids: Sequence[str], term_index: Dict[str, dict]) -> dict:
    """主题的统计根基是否稳固。"""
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
    """把主题审计结果翻成可读告警标签。"""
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
