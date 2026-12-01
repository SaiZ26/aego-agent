"""Term Rescue — v5 two-step cascade (semantic gate + kappa gene gate).

Implements ``rescue_design_v5.md``. Two **independent** evidence channels in a
cascade:

  1. **Semantic gate (looks at the ontology / text only, never at genes).**
     - GO: Wang semantic similarity ≥ ``GO_SIM_CUT`` (0.70), computed *within*
       a namespace (cross-namespace Wang is undefined).
     - KEGG: MedCPT cosine over the ``"{name}. {description}"`` text embedding
       ≥ ``KEGG_COS_CUT`` (0.844, the random-background p95).
     A candidate survives with its ``AnchorSet`` — the significant terms it is
     semantically close to.
  2. **Gene gate (looks at gene overlap only, never at the ontology).**
     DAVID kappa statistic on the DEG list ``N = |G|``: a candidate is rescued
     iff ``max_{s ∈ AnchorSet} kappa(hits(c), hits(s), N) > KAPPA_CUT`` (0.35),
     counting only pairs that share ≥ ``MIN_SHARED`` genes.

Because step 2 runs only on step-1 survivors, kappa cost is negligible and each
candidate's rejection reason is naturally layered (``no_semantic_anchor`` /
``kappa_below_threshold``).

Output is gProfiler-isomorphic: rescued terms carry ``"rescued": True`` plus a
nested ``rescue`` evidence object; ``significant`` stays ``False`` (rescue never
flips significance). The Wang engine lives in the sibling ``gosim`` package; the
MedCPT model is loaded from ``embedding_model/medcpt``.

``_bh_adjust`` / ``_build_term_to_genes`` are GO-enrichment helpers re-exported
here for the test harnesses that build rescue inputs from a gene-annotation CSV.
"""

from __future__ import annotations

import csv
from collections import defaultdict
from pathlib import Path
from typing import Callable, Iterable

import numpy as np

# gosim is a sibling package. Support both package-relative and direct import.
try:
    from .gosim import build_rel_df
    from .gosim.wang import wang_method, ensure_sv_cache_loaded
    from .gosim.ontology import Ontology
except ImportError:  # pragma: no cover - direct-script execution path
    from gosim import build_rel_df  # type: ignore
    from gosim.wang import wang_method, ensure_sv_cache_loaded  # type: ignore
    from gosim.ontology import Ontology  # type: ignore

# MedCPT encoder is shared with enrich.py (sibling medcpt module).
try:
    from .medcpt import MedCPTEncoder
except ImportError:  # pragma: no cover - direct-script execution path
    from medcpt import MedCPTEncoder  # type: ignore


# Backward-compatible alias: callers (enrich.py) build ``GOOntology.from_obo(path)``.
GOOntology = Ontology

# --- design-locked thresholds (dataset-independent; see rescue_design_v5.md §5) -
# GO Wang similarity cut — clusterProfiler simplify() default redundancy cut.
GO_SIM_CUT = 0.70
# KEGG MedCPT cosine cut — random-background p95 over 162 plant pathways.
KEGG_COS_CUT = 0.844
# DAVID Similarity Threshold default.
KAPPA_CUT = 0.35
# Candidate pre-filter and kappa pair-level minimum shared genes (DAVID Term
# Overlap lower bound — below this kappa has no statistical power).
MIN_HITS = 3
MIN_SHARED = 3
# Bumped for the v5 output schema; enrich_driver keys rescue cache off this value.
PIPELINE_VERSION = 4

NAMESPACES = ("BP", "MF", "CC")
# True-path-rule propagation only follows is_a / part_of (matches the local
# enrichment background), used by the re-exported annotation helper.
PROPAGATE_RELS = {"is_a", "part_of"}

EXPLORATORY_NOTICE = (
    "Rescued terms are non-significant enrichment terms that pass a two-step "
    "cascade. Step 1 is semantic: GO terms use Wang similarity within each "
    "namespace (>= 0.70, the clusterProfiler simplify() redundancy cut); KEGG "
    "pathways use MedCPT cosine over name+description text embeddings (>= 0.844, "
    "the random-background p95). Step 2 is gene-level: the DAVID kappa statistic "
    "on the DEG list measures concordance of gene membership with a semantic "
    "anchor (kappa > 0.35, sharing >= 3 genes). Kappa corrects for chance "
    "agreement, avoiding broad terms being recalled merely by size. Each rescued "
    "term is reported with the genes it contributes beyond the significant set "
    "(n_new_genes); that field informs downstream weighting but does not gate "
    "selection. These are exploratory extensions of existing themes requiring "
    "independent validation, not standalone discoveries."
)


# ===========================================================================
# GO-enrichment helpers (re-exported for test harnesses)
# ===========================================================================
def _percentile(values: list[float], percentile: float) -> float:
    if not values:
        return 0.0
    ordered = sorted(values)
    position = (len(ordered) - 1) * percentile
    lower = int(position)
    upper = min(lower + 1, len(ordered) - 1)
    fraction = position - lower
    return float(ordered[lower] + (ordered[upper] - ordered[lower]) * fraction)


def _bh_adjust(pvalues: list[float]) -> list[float]:
    """Benjamini–Hochberg FDR adjustment (re-exported for test harnesses)."""
    if not pvalues:
        return []
    count = len(pvalues)
    ordered = sorted(range(count), key=lambda index: (pvalues[index], index))
    adjusted = [1.0] * count
    running = 1.0
    for rank_index in range(count - 1, -1, -1):
        original_index = ordered[rank_index]
        rank = rank_index + 1
        running = min(running, float(pvalues[original_index]) * count / rank)
        adjusted[original_index] = min(1.0, running)
    return adjusted


def _coerce_ontology(ontology, obo_path=None) -> Ontology | None:
    """Return a gosim Ontology, accepting one, an OBO path, or a legacy object."""
    if isinstance(ontology, Ontology):
        return ontology
    if ontology is not None and getattr(ontology, "source_path", None):
        try:
            return Ontology.from_obo(ontology.source_path)
        except OSError:
            return None
    if obo_path:
        try:
            return Ontology.from_obo(obo_path)
        except OSError:
            return None
    return None


def _namespace_of(ontology: Ontology, term_id: str) -> str | None:
    info = ontology.terms.get(term_id) if term_id else None
    return info.get("namespace") if info else None


def _build_term_to_genes(
    gene_go_csv: str | Path, ontology: Ontology
) -> tuple[dict[str, set[str]], set[str], int]:
    """Build propagated ``term -> set(gene)`` from a ``go_id,gene_id`` CSV.

    Annotations are propagated up the ontology via is_a / part_of only (true
    path rule), so ``A(t)`` matches the enrichment background ``term_size``.
    Re-exported for test harnesses that compute marginal enrichment. Returns
    ``(term_to_genes, annotated_gene_set, invalid_row_count)``.
    """
    gene_to_terms: dict[str, set[str]] = defaultdict(set)
    invalid = 0
    with Path(gene_go_csv).open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        for row in reader:
            gene_id = str(row.get("gene_id") or "").strip()
            go_id = ontology.canonical_id(str(row.get("go_id") or "").strip())
            if not gene_id or go_id is None:
                invalid += 1
                continue
            gene_to_terms[gene_id].add(go_id)

    term_to_genes: dict[str, set[str]] = defaultdict(set)
    for gene_id, directs in gene_to_terms.items():
        seen: set[str] = set()
        stack = list(directs)
        while stack:
            current = stack.pop()
            if current in seen:
                continue
            seen.add(current)
            for parent_id, relation in ontology.parents.get(current, {}).items():
                parent = ontology.canonical_id(parent_id) or parent_id
                if relation in PROPAGATE_RELS and parent not in seen:
                    stack.append(parent)
        for term_id in seen:
            term_to_genes[term_id].add(gene_id)
    return dict(term_to_genes), set(gene_to_terms), invalid


# ===========================================================================
# Kappa statistic (DAVID Functional Annotation Clustering)
# ===========================================================================
def kappa_stat(hits_c: set[str], hits_s: set[str], N: int) -> float:
    """DAVID kappa over the DEG list ``N``.

    Builds the 2×2 contingency table on ``N`` (the user gene list, NOT the whole
    genome — using the genome makes ``d`` huge, ``Po -> 1`` and the 0.35 cut
    meaningless)::

        a = |hits(c) ∩ hits(s)|     b = |hits(c)| - a
        c'= |hits(s)| - a           d = N - a - b - c'
        Po = (a + d) / N
        Pe = [(a+b)(a+c') + (c'+d)(b+d)] / N**2
        k  = (Po - Pe) / (1 - Pe)
    """
    if N <= 0:
        return 0.0
    a = len(hits_c & hits_s)
    b = len(hits_c) - a
    c = len(hits_s) - a
    d = N - a - b - c
    if d < 0:  # defensive: hits ⊆ G keeps d >= 0 in practice
        d = 0
    po = (a + d) / N
    pe = ((a + b) * (a + c) + (c + d) * (b + d)) / (N * N)
    denom = 1.0 - pe
    if denom <= 0:
        return 0.0
    return (po - pe) / denom


# ===========================================================================
# MedCPT text encoder — moved to sibling medcpt.py (shared with enrich.py).
# KEGG text-map loading (the embed-text source for that encoder) stays here.
# ===========================================================================
def load_kegg_text_map(csv_path: str | Path) -> dict[str, str]:
    """Load ``ko_id -> embed_text`` from a ``kegg_*.csv`` keyed by ``map_id``.

    The CSV's ``embed_text`` column is already ``"{name}. {description}"`` with
    the species suffix stripped and a BRITE/class fallback when the description
    is empty — exactly the §2.2 construction the 0.844 cut is bound to. The
    ``map_id`` (``map00940``) is rekeyed to the KO id (``ko00940``) so result
    records (which carry ``ko`` natives) look up directly.
    """
    text_map: dict[str, str] = {}
    with Path(csv_path).open(encoding="utf-8-sig", newline="") as handle:
        for row in csv.DictReader(handle):
            map_id = (row.get("map_id") or "").strip()
            if not map_id:
                continue
            digits = "".join(ch for ch in map_id if ch.isdigit())
            if len(digits) < 5:
                continue
            ko_id = "ko" + digits[-5:]
            text = (row.get("embed_text") or "").strip()
            if not text:
                name = (row.get("name") or "").strip()
                desc = (row.get("description") or "").strip()
                cls = (row.get("class") or "").strip()
                fallback = desc or (cls.split(";")[-1].strip() if cls else "")
                text = f"{name}. {fallback}".strip(". ").strip() if fallback else name
            if text:
                text_map[ko_id] = text
    return text_map


# ===========================================================================
# Cascade core: semantic gate -> kappa gate -> evidence assembly
# ===========================================================================
def _hits_of(term: dict) -> set[str]:
    """Candidate / significant term hits = its ``genes`` list (already DEG hits)."""
    return set(term.get("genes") or [])


def _term_pool_count(term: dict) -> int:
    size = term.get("intersection_size")
    if size is None:
        return len(term.get("genes") or [])
    try:
        return int(size)
    except (TypeError, ValueError):
        return len(term.get("genes") or [])


def _select_kappa_anchor(
    cand_hits: set[str],
    anchored: list[tuple[dict, set[str], float]],
    *,
    N: int,
    min_shared: int,
    kappa_cut: float,
) -> tuple[dict | None, float, int, float, bool]:
    """Pick the kappa-best anchor among ``anchored`` (sig_term, sig_hits, sim).

    Pairs sharing fewer than ``min_shared`` genes are skipped (no kappa power).
    Returns ``(anchor_term, kappa, n_shared, semantic_similarity, passed)``; the
    anchor is the κ-argmax (ties broken by higher semantic similarity) so every
    reported metric is about one coherent (candidate, anchor) pair.
    """
    best = None  # (kappa, sim, sig_term, n_shared)
    for sig_term, sig_hits, sim in anchored:
        shared = cand_hits & sig_hits
        if len(shared) < min_shared:
            continue
        k = kappa_stat(cand_hits, sig_hits, N)
        candidate = (k, sim, sig_term, len(shared))
        if best is None or (candidate[0], candidate[1]) > (best[0], best[1]):
            best = candidate
    if best is None:
        # Had semantic anchors but none with enough shared genes for kappa.
        return None, 0.0, 0, 0.0, False
    kappa, sim, sig_term, n_shared = best
    return sig_term, kappa, n_shared, sim, (kappa > kappa_cut)


def _assemble_rescued(
    cand: dict,
    anchor: dict,
    semantic_similarity: float,
    kappa: float,
    n_shared: int,
    e0_set: set[str],
    semantic_method: str,
) -> dict:
    """Build a rescued term record (base fields unchanged + rescue evidence)."""
    cand_hits = _hits_of(cand)
    new_genes = sorted(g for g in (cand.get("genes") or []) if g not in e0_set)
    overlap_ratio = (n_shared / len(cand_hits)) if cand_hits else 0.0
    term = dict(cand)
    term["significant"] = False  # rescue never flips significance (design §4.2)
    term["rescued"] = True
    term["rescue"] = {
        "anchor_native": anchor.get("native"),
        "anchor_name": anchor.get("name", ""),
        "semantic_method": semantic_method,
        "semantic_similarity": round(float(semantic_similarity), 4),
        "kappa": round(float(kappa), 4),
        "n_shared_with_anchor": int(n_shared),
        "n_new_genes": len(new_genes),
        "new_genes": new_genes,
        "overlap_ratio": round(float(overlap_ratio), 4),
    }
    return term


def _gate_and_assemble(
    cand_terms: list[dict],
    sig_terms: list[dict],
    sim_matrix: list[list],
    *,
    N: int,
    semantic_method: str,
    semantic_cut: float,
    kappa_cut: float,
    min_shared: int,
    e0_set: set[str],
    source_label: str,
) -> tuple[list[dict], list[dict], dict]:
    """Run the cascade on a precomputed ``cand × sig`` similarity matrix.

    ``sim_matrix[i]`` is candidate ``i``'s similarity row over the sig terms
    (None entries treated as 0). Returns ``(rescued_terms, candidate_statistics,
    funnel)`` where funnel counts ``{semantic, kappa}`` for this group.
    """
    rescued: list[dict] = []
    stats: list[dict] = []
    sig_hits_list = [_hits_of(s) for s in sig_terms]
    funnel = {"semantic": 0, "kappa": 0}

    for i, cand in enumerate(cand_terms):
        cand_hits = _hits_of(cand)
        row = sim_matrix[i] if sim_matrix and i < len(sim_matrix) else []
        max_sim = 0.0
        nearest = None
        anchored: list[tuple[dict, set[str], float]] = []
        for j, sig in enumerate(sig_terms):
            value = row[j] if j < len(row) else None
            sim = float(value) if value is not None else 0.0
            if nearest is None or sim > max_sim:
                max_sim, nearest = sim, sig
            if sim >= semantic_cut:
                anchored.append((sig, sig_hits_list[j], sim))

        stat = {
            "candidate_id": str(cand.get("native", "")),
            "source": source_label,
            "n_hits": len(cand_hits),
            "max_similarity": round(max_sim, 4) if max_sim else None,
            "nearest_anchor": (str(nearest.get("native", "")) if nearest else None),
            "anchor_set_size": len(anchored),
            "kappa": None,
            "anchor": None,
            "passed": False,
            "rejection_reasons": [],
        }

        if not anchored:
            stat["rejection_reasons"].append("no_semantic_anchor")
            stats.append(stat)
            continue
        funnel["semantic"] += 1

        anchor, kappa, n_shared, sem_sim, passed = _select_kappa_anchor(
            cand_hits, anchored, N=N, min_shared=min_shared, kappa_cut=kappa_cut
        )
        stat["kappa"] = round(kappa, 4) if anchor is not None else None
        stat["anchor"] = str(anchor.get("native", "")) if anchor else None
        if anchor is not None and passed:
            stat["passed"] = True
            rescued.append(
                _assemble_rescued(
                    cand, anchor, sem_sim, kappa, n_shared, e0_set, semantic_method
                )
            )
            funnel["kappa"] += 1
        else:
            stat["rejection_reasons"].append("kappa_below_threshold")
        stats.append(stat)

    return rescued, stats, funnel


def _empty_summary() -> dict:
    return {
        "pool_candidate_count": 0,
        "semantic_survivor_count": 0,
        "rescued_count": 0,
        "input_significant_count": 0,
        "input_candidate_count": 0,
        "N": 0,
        "e0_size": 0,
        "funnel": {"pool": 0, "semantic": 0, "kappa": 0},
        "rejection_breakdown": {},
        "skipped_reason": None,
    }


def _rejection_breakdown(candidate_statistics: list[dict]) -> dict[str, int]:
    counts: dict[str, int] = defaultdict(int)
    for stat in candidate_statistics:
        if stat.get("passed"):
            continue
        for reason in stat.get("rejection_reasons", []):
            counts[reason] += 1
    return dict(sorted(counts.items()))


def _result_skeleton(significant_count: int, candidate_count: int) -> dict:
    return {
        "pipeline_version": PIPELINE_VERSION,
        "rescued_terms": [],
        "candidate_statistics": [],
        "thresholds": {},
        "summary": _empty_summary(),
        "exploratory_notice": EXPLORATORY_NOTICE,
    }


# ===========================================================================
# GO rescue
# ===========================================================================
def run_go_rescue(
    sig_terms: Iterable[dict],
    nosig_terms: Iterable[dict],
    ontology,
    *,
    deg_list: Iterable[str],
    go_sim_cut: float = GO_SIM_CUT,
    kappa_cut: float = KAPPA_CUT,
    min_hits: int = MIN_HITS,
    min_shared: int = MIN_SHARED,
    obo_path: str | Path | None = None,
) -> dict:
    """v5 GO rescue: Wang semantic gate (per namespace) -> kappa gene gate.

    Parameters
    ----------
    sig_terms, nosig_terms
        gProfiler-style term dicts. Used fields: ``native`` (GO id), ``source``
        (BP/MF/CC), ``genes`` (DEG hits), ``intersection_size``.
    ontology
        A gosim ``Ontology`` (preferred), an OBO path, or a legacy object.
    deg_list
        The DEG list ``G``; ``N = |G|`` is the kappa universe (DAVID uses the
        user gene list, not the genome).
    """
    sig_terms = list(sig_terms)
    nosig_terms = list(nosig_terms)
    N = len(list(deg_list)) if deg_list is not None else 0
    result = _result_skeleton(len(sig_terms), len(nosig_terms))
    result["summary"]["input_significant_count"] = len(sig_terms)
    result["summary"]["input_candidate_count"] = len(nosig_terms)
    result["summary"]["N"] = N
    result["thresholds"] = {
        "go_sim_cut": go_sim_cut,
        "kappa_cut": kappa_cut,
        "min_hits": min_hits,
        "min_shared": min_shared,
        "kappa_universe_N": N,
    }

    ont = _coerce_ontology(ontology, obo_path)
    if ont is None:
        result["summary"]["skipped_reason"] = "ontology_unavailable"
        result["candidate_statistics"] = [
            {
                "candidate_id": str(t.get("native", "")),
                "source": t.get("source", ""),
                "passed": False,
                "rejection_reasons": ["ontology_unavailable"],
            }
            for t in nosig_terms
        ]
        return result

    # Load the precomputed Wang SV cache (DAG-only, dataset-independent; on a hit,
    # get_sv reuses it directly without recomputing).
    ensure_sv_cache_loaded(obo_path)

    # E0 = union of significant-term genes (GO side, design §4.5).
    e0_set: set[str] = set()
    for term in sig_terms:
        e0_set |= _hits_of(term)
    result["summary"]["e0_size"] = len(e0_set)

    def namespace_of(term: dict) -> str | None:
        source = term.get("source")
        if source in NAMESPACES:
            return source
        canonical = ont.canonical_id(str(term.get("native", "")))
        return _namespace_of(ont, canonical) if canonical else None

    # Group significant terms by namespace.
    sig_by_ns: dict[str, list[dict]] = defaultdict(list)
    for term in sig_terms:
        ns = namespace_of(term)
        if ns in NAMESPACES:
            sig_by_ns[ns].append(term)

    # Candidate pool: >= min_hits DEG genes; route by namespace.
    pool: list[dict] = []
    cand_by_ns: dict[str, list[dict]] = defaultdict(list)
    for term in nosig_terms:
        if _term_pool_count(term) >= min_hits:
            pool.append(term)
            ns = namespace_of(term)
            if ns in NAMESPACES:
                cand_by_ns[ns].append(term)
            else:
                result["candidate_statistics"].append(
                    {
                        "candidate_id": str(term.get("native", "")),
                        "source": term.get("source", ""),
                        "n_hits": _term_pool_count(term),
                        "max_similarity": None,
                        "nearest_anchor": None,
                        "anchor_set_size": 0,
                        "kappa": None,
                        "anchor": None,
                        "passed": False,
                        "rejection_reasons": ["no_namespace_or_invalid_go_id"],
                    }
                )
    result["summary"]["pool_candidate_count"] = len(pool)

    rescued_all: list[dict] = []
    funnel_total = {"semantic": 0, "kappa": 0}
    for ns in NAMESPACES:
        ns_sig = sig_by_ns.get(ns, [])
        ns_cand = cand_by_ns.get(ns, [])
        if not ns_cand:
            continue
        if not ns_sig:
            for term in ns_cand:
                result["candidate_statistics"].append(
                    {
                        "candidate_id": str(term.get("native", "")),
                        "source": ns,
                        "n_hits": _term_pool_count(term),
                        "max_similarity": None,
                        "nearest_anchor": None,
                        "anchor_set_size": 0,
                        "kappa": None,
                        "anchor": None,
                        "passed": False,
                        "rejection_reasons": ["no_significant_term_in_namespace"],
                    }
                )
            continue

        # Keep only terms with a valid canonical id (Wang needs real GO nodes).
        valid_sig = [(s, ont.canonical_id(str(s.get("native", "")))) for s in ns_sig]
        valid_sig = [(s, cid) for s, cid in valid_sig if cid]
        valid_cand = []
        for term in ns_cand:
            cid = ont.canonical_id(str(term.get("native", "")))
            if cid:
                valid_cand.append((term, cid))
            else:
                result["candidate_statistics"].append(
                    {
                        "candidate_id": str(term.get("native", "")),
                        "source": ns,
                        "n_hits": _term_pool_count(term),
                        "max_similarity": None,
                        "nearest_anchor": None,
                        "anchor_set_size": 0,
                        "kappa": None,
                        "anchor": None,
                        "passed": False,
                        "rejection_reasons": ["invalid_go_id"],
                    }
                )
        if not valid_cand or not valid_sig:
            continue

        sig_terms_ns = [s for s, _ in valid_sig]
        cand_terms_ns = [c for c, _ in valid_cand]
        sig_ids = [cid for _, cid in valid_sig]
        cand_ids = [cid for _, cid in valid_cand]

        rel_df = build_rel_df(ont, ont=ns)
        sim_matrix = wang_method(cand_ids, sig_ids, ns, rel_df)  # [n_cand][n_sig]

        rescued, stats, funnel = _gate_and_assemble(
            cand_terms_ns,
            sig_terms_ns,
            sim_matrix,
            N=N,
            semantic_method="wang",
            semantic_cut=go_sim_cut,
            kappa_cut=kappa_cut,
            min_shared=min_shared,
            e0_set=e0_set,
            source_label=ns,
        )
        rescued_all += rescued
        result["candidate_statistics"].extend(stats)
        funnel_total["semantic"] += funnel["semantic"]
        funnel_total["kappa"] += funnel["kappa"]

    _finalize(result, rescued_all, len(pool), funnel_total)
    return result


# ===========================================================================
# KEGG rescue
# ===========================================================================
def run_kegg_rescue(
    kegg_sig: Iterable[dict],
    kegg_nosig: Iterable[dict],
    *,
    deg_list: Iterable[str],
    kegg_text_map: dict[str, str] | None = None,
    medcpt_path: str | Path | None = None,
    encode_fn: Callable[[list[str]], np.ndarray] | None = None,
    cos_cut: float = KEGG_COS_CUT,
    kappa_cut: float = KAPPA_CUT,
    min_hits: int = MIN_HITS,
    min_shared: int = MIN_SHARED,
) -> dict:
    """v5 KEGG rescue: MedCPT cosine gate -> kappa gene gate.

    ``kegg_text_map`` (``ko_id -> "{name}. {description}"``) supplies the embed
    text; ``encode_fn`` lets a caller reuse an already-loaded MedCPT model, else
    one is loaded from ``medcpt_path``.
    """
    sig_terms = list(kegg_sig)
    nosig_terms = list(kegg_nosig)
    N = len(list(deg_list)) if deg_list is not None else 0
    result = _result_skeleton(len(sig_terms), len(nosig_terms))
    result["summary"]["input_significant_count"] = len(sig_terms)
    result["summary"]["input_candidate_count"] = len(nosig_terms)
    result["summary"]["N"] = N
    result["thresholds"] = {
        "kegg_cos_cut": cos_cut,
        "kappa_cut": kappa_cut,
        "min_hits": min_hits,
        "min_shared": min_shared,
        "kappa_universe_N": N,
    }

    e0_set: set[str] = set()
    for term in sig_terms:
        e0_set |= _hits_of(term)
    result["summary"]["e0_size"] = len(e0_set)

    pool = [t for t in nosig_terms if _term_pool_count(t) >= min_hits]
    result["summary"]["pool_candidate_count"] = len(pool)

    if not sig_terms:
        result["candidate_statistics"] = [
            {
                "candidate_id": str(t.get("native", "")),
                "source": "KEGG",
                "n_hits": _term_pool_count(t),
                "passed": False,
                "rejection_reasons": ["no_significant_term"],
            }
            for t in pool
        ]
        result["summary"]["skipped_reason"] = "no_significant_term"
        _finalize(result, [], len(pool), {"semantic": 0, "kappa": 0})
        return result
    if not pool:
        _finalize(result, [], 0, {"semantic": 0, "kappa": 0})
        return result

    text_map = kegg_text_map or {}

    def text_of(term: dict) -> str:
        native = str(term.get("native", ""))
        text = text_map.get(native)
        if text:
            return text
        name = (term.get("name") or "").strip()
        desc = (term.get("description") or "").strip()
        return f"{name}. {desc}".strip(". ").strip() if (name or desc) else native

    if encode_fn is None:
        if medcpt_path is None:
            result["summary"]["skipped_reason"] = "medcpt_unavailable"
            result["candidate_statistics"] = [
                {
                    "candidate_id": str(t.get("native", "")),
                    "source": "KEGG",
                    "passed": False,
                    "rejection_reasons": ["medcpt_unavailable"],
                }
                for t in pool
            ]
            _finalize(result, [], len(pool), {"semantic": 0, "kappa": 0})
            return result
        _medcpt = MedCPTEncoder(medcpt_path)
        encode_fn = lambda texts: _medcpt.encode(list(texts)).cpu().numpy()

    all_terms = list(sig_terms) + list(pool)
    embeddings = encode_fn([text_of(t) for t in all_terms])
    sig_emb = embeddings[: len(sig_terms)]
    cand_emb = embeddings[len(sig_terms):]
    cos = cand_emb @ sig_emb.T  # (n_cand, n_sig)
    sim_matrix = cos.tolist() if cos.ndim == 2 else []

    rescued, stats, funnel = _gate_and_assemble(
        pool,
        sig_terms,
        sim_matrix,
        N=N,
        semantic_method="medcpt",
        semantic_cut=cos_cut,
        kappa_cut=kappa_cut,
        min_shared=min_shared,
        e0_set=e0_set,
        source_label="KEGG",
    )
    result["candidate_statistics"] = stats
    _finalize(result, rescued, len(pool), funnel)
    return result


def _finalize(result: dict, rescued: list[dict], pool_count: int, funnel: dict) -> None:
    result["rescued_terms"] = rescued
    result["summary"]["pool_candidate_count"] = pool_count
    result["summary"]["semantic_survivor_count"] = funnel["semantic"]
    result["summary"]["rescued_count"] = len(rescued)
    result["summary"]["funnel"] = {"pool": pool_count, **funnel}
    result["summary"]["rejection_breakdown"] = _rejection_breakdown(
        result["candidate_statistics"]
    )


# ===========================================================================
# Output assembly (gProfiler-isomorphic JSON arrays)
# ===========================================================================
def _rescue_sort_key(term: dict) -> tuple[float, float]:
    evidence = term.get("rescue") or {}
    return (float(evidence.get("kappa") or 0.0), float(evidence.get("semantic_similarity") or 0.0))


def build_merged(sig_terms: Iterable[dict], rescued_terms: Iterable[dict]) -> list[dict]:
    """``sig`` (original order, tagged ``rescued: False``) + rescued (sorted).

    Significant records keep their base fields and gain only ``"rescued": False``
    (no ``rescue`` key), so downstream splits on a single flag. Rescued records
    are appended sorted by kappa desc, then semantic_similarity desc (§4.4).
    """
    merged: list[dict] = []
    seen: set[str] = set()
    for term in sig_terms:
        native = str(term.get("native", ""))
        if native in seen:
            continue
        seen.add(native)
        record = dict(term)
        record["rescued"] = False
        merged.append(record)
    for term in sorted(rescued_terms, key=_rescue_sort_key, reverse=True):
        merged.append(term)
    return merged


def write_rescue_outputs(
    out_dir: str | Path,
    *,
    go_sig: Iterable[dict],
    go_rescued: Iterable[dict],
    kegg_sig: Iterable[dict],
    kegg_rescued: Iterable[dict],
    write_audit: bool = False,
    go_audit: dict | None = None,
    kegg_audit: dict | None = None,
) -> dict[str, Path]:
    """Write the four design §4.1 files (plus optional audit) as JSON arrays."""
    import json

    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    go_sig = list(go_sig)
    kegg_sig = list(kegg_sig)
    go_rescued = list(go_rescued)
    kegg_rescued = list(kegg_rescued)
    go_merged = build_merged(go_sig, go_rescued)
    kegg_merged = build_merged(kegg_sig, kegg_rescued)

    paths = {
        "go_rescued_terms": out_dir / "go_rescued_terms.json",
        "kegg_rescued_terms": out_dir / "kegg_rescued_terms.json",
        "go_merged_terms": out_dir / "go_merged_terms.json",
        "kegg_merged_terms": out_dir / "kegg_merged_terms.json",
    }
    arrays = {
        paths["go_rescued_terms"]: sorted(go_rescued, key=_rescue_sort_key, reverse=True),
        paths["kegg_rescued_terms"]: sorted(kegg_rescued, key=_rescue_sort_key, reverse=True),
        paths["go_merged_terms"]: go_merged,
        paths["kegg_merged_terms"]: kegg_merged,
    }
    for path, payload in arrays.items():
        with path.open("w", encoding="utf-8") as handle:
            json.dump(payload, handle, indent=2, ensure_ascii=False)
    if write_audit:
        if go_audit is not None:
            with (out_dir / "go_rescue_audit.json").open("w", encoding="utf-8") as handle:
                json.dump(go_audit, handle, indent=2, ensure_ascii=False, default=str)
        if kegg_audit is not None:
            with (out_dir / "kegg_rescue_audit.json").open("w", encoding="utf-8") as handle:
                json.dump(kegg_audit, handle, indent=2, ensure_ascii=False, default=str)
    return paths
