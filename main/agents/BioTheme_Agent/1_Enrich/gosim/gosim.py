"""Python port of goSim (including the Wang method and IC methods: Resnik / Lin / Rel).

Corresponds to GOSemSim R/goSim.R:
    goSim <- function(GOID1, GOID2, semData, measure="Wang") {
        res <- termSim(GOID1, GOID2, semData, method=measure)
        res <- as.numeric(res)
        return(round(res, digits = 3))
    }

Supported measures: "Wang" / "Resnik" / "Lin" / "Rel" (Schlicker).
IC methods require information-content data: build with
 godata(..., annotations=..., compute_ic=True).
"""

import math

from . import wang as _wang
from . import ic as _ic
from .ontology import Ontology, build_rel_df, compute_ic as _compute_ic, ROOT_TERM


class SemData:
    """Lightweight context required for semantic similarity (corresponds to R's semData).

    attributes
    ----------
    ont : str  namespace ("BP"/"CC"/"MF")
    rel_df : list of (id, relationship, parent, ontology)
    ic : dict or None       raw IC (term_id -> IC); not needed by the Wang method
    mic : float or None     maximum raw IC (needed by the Rel formula's exponential term)
    ancestors : dict or None term_id -> set(ancestors, including self)
    root_term : str or None namespace root node
    """

    def __init__(self, ont, rel_df, ic=None, mic=None, ancestors=None, root_term=None):
        self.ont = ont
        self.rel_df = rel_df
        self.ic = ic
        self.mic = mic
        self.ancestors = ancestors
        self.root_term = root_term


def godata(obo_path, ont="MF", annotations=None, compute_ic=False):
    """Build the SemData required for computation from an OBO file (corresponds to R's godata()).

    Parameters
    ----------
    obo_path : str  path to go-basic.obo
    ont : str       namespace
    annotations : iterable of term_id, optional
        Flat list of annotated terms; used to compute IC only when compute_ic=True.
    compute_ic : bool
        If True and annotations are provided, computes IC / mic / ancestors.

    Returns
    -------
    SemData
    """
    ontology = Ontology.from_obo(obo_path)
    rel_df = build_rel_df(ontology, ont=ont)

    ic = None
    mic = None
    ancestors = None
    root_term = ROOT_TERM.get(ont)

    if compute_ic:
        if annotations is None:
            raise ValueError("compute_ic=True requires annotations (a list of annotated terms)")
        ic = _compute_ic(ontology, annotations, ont)
        finite = [v for v in ic.values() if v is not None and not math.isinf(v) and not math.isnan(v)]
        mic = max(finite) if finite else None
        ancestors = {t: ontology.ancestors(t) for t in ontology.terms_of(ont)}

    return SemData(ont=ont, rel_df=rel_df, ic=ic, mic=mic,
                   ancestors=ancestors, root_term=root_term)


def _as_list(x):
    """Normalize a scalar/vector into a list (mirrors R's vectorization of term1/term2)."""
    if isinstance(x, (list, tuple)):
        return list(x)
    return [x]


def term_sim(term1, term2, semdata, method="Wang"):
    """Computation engine (corresponds to the Wang / IC branches of R/termSim.R).

    Returns an n1 x n2 similarity matrix (list of list).
    """
    t1 = _as_list(term1)
    t2 = _as_list(term2)

    if method == "Wang":
        return _wang.wang_method(t1, t2, semdata.ont, semdata.rel_df)
    if method in ("Resnik", "Lin", "Rel", "Jiang"):
        return _ic.ic_method(t1, t2, semdata, method)
    raise NotImplementedError(
        "This port implements Wang / Resnik / Lin / Rel; got method=%r." % method
    )


def go_sim(goid1, goid2, semdata, measure="Wang"):
    """Semantic similarity of two GO terms (corresponds to R/goSim.R).

    Parameters
    ----------
    goid1, goid2 : str  GO IDs (scalars)
    semdata : SemData
    measure : str  similarity method, default "Wang"; also supports "Resnik"/"Lin"/"Rel"

    Returns
    -------
    float or None  rounded to 3 decimals; None when the terms are not comparable
                   (corresponds to R's NA)
    """
    res = term_sim(goid1, goid2, semdata, method=measure)
    # Corresponds to R: as.numeric(res) extracts the value of the 1x1 matrix
    val = res[0][0]
    if val is None:
        return None
    return round(val, 3)
