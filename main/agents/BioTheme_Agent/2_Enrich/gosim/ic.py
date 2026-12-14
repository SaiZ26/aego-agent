"""Information-content (IC) based GO semantic similarity: Resnik / Lin / Schlicker(Rel).

Corresponds to GOSemSim:
  - R/computeIC.R      (computeIC: raw IC = -ln(p))
  - src/ICmethod.cpp   (infoContentMethod_cpp: normalized IC + MICA + four formulas)

Implementation strictly mirrors the C++:
  - Normalized IC = raw IC / mic (mic = maximum raw IC); root nodes set to 0;
    all values fall in [0,1]
  - MICA = the common ancestor with the maximum normalized IC
  - Resnik = mica
  - Lin    = 2*mica / (ic1 + ic2)
  - Rel    = 2*mica / (ic1 + ic2) * (1 - exp(-mica * mic))
             (where mica*mic == raw IC; the exp term uses the raw IC, matching
             Schlicker's original paper)

The Jiang formula is of the same family and only a few lines, so it is provided
as well (not mandatory).
"""

import math

from .ontology import ROOT_TERM


# ----------------------------------------------------- Normalization and MICA
def _normalize_ic(ic, mic, ont):
    """Corresponds to the C++: skip NA/Inf, norm = raw/mic, root and 'all' set to 0."""
    norm = {}
    for t, v in ic.items():
        if v is None or math.isinf(v) or math.isnan(v):
            continue
        norm[t] = v / mic
    root = ROOT_TERM.get(ont, "all")
    norm[root] = 0.0
    norm["all"] = 0.0
    return norm


def _mica(norm, anc1, anc2):
    """The common ancestor with the maximum normalized IC (corresponds to the C++ MICA)."""
    common = anc1 & anc2
    best = 0.0
    for t in common:
        v = norm.get(t)
        if v is not None and v > best:
            best = v
    return best


# --------------------------------------------------- Single-pair term similarity
def ic_pair(id1, id2, norm, ancestors, mic, method):
    """IC similarity of two GO terms (scalar).

    Parameters
    ----------
    id1, id2 : str
    norm : dict  term_id -> normalized IC (output of _normalize_ic)
    ancestors : dict  term_id -> set(ancestors, including self)
    mic : float  maximum raw IC (the normalization denominator; also used by the
        Rel formula's exponential term)
    method : {"Resnik","Lin","Rel"}  ("Jiang" also accepted)

    Returns
    -------
    float or None  (None when either term has no valid IC, corresponding to the
        C++ NA)
    """
    if method not in ("Resnik", "Lin", "Rel", "Jiang"):
        raise ValueError("Unknown IC method: %s" % method)

    a1 = norm.get(id1)
    a2 = norm.get(id2)
    # Corresponds to the C++: if either normalized IC == 0, the whole row/column is NA
    if a1 is None or a2 is None or a1 == 0 or a2 == 0:
        return None

    mica = _mica(norm, ancestors.get(id1, set()), ancestors.get(id2, set()))

    if method == "Resnik":
        return mica
    if method == "Lin":
        return 2 * mica / (a1 + a2)
    if method == "Jiang":
        return max(0.0, 1.0 - (-2 * mica + a1 + a2))
    if method == "Rel":
        # mica*mic == raw IC; exp(-mica*mic) == the term occurrence probability
        return 2 * mica / (a1 + a2) * (1 - math.exp(-mica * mic))
    raise ValueError("Unknown IC method: %s" % method)


# --------------------------------------------------- Term-set similarity matrix
def ic_method(t1, t2, semdata, method):
    """n1 x n2 IC similarity matrix (corresponds to the C++ infoContentMethod_cpp output).

    Parameters
    ----------
    t1, t2 : list of str
    semdata : SemData  must carry ic / mic / ancestors (built with compute_ic=True)
    method : str

    Returns
    -------
    list of list of float/None
    """
    if semdata.ic is None or semdata.mic is None or semdata.ancestors is None:
        raise RuntimeError(
            "IC methods require information-content data: build SemData with "
            "godata(..., annotations=..., compute_ic=True)"
        )
    norm = _normalize_ic(semdata.ic, semdata.mic, semdata.ont)
    n1, n2 = len(t1), len(t2)
    return [
        [ic_pair(t1[i], t2[j], norm, semdata.ancestors, semdata.mic, method)
         for j in range(n2)]
        for i in range(n1)
    ]


# --------------------------------------------------- Three named methods
# The following functions expose Resnik / Lin / Schlicker(Rel) directly for
# convenient standalone calls.
def resnik(id1, id2, semdata):
    """Resnik similarity (scalar)."""
    return ic_pair_first(id1, id2, semdata, "Resnik")


def lin(id1, id2, semdata):
    """Lin similarity (scalar)."""
    return ic_pair_first(id1, id2, semdata, "Lin")


def rel(id1, id2, semdata):
    """Schlicker's (Rel) similarity (scalar)."""
    return ic_pair_first(id1, id2, semdata, "Rel")


def ic_pair_first(id1, id2, semdata, method):
    """Compute a single-pair IC similarity from an existing semdata (internal helper)."""
    norm = _normalize_ic(semdata.ic, semdata.mic, semdata.ont)
    return ic_pair(id1, id2, norm, semdata.ancestors, semdata.mic, method)
