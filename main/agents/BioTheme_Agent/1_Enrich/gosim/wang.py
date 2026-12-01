"""Python port of the Wang semantic similarity method.

Corresponds to GOSemSim R/WangMethod.R, converted function by function:
  - wangMethod        <- wangMethod(t1, t2, ont)
  - wangMethod_internal <- wangMethod_internal(ID1, ID2, ont)
  - getSV             <- getSV(ID, ont, rel_df)
  - get_rel_df        <- get_rel_df(ont)  (see ontology.build_rel_df)

Depends on ontology.build_rel_df / Ontology.from_obo to supply rel_df.
"""

import hashlib
import json
import os
import pickle

# Wang edge weights: is_a=0.8, part_of=0.6, everything else (other)=0.7
# Matches the weight vector in R/WangMethod.R getSV
WANG_WEIGHTS = {"is_a": 0.8, "part_of": 0.6, "other": 0.7}

# GO's virtual root node (Wang uses "all" for GO)
TOP_NODE = "all"

# Wang is a pure DAG method (no IC / no annotation frequencies): SV(term, namespace)
# depends only on the OBO, dataset-independent.
# In-process cache (term, ont)->{ancestor: SV}, plus on-disk persistence to
# main/species/wang_sv_cache/ for cross-dataset reuse.
_SV_CACHE: dict = {}
_NS_INDEX: dict = {}      # ont -> {child: [(relation, parent), ...]} (built once per ns, avoids re-filtering rel_df per term)
_LOADED_OBO_KEY = None    # sha256 of the OBO whose cache is loaded, prevents duplicate loads


def _children_index(ont, rel_df):
    """(Cached) build a per-namespace child -> [(relation, parent)] index, once.

    Replaces the repeated [r for r in rel_df if r[3]==ont] scans that the
    original get_sv performed on every call.
    """
    idx = _NS_INDEX.get(ont)
    if idx is not None:
        return idx
    idx = {}
    for tid, rn, pid, _o in rel_df:
        if _o != ont:
            continue
        r = rn.strip().lower()
        rn2 = ("is_a" if r in ("is_a", "isa", "is a")
               else "part_of" if r in ("part_of", "part of") else "other")
        idx.setdefault(tid, []).append((rn2, pid))
    _NS_INDEX[ont] = idx
    return idx


def get_sv(term_id, ont, rel_df, weight=None):
    """Compute the semantic value (SV) vector of a single GO term.

    Converted from getSV() in R/WangMethod.R:

        sv <- 1; names(sv) <- ID; allid <- ID
        idx <- which(rel_df[,1] %in% ID)
        while (length(idx) != 0) {
            p <- rel_df[idx,]; pid <- p$parent; allid <- c(allid, pid)
            sv <- c(sv, weight[p$relationship] * sv[p[,1]]); names(sv) <- allid
            idx <- which(rel_df[,1] %in% pid)
        }
        sv <- sv[!is.na(names(sv))]
        sv <- sv[!duplicated(names(sv))]          # keep first occurrence (closest ancestor, largest SV)
        if (!(ont %in% c("DO","MPO"))) sv[topNode] <- 0

    Parameters
    ----------
    term_id : str
    ont : str  namespace ("BP"/"CC"/"MF")
    rel_df : list of (id, relationship, parent, ontology)
        May contain multiple namespaces; this function filters by ont internally
        (consistent with R).
    weight : dict, optional  override of the default edge weights.

    Returns
    -------
    dict : ancestor_term -> SV (including self; plus TOP_NODE: 0)
    """
    if weight is None:
        weight = WANG_WEIGHTS
    use_cache = weight is None or weight == WANG_WEIGHTS

    ck = (term_id, ont)
    if use_cache:
        hit = _SV_CACHE.get(ck)
        if hit is not None:
            return hit

    if term_id == TOP_NODE:
        sv = {TOP_NODE: 1.0}
        if use_cache:
            _SV_CACHE[ck] = sv
        return sv

    # Reuse the per-ns child index (built once; no re-filtering of rel_df per term)
    children_of = _children_index(ont, rel_df)

    # sv as an ordered dict: write a name only on its first occurrence (mirrors !duplicated keep-first)
    sv = {}
    order = []

    def add(name, val):
        if name not in sv:
            sv[name] = val
            order.append(name)

    add(term_id, 1.0)

    frontier = [term_id]
    while frontier:
        nxt = []
        for cur in frontier:
            for rn, pid in children_of.get(cur, []):
                if pid not in sv:
                    w = weight.get(rn, weight["other"])
                    add(pid, w * sv[cur])
                if pid not in nxt:
                    nxt.append(pid)
        frontier = nxt

    # Finally append the virtual root TOP_NODE=0 (corresponds to sv[topNode] <- 0)
    if ont not in ("DO", "MPO"):
        if TOP_NODE not in sv:
            sv[TOP_NODE] = 0.0
            order.append(TOP_NODE)
        else:
            sv[TOP_NODE] = 0.0

    out = {k: sv[k] for k in order}
    if use_cache:
        _SV_CACHE[ck] = out
    return out


def _calc_sim(id1, id2, sv_list):
    """Corresponds to calc_sim() inside wangMethod in R."""
    if id1 == id2:
        return 1.0
    sv_a = sv_list[id1]
    sv_b = sv_list[id2]

    if not sv_a or all(v is None for v in sv_a.values()):
        return None
    if not sv_b or all(v is None for v in sv_b.values()):
        return None

    common = set(sv_a) & set(sv_b)
    if not common:
        return None

    num = sum(sv_a[k] for k in common) + sum(sv_b[k] for k in common)
    den = sum(sv_a.values()) + sum(sv_b.values())
    if den == 0:
        return None
    return num / den


def wang_method(t1, t2, ont, rel_df):
    """Wang similarity matrix over two sets of GO terms.

    Converted from wangMethod(t1, t2, ont) in R/WangMethod.R:
      - compute SV once for unique(c(t1,t2)) and cache it
      - call calc_sim pairwise
      - when t1==t2, fill symmetrically (upper triangle only)

    Parameters
    ----------
    t1, t2 : list of str  GO term vectors
    ont : str
    rel_df : list of (id, relationship, parent, ontology)

    Returns
    -------
    list of list of float/None  (n1 x n2 matrix, rows t1, columns t2)
    """
    t1 = list(t1)
    t2 = list(t2)
    n1, n2 = len(t1), len(t2)

    terms = list(dict.fromkeys(t1 + t2))  # unique, order-preserving
    sv_list = {term: get_sv(term, ont, rel_df) for term in terms}

    res = [[None] * n2 for _ in range(n1)]

    if t1 == t2:
        for i in range(n1):
            for j in range(i + 1):
                s = _calc_sim(t1[i], t2[j], sv_list)
                res[i][j] = s
                res[j][i] = s
    else:
        for j in range(n2):
            for i in range(n1):
                res[i][j] = _calc_sim(t1[i], t2[j], sv_list)

    return res


def wang_method_internal(id1, id2, ont, rel_df):
    """Wang similarity of two GO terms (scalar).

    Converted from wangMethod_internal(ID1, ID2, ont="BP") in R/WangMethod.R.
    Identical terms return 1; if either SV is all-NA, returns None (corresponds to NA).
    """
    if id1 == id2:
        return 1.0

    sv_a = get_sv(id1, ont, rel_df)
    sv_b = get_sv(id2, ont, rel_df)

    if not sv_a or all(v is None for v in sv_a.values()):
        return None
    if not sv_b or all(v is None for v in sv_b.values()):
        return None

    common = set(sv_a) & set(sv_b)
    if not common:
        return None

    num = sum(sv_a[k] for k in common) + sum(sv_b[k] for k in common)
    den = sum(sv_a.values()) + sum(sv_b.values())
    if den == 0:
        return None
    return num / den


# ===========================================================================
# Persistent Wang SV cache (DAG-only, dataset-independent; reused across
# datasets/processes) persisted to main/species/wang_sv_cache/{BP,MF,CC}.pkl + meta.json
# ===========================================================================
def _main_dir() -> str:
    """Locate the main/ directory.

    After the restructuring this file lives under
    main/agents/<Agent>/<step>/gosim/ (the old layout was two levels shallower);
    a fixed 4-level dirname would land on main/agents -- instead walk up the
    parent directories looking for main/ (a directory containing both species/
    and go_graph/), with a fallback preserving the old behavior."""
    cur = os.path.dirname(os.path.abspath(__file__))
    for _ in range(8):
        cur = os.path.dirname(cur)
        if (os.path.isdir(os.path.join(cur, "species"))
                and os.path.isdir(os.path.join(cur, "go_graph"))):
            return cur
    return os.path.dirname(os.path.dirname(os.path.dirname(
        os.path.dirname(os.path.abspath(__file__)))))


def wang_cache_dir() -> str:
    return os.path.join(_main_dir(), "species", "wang_sv_cache")


def default_obo_path() -> str:
    return os.path.join(_main_dir(), "go_graph", "go-basic.obo")


def _sha256_file(path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def ensure_sv_cache_loaded(obo_path=None) -> None:
    """Call once at process start: if the on-disk cache matches this OBO, load
    _SV_CACHE; otherwise skip loading (compute in place)."""
    global _LOADED_OBO_KEY
    if _LOADED_OBO_KEY is not None:
        return
    obo_path = obo_path or default_obo_path()
    cdir = wang_cache_dir()
    meta_path = os.path.join(cdir, "meta.json")
    if not os.path.isfile(meta_path) or not os.path.isfile(obo_path):
        return
    try:
        key = _sha256_file(obo_path)
    except OSError:
        return
    try:
        meta = json.loads(open(meta_path, encoding="utf-8").read())
    except (OSError, ValueError):
        return
    if meta.get("obo_sha256") != key:
        return  # the OBO changed; cache is stale
    for ns in ("BP", "MF", "CC"):
        p = os.path.join(cdir, f"{ns}.pkl")
        if not os.path.isfile(p):
            continue
        try:
            with open(p, "rb") as f:
                d = pickle.load(f)
            for term, sv in d.items():
                _SV_CACHE[(term, ns)] = sv
        except (OSError, pickle.UnpicklingError, EOFError):
            pass
    _LOADED_OBO_KEY = key
    print(f"[wang] SV cache loaded: {len(_SV_CACHE)} entries (from {cdir})", flush=True)


def save_sv_cache(obo_path=None) -> None:
    """Persist _SV_CACHE by namespace + write the metadata."""
    obo_path = obo_path or default_obo_path()
    cdir = wang_cache_dir()
    os.makedirs(cdir, exist_ok=True)
    by_ns = {"BP": {}, "MF": {}, "CC": {}}
    for (term, ont), sv in _SV_CACHE.items():
        if ont in by_ns:
            by_ns[ont][term] = sv
    for ns, d in by_ns.items():
        with open(os.path.join(cdir, f"{ns}.pkl"), "wb") as f:
            pickle.dump(d, f, protocol=pickle.HIGHEST_PROTOCOL)
    try:
        key = _sha256_file(obo_path)
    except OSError:
        key = None
    meta = {"obo_sha256": key, "weights": dict(WANG_WEIGHTS),
            "n": {ns: len(d) for ns, d in by_ns.items()}}
    with open(os.path.join(cdir, "meta.json"), "w", encoding="utf-8") as f:
        json.dump(meta, f, ensure_ascii=False, indent=2)
    print(f"[wang] SV cache saved: {len(_SV_CACHE)} entries -> {cdir} "
          f"(BP={len(by_ns['BP'])}, MF={len(by_ns['MF'])}, CC={len(by_ns['CC'])})", flush=True)


def build_full_cache(obo_path=None) -> None:
    """Pre-build the Wang SV for all GO terms and persist it (one-off, shared by all datasets)."""
    from .ontology import Ontology, build_rel_df
    obo_path = obo_path or default_obo_path()
    ont = Ontology.from_obo(obo_path)
    rel_df = build_rel_df(ont)  # all namespaces
    for ns in ("BP", "MF", "CC"):
        terms = ont.terms_of(ns)
        print(f"[wang] pre-building {ns}: {len(terms)} terms...", flush=True)
        for t in terms:
            get_sv(t, ns, rel_df)  # fills _SV_CACHE (index reuse)
    save_sv_cache(obo_path)
