"""OBO parsing, relation table (rel_df) construction, and information content (IC)
computation for the GO ontology.

Corresponds to GOSemSim:
  - R/utilities.R      (getParents / getAncestors / prepare_relation_df)
  - R/WangMethod.R     (get_rel_df: turns the ontology into (id, relationship, parent, Ontology) rows)
  - R/computeIC.R      (computeIC: raw IC = -ln(p), p = cnt/total, cnt = direct + descendant propagation)

Design goal: pure standard library, no R/Bioconductor dependency. Serves both
the Wang method (parents/rel_df) and the IC methods (ancestors / offspring /
compute_ic).
"""

import math
from collections import defaultdict

# GO namespace short name -> OBO namespace string
NAMESPACE_MAP = {
    "BP": "biological_process",
    "CC": "cellular_component",
    "MF": "molecular_function",
}
NAMESPACE_REV = {v: k for k, v in NAMESPACE_MAP.items()}

# Root node of each namespace (set to 0 after IC normalization; corresponds to C++ normIcMap[root]=0)
ROOT_TERM = {
    "BP": "GO:0008150",
    "CC": "GO:0005575",
    "MF": "GO:0003674",
}


class Ontology:
    """Lightweight representation of the GO ontology.

    attributes
    ----------
    terms : dict
        term_id -> {"namespace": "BP"/"CC"/"MF", "name": str, "obsolete": bool}
    parents : dict
        term_id -> {parent_id: relation}   relation ∈ {is_a, part_of, regulates, ...}
    """

    def __init__(self):
        self.terms = {}
        self.parents = {}
        self.alt_ids = {}

    # ---------------------------------------------------------------- build
    def add_term(self, term_id, namespace, name="", obsolete=False):
        self.terms.setdefault(
            term_id, {"namespace": namespace, "name": name, "obsolete": obsolete}
        )
        self.parents.setdefault(term_id, {})

    def add_parent(self, term_id, parent_id, relation):
        self.parents.setdefault(term_id, {})[parent_id] = relation
        self.parents.setdefault(parent_id, {})

    def add_alt_id(self, alt_id, term_id):
        self.alt_ids[alt_id] = term_id

    def canonical_id(self, term_id):
        if term_id in self.terms and not self.terms[term_id].get("obsolete", False):
            return term_id
        canonical = self.alt_ids.get(term_id)
        if canonical and not self.terms.get(canonical, {}).get("obsolete", False):
            return canonical
        return None

    # ------------------------------------------------- Closures (ancestors/offspring)
    def ancestors(self, term_id):
        """Return the set of all ancestors of term_id (including self). Corresponds to GOMFANCESTOR etc."""
        if term_id not in self.terms:
            return set()
        seen = set()
        stack = [term_id]
        while stack:
            cur = stack.pop()
            if cur in seen:
                continue
            seen.add(cur)
            for p in self.parents.get(cur, {}):
                if p not in seen:
                    stack.append(p)
        return seen

    def offspring(self, term_id):
        """Return the set of all offspring of term_id (including self). Corresponds to GOMFOFFSPRING etc."""
        if not hasattr(self, "_children"):
            self._children = defaultdict(set)
            for child, pmap in self.parents.items():
                for p in pmap:
                    self._children[p].add(child)
        seen = set()
        stack = [term_id]
        while stack:
            cur = stack.pop()
            if cur in seen:
                continue
            seen.add(cur)
            for c in self._children.get(cur, ()):
                if c not in seen:
                    stack.append(c)
        return seen

    def terms_of(self, ont):
        """Return all term ids in the given namespace. Corresponds to gotbl$Ontology == ont."""
        return [
            term_id
            for term_id, info in self.terms.items()
            if info["namespace"] == ont and not info.get("obsolete", False)
        ]

    # ---------------------------------------------------- Relation table (rel_df)
    def relation_df(self, ont=None):
        """Build a list of (id, relationship, parent, ontology) rows.

        Corresponds to R's get_rel_df(): takes each term's direct parent relations.
        Relationships are normalized into is_a / part_of / other
        (everything else, e.g. regulates / negatively_regulates, becomes other,
        matching GOSemSim behavior).
        """
        rows = []
        for term_id, pmap in self.parents.items():
            info = self.terms.get(term_id)
            if info is None:
                continue
            ns = info["namespace"]
            if ont is not None and ns != ont:
                continue
            for parent_id, rel in pmap.items():
                rel_norm = _normalize_relation(rel)
                rows.append((term_id, rel_norm, parent_id, ns))
        return rows

    # ---------------------------------------------------------- OBO parsing
    _OBO_INPROC: dict = {}  # abspath -> Ontology; de-duplicates repeated per-ns calls of gosim.godata in-process

    @classmethod
    def from_obo(cls, path):
        """Parse a standard GO OBO file (go-basic.obo etc.).

        Results are cached on disk by OBO sha256 + in-process (gosim.godata's
        repeated calls for BP/MF/CC parse only once).
        """
        import os as _os
        apath = _os.path.abspath(str(path))
        hit = cls._OBO_INPROC.get(apath)
        if hit is not None:
            return hit
        from .obo_cache import load_or_build
        ont = load_or_build("ontology", apath, lambda: cls._parse_obo(apath))
        cls._OBO_INPROC[apath] = ont
        return ont

    @classmethod
    def _parse_obo(cls, path):
        """Actual OBO parsing (the original from_obo body)."""
        ont = cls()
        cur = None
        cur_id = None
        cur_ns = None
        cur_name = None
        cur_obs = False
        cur_alt_ids = []
        with open(path, "r", encoding="utf-8") as fh:
            for line in fh:
                line = line.rstrip("\n")
                if line == "[Term]" or line == "[Typedef]":
                    # flush previous term
                    if cur == "[Term]" and cur_id is not None:
                        ont.add_term(cur_id, cur_ns, cur_name, cur_obs)
                        for alt_id in cur_alt_ids:
                            ont.add_alt_id(alt_id, cur_id)
                    cur = line
                    cur_id, cur_ns, cur_name, cur_obs = None, None, "", False
                    cur_alt_ids = []
                    continue
                if cur != "[Term]":
                    continue
                if line == "":
                    continue
                if ":" not in line:
                    continue
                key, _, val = line.partition(":")
                key = key.strip()
                val = val.strip()
                if key == "id":
                    cur_id = val
                elif key == "alt_id":
                    cur_alt_ids.append(val)
                elif key == "name":
                    cur_name = val
                elif key == "namespace":
                    cur_ns = NAMESPACE_REV.get(val, val)
                elif key == "is_a":
                    # e.g.: GO:0008150 ! biological_process
                    pid = val.split(" ")[0].split("!")[0].strip()
                    if cur_id and pid:
                        ont.add_parent(cur_id, pid, "is_a")
                elif key == "relationship":
                    # e.g.: part_of GO:0008150 ! biological_process
                    parts = val.split("!")
                    rel_and_pid = parts[0].strip().split()
                    if len(rel_and_pid) >= 2:
                        rel = rel_and_pid[0]
                        pid = rel_and_pid[1]
                        ont.add_parent(cur_id, pid, rel)
                elif key == "is_obsolete":
                    cur_obs = val.lower() == "true"
            # flush last
            if cur == "[Term]" and cur_id is not None:
                ont.add_term(cur_id, cur_ns, cur_name, cur_obs)
                for alt_id in cur_alt_ids:
                    ont.add_alt_id(alt_id, cur_id)
        return ont


def _normalize_relation(rel):
    """Normalize an OBO relation into is_a / part_of / other.

    Corresponds to the relation-name normalization inside WangMethod.R getSV:
      "isa" / "is a" -> "is_a"
      "part of"      -> "part_of"
      anything else  -> "other"
    """
    r = rel.strip().lower()
    if r in ("is_a", "isa", "is a"):
        return "is_a"
    if r in ("part_of", "part of"):
        return "part_of"
    return "other"


def build_rel_df(ontology, ont=None):
    """Build the rel_df required by the Wang method (equivalent to R's get_rel_df / ensure_gotbl_cached).

    Parameters
    ----------
    ontology : Ontology
    ont : str or None
        Namespace ("BP"/"CC"/"MF"). None includes all namespaces.

    Returns
    -------
    list of (id, relationship, parent, ontology)
    """
    return ontology.relation_df(ont=ont)


# ----------------------------------------------------------- IC computation
def compute_ic(ontology, annotations, ont):
    """Compute the information content (IC) of GO terms.

    Corresponds to GOSemSim computeIC():
      - goAnno$GO is expanded into the frequency table gocount (direct annotation counts)
      - each term's count = direct count + sum of direct counts over all descendants
        (descendant propagation)
      - p = cnt / sum(gocount)
      - IC = -log(p)   (natural logarithm)

    Parameters
    ----------
    ontology : Ontology
    annotations : iterable of term_id
        Flat list of annotated terms (one entry per gene-term pair, matching
        R's goAnno$GO).
        Note: no ancestor propagation is done here; propagation is handled by
        descendant counting (consistent with GOSemSim).
    ont : str
        Namespace "BP"/"CC"/"MF"

    Returns
    -------
    dict : term_id -> IC (float; unannotated terms with no propagated descendant
        counts are math.inf)
    """
    goids = set(ontology.terms_of(ont))

    # Direct counts
    gocount = defaultdict(int)
    for t in annotations:
        if t in goids:
            gocount[t] += 1

    total = sum(gocount.values())
    if total == 0:
        # No annotations at all; IC is undefined (Inf in R, skipped in C++)
        return {t: math.inf for t in goids}

    # Offspring index: term -> list of term ids among its offspring that belong to
    # this namespace (excluding self)
    offspring_idx = {}
    for t in goids:
        off = ontology.offspring(t) & goids
        offspring_idx[t] = [x for x in off if x != t]

    ic = {}
    for t in goids:
        desc_sum = sum(gocount.get(d, 0) for d in offspring_idx[t])
        cnt = gocount.get(t, 0) + desc_sum
        p = cnt / total
        ic[t] = -math.log(p) if p > 0 else math.inf
    return ic
