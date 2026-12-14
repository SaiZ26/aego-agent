# -*- coding: utf-8 -*-
"""On-disk cache of OBO parse results (keyed by the OBO sha256).

The three parse products of go-basic.obo -- the networkx dag (load_go_dag), the
GOMetadata maps (load_obo_metadata), and the gosim Ontology (Ontology.from_obo)
-- are OBO-only and dataset-independent, but were re-parsed on every run
(regex/networkx/add_edge ~ a few seconds). They are pickled here to
main/species/obo_cache/<name>_<sha16>.pkl; on a hit the pickle is loaded and
parsing is skipped.
"""
import hashlib
import os
import pickle

_CACHE_DIR = None


def cache_dir() -> str:
    """main/species/obo_cache.

    After the restructuring, this file lives under
    main/agents/<Agent>/<step>/gosim/ (the old layout
    main/agents/Baseenricher/gosim/ was two levels shallower), so a fixed-level
    dirname no longer lands on main/ and the cache would be miswritten to
    main/agents/species/ -- instead, walk up the parent directories looking for
    main/ (a directory containing both species/ and go_graph/)."""
    global _CACHE_DIR
    if _CACHE_DIR is None:
        cur = os.path.dirname(os.path.abspath(__file__))
        main = None
        for _ in range(8):
            cur = os.path.dirname(cur)
            if (os.path.isdir(os.path.join(cur, "species"))
                    and os.path.isdir(os.path.join(cur, "go_graph"))):
                main = cur
                break
        if main is None:  # fallback: keep the old behavior (4 parents up)
            main = os.path.dirname(os.path.dirname(os.path.dirname(
                os.path.dirname(os.path.abspath(__file__)))))
        _CACHE_DIR = os.path.join(main, "species", "obo_cache")
    return _CACHE_DIR


def sha256_file(path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_or_build(name: str, obo_path, builder):
    """Load the pickle on a disk-cache hit (keyed by the OBO sha); otherwise call
    builder() to parse and persist it.

    name: cache label ("dag"/"meta"/"ontology").
    builder: zero-argument callable returning the parsed object (used on cache miss).
    """
    key = sha256_file(obo_path)
    cdir = cache_dir()
    os.makedirs(cdir, exist_ok=True)
    pkl = os.path.join(cdir, f"{name}_{key[:16]}.pkl")
    if os.path.isfile(pkl):
        try:
            with open(pkl, "rb") as f:
                obj = pickle.load(f)
            if obj is None or isinstance(obj, str):
                # Placeholder/poisoned marker (e.g. a hand-written "REBUILT" string)
                # counts as corrupt and triggers a rebuild; otherwise it would be
                # returned as-is and upstream would get a str as its ontology.
                raise pickle.UnpicklingError("placeholder cache entry")
            return obj
        except (OSError, pickle.UnpicklingError, EOFError,
                ImportError, AttributeError):
            # Rebuild on corruption; ImportError/AttributeError also covers old
            # pickles that reference moved module paths (e.g.
            # agents.Baseenricher.gosim) after the directory restructuring --
            # rebuilding re-persists with the current module path, self-healing.
            pass
    obj = builder()
    try:
        with open(pkl, "wb") as f:
            pickle.dump(obj, f, protocol=pickle.HIGHEST_PROTOCOL)
    except (OSError, pickle.PicklingError):
        pass  # failing to persist does not affect the run (re-parse next time)
    return obj
