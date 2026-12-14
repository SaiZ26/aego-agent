"""gosim package: standalone Python port of goSim + the Wang method + IC methods
(Resnik/Lin/Rel).

Corresponding GOSemSim sources:
  - gosim.py    <- R/goSim.R         (goSim: semantic similarity of two GO terms)
  - wang.py     <- R/WangMethod.R     (getSV / wangMethod / wang_method_internal)
  - ic.py       <- R/computeIC.R + src/ICmethod.cpp
                                    (Resnik / Lin / Schlicker(Rel), IC methods)
  - ontology.py <- R/utilities.R      (OBO parsing + get_rel_df's rel_df + compute_ic)
  - combine.py  <- R/combineMethods.R (combine_scores: max/avg/rcmax/BMA, spare)

Run example.py for an offline self-test.
"""

from .gosim import go_sim, term_sim, godata, SemData
from .wang import get_sv, wang_method, wang_method_internal
from .ic import resnik, lin, rel, ic_method, ic_pair
from .ontology import Ontology, build_rel_df, compute_ic

__all__ = [
    "go_sim", "term_sim", "godata", "SemData",
    "get_sv", "wang_method", "wang_method_internal",
    "resnik", "lin", "rel", "ic_method", "ic_pair",
    "Ontology", "build_rel_df", "compute_ic",
]
