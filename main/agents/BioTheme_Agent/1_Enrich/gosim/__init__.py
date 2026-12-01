"""gosim 包: goSim + Wang 方法 + IC 方法(Resnik/Lin/Rel) 的独立 Python 移植。

对应 GOSemSim 源码:
  - gosim.py    <- R/goSim.R         (goSim: 两 GO 术语的语义相似度)
  - wang.py     <- R/WangMethod.R     (getSV / wangMethod / wang_method_internal)
  - ic.py       <- R/computeIC.R + src/ICmethod.cpp
                                    (Resnik / Lin / Schlicker(Rel), 信息量法)
  - ontology.py <- R/utilities.R      (OBO 解析 + get_rel_df 的 rel_df + compute_ic)
  - combine.py  <- R/combineMethods.R (combine_scores: max/avg/rcmax/BMA, 备用)

运行 example.py 可离线自测。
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
