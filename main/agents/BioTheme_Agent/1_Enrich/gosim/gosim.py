"""goSim 的 Python 移植 (含 Wang 法与 IC 法: Resnik / Lin / Rel)。

对应 GOSemSim R/goSim.R:
    goSim <- function(GOID1, GOID2, semData, measure="Wang") {
        res <- termSim(GOID1, GOID2, semData, method=measure)
        res <- as.numeric(res)
        return(round(res, digits = 3))
    }

measure 支持 "Wang" / "Resnik" / "Lin" / "Rel"(Schlicker)。
IC 法需要信息量数据: 用 godata(..., annotations=..., compute_ic=True) 构建。
"""

import math

from . import wang as _wang
from . import ic as _ic
from .ontology import Ontology, build_rel_df, compute_ic as _compute_ic, ROOT_TERM


class SemData:
    """语义相似度计算所需的轻量上下文 (对应 R 的 semData)。

    attributes
    ----------
    ont : str  命名空间 ("BP"/"CC"/"MF")
    rel_df : list of (id, relationship, parent, ontology)
    ic : dict or None       原始 IC (term_id -> IC), Wang 法不需要
    mic : float or None     最大原始 IC (Rel 公式指数项需要)
    ancestors : dict or None term_id -> set(祖先, 含自身)
    root_term : str or None 命名空间根节点
    """

    def __init__(self, ont, rel_df, ic=None, mic=None, ancestors=None, root_term=None):
        self.ont = ont
        self.rel_df = rel_df
        self.ic = ic
        self.mic = mic
        self.ancestors = ancestors
        self.root_term = root_term


def godata(obo_path, ont="MF", annotations=None, compute_ic=False):
    """从 OBO 文件构建计算所需的 SemData (对应 R 的 godata())。

    Parameters
    ----------
    obo_path : str  go-basic.obo 路径
    ont : str       命名空间
    annotations : iterable of term_id, optional
        扁平注释术语列表; 仅当 compute_ic=True 时用于计算 IC。
    compute_ic : bool
        若为 True 且提供 annotations, 则计算 IC / mic / ancestors。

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
            raise ValueError("compute_ic=True 时需要提供 annotations (注释术语列表)")
        ic = _compute_ic(ontology, annotations, ont)
        finite = [v for v in ic.values() if v is not None and not math.isinf(v) and not math.isnan(v)]
        mic = max(finite) if finite else None
        ancestors = {t: ontology.ancestors(t) for t in ontology.terms_of(ont)}

    return SemData(ont=ont, rel_df=rel_df, ic=ic, mic=mic,
                   ancestors=ancestors, root_term=root_term)


def _as_list(x):
    """把标量/向量统一成 list (对应 R 对 term1/term2 的向量化)。"""
    if isinstance(x, (list, tuple)):
        return list(x)
    return [x]


def term_sim(term1, term2, semdata, method="Wang"):
    """计算引擎 (对应 R/termSim.R 的 Wang / IC 分支)。

    返回 n1 x n2 相似度矩阵 (list of list)。
    """
    t1 = _as_list(term1)
    t2 = _as_list(term2)

    if method == "Wang":
        return _wang.wang_method(t1, t2, semdata.ont, semdata.rel_df)
    if method in ("Resnik", "Lin", "Rel", "Jiang"):
        return _ic.ic_method(t1, t2, semdata, method)
    raise NotImplementedError(
        "此移植实现 Wang / Resnik / Lin / Rel; 收到 method=%r。" % method
    )


def go_sim(goid1, goid2, semdata, measure="Wang"):
    """两个 GO 术语的语义相似度 (对应 R/goSim.R)。

    Parameters
    ----------
    goid1, goid2 : str  GO ID (标量)
    semdata : SemData
    measure : str  相似度方法, 默认 "Wang"; 另支持 "Resnik"/"Lin"/"Rel"

    Returns
    -------
    float or None  保留 3 位小数; 不可比时返回 None (对应 R 的 NA)
    """
    res = term_sim(goid1, goid2, semdata, method=measure)
    # 对应 R: as.numeric(res) 取出 1x1 矩阵的数值
    val = res[0][0]
    if val is None:
        return None
    return round(val, 3)
