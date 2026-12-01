"""基于信息量(IC)的 GO 语义相似度: Resnik / Lin / Schlicker(Rel)。

对应 GOSemSim:
  - R/computeIC.R      (computeIC: 原始 IC = -ln(p))
  - src/ICmethod.cpp   (infoContentMethod_cpp: 归一化 IC + MICA + 四个公式)

实现严格复刻 C++:
  - 归一化 IC = 原始 IC / mic (mic = 最大原始 IC), 根节点 IC 置 0, 全部落在 [0,1]
  - MICA = 共同祖先中归一化 IC 最大者
  - Resnik = mica
  - Lin    = 2*mica / (ic1 + ic2)
  - Rel    = 2*mica / (ic1 + ic2) * (1 - exp(-mica * mic))
             (其中 mica*mic == 原始 IC, exp 项使用原始 IC, 与 Schlicker 一致)

Jiang 公式同族、仅几行, 一并给出 (不强制使用)。
"""

import math

from .ontology import ROOT_TERM


# ----------------------------------------------------- 归一化与 MICA
def _normalize_ic(ic, mic, ont):
    """对应 C++: 跳过 NA/Inf, norm = raw/mic, 根节点与 'all' 置 0。"""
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
    """共同祖先中归一化 IC 最大者 (对应 C++ 的 MICA 计算)。"""
    common = anc1 & anc2
    best = 0.0
    for t in common:
        v = norm.get(t)
        if v is not None and v > best:
            best = v
    return best


# --------------------------------------------------- 单对术语相似度
def ic_pair(id1, id2, norm, ancestors, mic, method):
    """两个 GO 术语的 IC 相似度 (标量)。

    Parameters
    ----------
    id1, id2 : str
    norm : dict  term_id -> 归一化 IC (来自 _normalize_ic)
    ancestors : dict  term_id -> set(祖先, 含自身)
    mic : float  最大原始 IC (归一化分母, Rel 公式的指数项要用)
    method : {"Resnik","Lin","Rel"}  (也接受 "Jiang")

    Returns
    -------
    float or None  (术语无有效 IC 时返回 None, 对应 C++ 的 NA)
    """
    if method not in ("Resnik", "Lin", "Rel", "Jiang"):
        raise ValueError("Unknown IC method: %s" % method)

    a1 = norm.get(id1)
    a2 = norm.get(id2)
    # 对应 C++: 任一归一化 IC == 0 的 term, 整行/列返回 NA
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
        # mica*mic == 原始 IC; exp(-mica*mic) == 术语出现概率
        return 2 * mica / (a1 + a2) * (1 - math.exp(-mica * mic))
    raise ValueError("Unknown IC method: %s" % method)


# --------------------------------------------------- 术语集合相似度矩阵
def ic_method(t1, t2, semdata, method):
    """n1 x n2 的 IC 相似度矩阵 (对应 C++ 的 infoContentMethod_cpp 输出)。

    Parameters
    ----------
    t1, t2 : list of str
    semdata : SemData  需带 ic / mic / ancestors 字段 (compute_ic=True 构建)
    method : str

    Returns
    -------
    list of list of float/None
    """
    if semdata.ic is None or semdata.mic is None or semdata.ancestors is None:
        raise RuntimeError(
            "IC 方法需要信息量数据: 请用 godata(..., annotations=..., compute_ic=True) 构建 SemData"
        )
    norm = _normalize_ic(semdata.ic, semdata.mic, semdata.ont)
    n1, n2 = len(t1), len(t2)
    return [
        [ic_pair(t1[i], t2[j], norm, semdata.ancestors, semdata.mic, method)
         for j in range(n2)]
        for i in range(n1)
    ]


# --------------------------------------------------- 三个具名方法
# 以下三个函数直接暴露 Resnik / Lin / Schlicker(Rel), 便于单独调用。
def resnik(id1, id2, semdata):
    """Resnik 相似度 (标量)。"""
    return ic_pair_first(id1, id2, semdata, "Resnik")


def lin(id1, id2, semdata):
    """Lin 相似度 (标量)。"""
    return ic_pair_first(id1, id2, semdata, "Lin")


def rel(id1, id2, semdata):
    """Schlicker's (Rel) 相似度 (标量)。"""
    return ic_pair_first(id1, id2, semdata, "Rel")


def ic_pair_first(id1, id2, semdata, method):
    """用已有 semdata 计算单对 IC 相似度 (内部辅助)。"""
    norm = _normalize_ic(semdata.ic, semdata.mic, semdata.ont)
    return ic_pair(id1, id2, norm, semdata.ancestors, semdata.mic, method)
