"""Wang 法语义相似度的 Python 移植。

对应 GOSemSim R/WangMethod.R, 逐函数转换:
  - wangMethod        <- wangMethod(t1, t2, ont)
  - wangMethod_internal <- wangMethod_internal(ID1, ID2, ont)
  - getSV             <- getSV(ID, ont, rel_df)
  - get_rel_df        <- get_rel_df(ont)  (见 ontology.build_rel_df)

依赖: ontology.build_rel_df / Ontology.from_obo 提供 rel_df。
"""

import hashlib
import json
import os
import pickle

# Wang 法边权: is_a=0.8, part_of=0.6, 其余(other)=0.7
# 与 R/WangMethod.R getSV 的 weight 向量一致
WANG_WEIGHTS = {"is_a": 0.8, "part_of": 0.6, "other": 0.7}

# GO 的虚拟根节点 (Wang 法对 GO 使用 "all")
TOP_NODE = "all"

# Wang 是纯 DAG 方法 (无 IC/无标注频率), SV(term, namespace) 只依赖 OBO, 与数据集无关。
# 进程内缓存 (term, ont)->{ancestor: SV}, 并落盘到 main/species/wang_sv_cache/ 供跨数据集复用。
_SV_CACHE: dict = {}
_NS_INDEX: dict = {}      # ont -> {child: [(relation, parent), ...]} (按 ns 建一次, 避免逐 term 重过滤 rel_df)
_LOADED_OBO_KEY = None    # 已载入缓存的 OBO sha256, 防重复载入


def _children_index(ont, rel_df):
    """(缓存) 按命名空间构建 child -> [(relation, parent)] 索引, 只建一次。

    替代原 get_sv 里每次都 [r for r in rel_df if r[3]==ont] 的重复扫描。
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
    """计算单个 GO 术语的语义值(semantic value)向量。

    转换自 R/WangMethod.R 的 getSV():

        sv <- 1; names(sv) <- ID; allid <- ID
        idx <- which(rel_df[,1] %in% ID)
        while (length(idx) != 0) {
            p <- rel_df[idx,]; pid <- p$parent; allid <- c(allid, pid)
            sv <- c(sv, weight[p$relationship] * sv[p[,1]]); names(sv) <- allid
            idx <- which(rel_df[,1] %in% pid)
        }
        sv <- sv[!is.na(names(sv))]
        sv <- sv[!duplicated(names(sv))]          # 保留首次出现 (最近祖先, SV 最大)
        if (!(ont %in% c("DO","MPO"))) sv[topNode] <- 0

    Parameters
    ----------
    term_id : str
    ont : str  命名空间 ("BP"/"CC"/"MF")
    rel_df : list of (id, relationship, parent, ontology)
        可含多个命名空间; 本函数内部按 ont 过滤 (与 R 一致)。
    weight : dict, optional  覆盖默认边权。

    Returns
    -------
    dict : ancestor_term -> SV (含自身; 另附 TOP_NODE: 0)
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

    # 按 ns 复用 child 索引 (只建一次, 不再逐 term 重过滤 rel_df)
    children_of = _children_index(ont, rel_df)

    # sv 作为有序字典: 仅当 name 首次出现时写入 (复刻 !duplicated 保留首个)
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

    # 末态补上虚拟根 TOP_NODE=0 (对应 sv[topNode] <- 0)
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
    """对应 R 中 wangMethod 内部的 calc_sim()。"""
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
    """两个 GO 术语集合的 Wang 相似度矩阵。

    转换自 R/WangMethod.R 的 wangMethod(t1, t2, ont):
      - 对 unique(c(t1,t2)) 一次性算 SV 并缓存
      - 两两调用 calc_sim
      - t1==t2 时对称填充 (只算上三角)

    Parameters
    ----------
    t1, t2 : list of str  GO 术语向量
    ont : str
    rel_df : list of (id, relationship, parent, ontology)

    Returns
    -------
    list of list of float/None  (n1 x n2 矩阵, 行名 t1, 列名 t2)
    """
    t1 = list(t1)
    t2 = list(t2)
    n1, n2 = len(t1), len(t2)

    terms = list(dict.fromkeys(t1 + t2))  # unique, 保序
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
    """两个 GO 术语的 Wang 相似度 (标量)。

    转换自 R/WangMethod.R 的 wangMethod_internal(ID1, ID2, ont="BP")。
    相同术语返回 1; 任一 SV 全 NA 返回 None(对应 NA)。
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
# Wang SV 持久化缓存 (DAG-only, 与数据集无关; 跨数据集/进程复用)
# 落盘到 main/species/wang_sv_cache/{BP,MF,CC}.pkl + meta.json
# ===========================================================================
def _main_dir() -> str:
    """定位 main/ 目录。

    重组后本文件位于 main/agents/<Agent>/<step>/gosim/ 下（旧布局少两级），
    固定 4 层 dirname 会错落在 main/agents —— 改为沿父目录向上探测
    （同时含 species/ 与 go_graph/ 的目录），兜底保持旧行为。"""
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
    """进程启动时调用一次: 若磁盘缓存与本 OBO 匹配, 载入 _SV_CACHE; 否则不载入(就地计算)。"""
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
        return  # OBO 变了, 缓存作废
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
    print(f"[wang] SV 缓存已载入: {len(_SV_CACHE)} 条 (来自 {cdir})", flush=True)


def save_sv_cache(obo_path=None) -> None:
    """把 _SV_CACHE 按命名空间落盘 + 写 meta。"""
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
    print(f"[wang] SV 缓存已保存: {len(_SV_CACHE)} 条 -> {cdir} "
          f"(BP={len(by_ns['BP'])}, MF={len(by_ns['MF'])}, CC={len(by_ns['CC'])})", flush=True)


def build_full_cache(obo_path=None) -> None:
    """预构建全部 GO term 的 Wang SV 并落盘 (一次性, 各数据集共享)。"""
    from .ontology import Ontology, build_rel_df
    obo_path = obo_path or default_obo_path()
    ont = Ontology.from_obo(obo_path)
    rel_df = build_rel_df(ont)  # 全命名空间
    for ns in ("BP", "MF", "CC"):
        terms = ont.terms_of(ns)
        print(f"[wang] 预构建 {ns}: {len(terms)} terms...", flush=True)
        for t in terms:
            get_sv(t, ns, rel_df)  # 填充 _SV_CACHE (index 复用)
    save_sv_cache(obo_path)
