"""GO 本体的 OBO 解析、关系表(rel_df)构建与信息量(IC)计算。

对应 GOSemSim:
  - R/utilities.R      (getParents / getAncestors / prepare_relation_df)
  - R/WangMethod.R     (get_rel_df: 把本体转成 (id, relationship, parent, Ontology) 行表)
  - R/computeIC.R      (computeIC: 原始 IC = -ln(p), p = cnt/total, cnt=直接+后代传播)

设计目标: 纯标准库, 不依赖 R/Bioconductor。既服务 Wang 法 (parents/rel_df),
也服务 IC 法 (ancestors / offspring / compute_ic)。
"""

import math
from collections import defaultdict

# GO 命名空间短名 -> OBO namespace 字符串
NAMESPACE_MAP = {
    "BP": "biological_process",
    "CC": "cellular_component",
    "MF": "molecular_function",
}
NAMESPACE_REV = {v: k for k, v in NAMESPACE_MAP.items()}

# 各命名空间的根节点 (IC 归一化后设为 0, 对应 C++ normIcMap[root]=0)
ROOT_TERM = {
    "BP": "GO:0008150",
    "CC": "GO:0005575",
    "MF": "GO:0003674",
}


class Ontology:
    """GO 本体的轻量表示。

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

    # ---------------------------------------------------------------- 构建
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

    # ------------------------------------------------- 闭包 (祖先/后代)
    def ancestors(self, term_id):
        """返回 term_id 的全部祖先(含自身)的集合。对应 GOMFANCESTOR 等。"""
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
        """返回 term_id 的全部后代(含自身)的集合。对应 GOMFOFFSPRING 等。"""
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
        """返回指定命名空间下的全部 term id。对应 gotbl$Ontology == ont。"""
        return [
            term_id
            for term_id, info in self.terms.items()
            if info["namespace"] == ont and not info.get("obsolete", False)
        ]

    # ---------------------------------------------------- 关系表 (rel_df)
    def relation_df(self, ont=None):
        """构造 (id, relationship, parent, ontology) 行列表。

        对应 R 的 get_rel_df(): 取每个 term 的直接 parent 关系。
        relationship 统一规范为 is_a / part_of / other 三档
        (其余如 regulates / negatively_regulates 等归为 other, 与 GOSemSim 行为一致)。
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

    # ---------------------------------------------------------- OBO 解析
    _OBO_INPROC: dict = {}  # abspath -> Ontology; gosim.godata 按 ns 重复调用时进程内去重

    @classmethod
    def from_obo(cls, path):
        """解析标准 GO OBO 文件 (go-basic.obo 等)。

        结果按 OBO sha256 磁盘缓存 + 进程内缓存 (gosim.godata 对 BP/MF/CC 重复调用只解析一次)。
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
        """实际 OBO 解析 (原 from_obo 主体)。"""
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
                    # 形如: GO:0008150 ! biological_process
                    pid = val.split(" ")[0].split("!")[0].strip()
                    if cur_id and pid:
                        ont.add_parent(cur_id, pid, "is_a")
                elif key == "relationship":
                    # 形如: part_of GO:0008150 ! biological_process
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
    """把 OBO 关系规范为 is_a / part_of / other 三档。

    对应 WangMethod.R getSV 内的关系名归一化:
      "isa" / "is a" -> "is_a"
      "part of"      -> "part_of"
      其余           -> "other"
    """
    r = rel.strip().lower()
    if r in ("is_a", "isa", "is a"):
        return "is_a"
    if r in ("part_of", "part of"):
        return "part_of"
    return "other"


def build_rel_df(ontology, ont=None):
    """构造 Wang 法所需的 rel_df (等价于 R 的 get_rel_df / ensure_gotbl_cached)。

    Parameters
    ----------
    ontology : Ontology
    ont : str or None
        命名空间 ("BP"/"CC"/"MF")。为 None 时包含全部命名空间。

    Returns
    -------
    list of (id, relationship, parent, ontology)
    """
    return ontology.relation_df(ont=ont)


# ----------------------------------------------------------- IC 计算
def compute_ic(ontology, annotations, ont):
    """计算 GO 术语的信息量(Information Content)。

    对应 GOSemSim computeIC():
      - goAnno$GO 展开为频率表 gocount(直接注释数)
      - 每个 term 的计数 = 直接计数 + 所有后代(descendants)直接计数之和 (后代传播)
      - p = cnt / sum(gocount)
      - IC = -log(p)   (自然对数)

    Parameters
    ----------
    ontology : Ontology
    annotations : iterable of term_id
        扁平的注释术语列表(每个基因-术语对一条, 与 R 的 goAnno$GO 一致)。
        注意: 这里不做祖先传播, 传播由后代计数完成(与 GOSemSim 一致)。
    ont : str
        命名空间 "BP"/"CC"/"MF"

    Returns
    -------
    dict : term_id -> IC (float; 未注释/无后代传播计数的 term 为 math.inf)
    """
    goids = set(ontology.terms_of(ont))

    # 直接计数
    gocount = defaultdict(int)
    for t in annotations:
        if t in goids:
            gocount[t] += 1

    total = sum(gocount.values())
    if total == 0:
        # 没有任何注释, IC 无法定义 (对应 R 中的 Inf, C++ 中跳过)
        return {t: math.inf for t in goids}

    # 后代索引: term -> 后代中属于本命名空间的 term id 列表(不含自身)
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
