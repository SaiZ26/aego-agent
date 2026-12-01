# -*- coding: utf-8 -*-
"""OBO 解析结果磁盘缓存 (按 OBO sha256 键)。

go-basic.obo 的三种解析产物 —— networkx dag (load_go_dag)、GOMetadata 映射
(load_obo_metadata)、gosim Ontology (Ontology.from_obo) —— 都是 OBO-only、与
数据集无关, 但每次运行都重新解析 (regex/networkx/add_edge ~ 数秒)。这里把它们
pickle 到 main/species/obo_cache/<name>_<sha16>.pkl, 命中即 load, 不再解析。
"""
import hashlib
import os
import pickle

_CACHE_DIR = None


def cache_dir() -> str:
    """main/species/obo_cache。

    重组后本文件位于 main/agents/<Agent>/<step>/gosim/ 下（旧布局
    main/agents/Baseenricher/gosim/ 少两级），固定层数 dirname 不再落在 main/，
    缓存会错位写到 main/agents/species/ —— 改为沿父目录向上探测 main/
    （同时含 species/ 与 go_graph/ 的目录）。"""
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
        if main is None:  # 兜底: 保持旧行为 (4 级父)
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
    """命中磁盘缓存 (按 OBO sha) 则 load pickle; 否则调 builder() 解析并落盘。

    name: 缓存标签 ("dag"/"meta"/"ontology")。
    builder: 无参可调用, 返回解析后的对象 (cache miss 时使用)。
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
                # 占位/毒化标记 (如手工写入的 "REBUILT" 字符串) 视为损坏,
                # 走重建; 否则会原样返回, 上游拿到 str 当 ontology 用。
                raise pickle.UnpicklingError("placeholder cache entry")
            return obj
        except (OSError, pickle.UnpicklingError, EOFError,
                ImportError, AttributeError):
            # 损坏则重建; ImportError/AttributeError 覆盖目录重组后旧 pickle
            # 引用已迁移模块路径 (如 agents.Baseenricher.gosim) 的情况 ——
            # 重建后即以当前模块路径覆盖落盘, 自愈。
            pass
    obj = builder()
    try:
        with open(pkl, "wb") as f:
            pickle.dump(obj, f, protocol=pickle.HIGHEST_PROTOCOL)
    except (OSError, pickle.PicklingError):
        pass  # 落盘失败不影响运行 (下次再解析)
    return obj
