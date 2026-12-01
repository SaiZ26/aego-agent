# -*- coding: utf-8 -*-
"""llm_explain 引用标记处理单测（组合式 [12,14] 越界事故回归，2026-10-16）。
运行: python -m pytest tests/ 或 python tests/test_llm_citations.py"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from llm_explain import (  # noqa: E402
    _drop_bogus_citations, _expand_marker, _filter_cited_literature,
)


def test_expand_marker():
    assert _expand_marker("[3]") == [3]
    assert _expand_marker("[12,14]") == [12, 14]
    assert _expand_marker("[16, 17]") == [16, 17]
    assert _expand_marker("[1-3]") == [1, 2, 3]
    assert _expand_marker("[1–3]") == [1, 2, 3]
    assert _expand_marker("[12,12]") == [12]  # 去重
    assert _expand_marker("[2020-2021]") == [2020, 2021]  # 跨度>30 只取端点


def test_drop_bogus():
    assert _drop_bogus_citations("a [3] b", 5) == "a [3] b"
    assert _drop_bogus_citations("a [9] b", 5) == "a b"
    # 组合标记逐编号清理：部分无效只删无效编号，全无效删整个标记
    assert _drop_bogus_citations("a [3,9] b", 5) == "a [3] b"
    assert _drop_bogus_citations("a [9,10] b", 5) == "a b"
    assert _drop_bogus_citations("a [1-3] b", 5) == "a [1, 2, 3] b"
    assert _drop_bogus_citations("a [3] b", 0) == "a b"  # 无文献清全部


def _fake_result(n_papers=48):
    return {
        "reported_evidence": " ".join(f"fact{i} [{i}]" for i in range(1, 6)),
        "mechanism_inference": "based on [1] and reports [12,14].",
        "literature": [{"ref": i, "title": f"p{i}", "pmid": str(100000 + i)}
                       for i in range(1, n_papers + 1)],
    }


def test_filter_renumbers_composite():
    """ACO3 场景：48 篇输入，组合引用 [12,14] 必须进 cited 并重编号。"""
    out = _filter_cited_literature(_fake_result())
    # cited = 1..5（reported）+ 12,14（mechanism 组合）-> 7 篇
    assert [r["ref"] for r in out["literature"]] == list(range(1, 8))
    assert out["literature"][5]["title"] == "p12" and out["literature"][6]["title"] == "p14"
    assert out["mechanism_inference"] == "based on [1] and reports [6, 7]."
    assert out["reported_evidence"] == " ".join(f"fact{i} [{i}]" for i in range(1, 6))


def test_filter_lov1_scenario():
    """LOV1 场景：reported 内组合 [16, 17] + mechanism [12, 15]，19 篇输入。"""
    r = {
        "reported_evidence": "NLR clusters [16, 17] and selection [1].",
        "mechanism_inference": "no link supported [12, 15].",
        "literature": [{"ref": i, "title": f"p{i}"} for i in range(1, 20)],
    }
    out = _filter_cited_literature(r)
    # cited 顺序 = 16,17,1,12,15 -> 重编号 1..5
    assert [r2["title"] for r2 in out["literature"]] == ["p16", "p17", "p1", "p12", "p15"]
    assert out["reported_evidence"] == "NLR clusters [1, 2] and selection [3]."
    assert out["mechanism_inference"] == "no link supported [4, 5]."


def test_filter_no_cited_clears_markers():
    """旧缓存残留全越界组合标记、无任何有效引用：标记清空、列表为空。"""
    r = {"reported_evidence": "nothing [90, 95].", "mechanism_inference": "none.",
         "literature": [{"ref": i, "title": f"p{i}"} for i in range(1, 5)]}
    out = _filter_cited_literature(r)
    assert out["literature"] == []
    assert out["reported_evidence"] == "nothing."


if __name__ == "__main__":
    for fn in (test_expand_marker, test_drop_bogus, test_filter_renumbers_composite,
               test_filter_lov1_scenario, test_filter_no_cited_clears_markers):
        fn()
        print(f"[pass] {fn.__name__}")
