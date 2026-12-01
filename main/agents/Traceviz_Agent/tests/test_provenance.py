# -*- coding: utf-8 -*-
"""provenance.py unit tests (bundled with Plan A Phase 1). Run: python -m pytest tests/ or python tests/test_provenance.py"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from provenance import (  # noqa: E402
    audit_theme, evaluate_support, llm_dependency, normalize_gene, theme_flags,
)


def test_normalize():
    assert normalize_gene("At1g01010.1") == "AT1G01010"
    assert normalize_gene(None) == ""
    assert normalize_gene(" at2g37230 ") == "AT2G37230"


def test_support_levels():
    idx = {"GO:1": {"kind": "GO", "genes": {"A"}, "sig": True, "rescued": False,
                   "p_adjusted": 0.01, "p_value": 0.01, "term_size": 10, "name": "x"},
           "GO:2": {"kind": "GO", "genes": {"B"}, "sig": False, "rescued": True,
                    "p_adjusted": 0.4, "p_value": 0.3, "term_size": 10, "name": "y"}}
    assert evaluate_support("A", ["GO:1", "GO:2"], [], idx, 0.9)["level"] == "corroborated"
    assert evaluate_support("B", ["GO:1", "GO:2"], [], idx, 0.9)["level"] == "weak"
    r = evaluate_support("C", ["GO:1", "GO:2"], [], idx, 0.9)
    assert r["level"] == "unsupported" and r["flagged"]
    assert evaluate_support("C", ["GO:1", "GO:2"], [], idx, 0.5)["flagged"] is False
    assert evaluate_support("A", ["GO:999"], [], idx, 0.9)["level"] == "unknown"
    # isoform suffix should not break matching
    assert evaluate_support("A.2", ["GO:1"], [], idx, 0.9)["level"] == "corroborated"


def test_dependency():
    d = llm_dependency({"gene_relevance": 1.0, "theme_evidence": 1.0, "ppi_support": 1.0},
                       {"gene_relevance": 0.2, "theme_evidence": 0.5, "ppi_support": 0.3})
    # (0.2*0.5 + 0.5*1.0 + 0.3*0.0) / 1.0
    assert abs(d["dependency"] - 0.6) < 1e-9
    # computable even when the dataset has no ppi weight (dependency rounded to 4 decimals)
    d2 = llm_dependency({"gene_relevance": 0.8, "theme_evidence": 0.6, "ppi_support": None},
                        {"gene_relevance": 0.5, "theme_evidence": 0.5})
    assert abs(d2["dependency"] - (0.5 * 0.8 * 0.5 + 0.5 * 0.6 * 1.0) / (0.5 * 0.8 + 0.5 * 0.6)) < 1e-4


def test_theme_audit_flags():
    idx = {"GO:1": {"kind": "GO", "genes": set(), "sig": True, "rescued": False,
                    "p_adjusted": 0.01, "p_value": 0.01, "term_size": 10, "name": "x"}}
    a = audit_theme({"semantic_similarity": 0.1, "theme_confidence": 0.9, "coherent": False},
                    ["GO:1"], idx)
    fl = theme_flags(a)
    assert "confidence-similarity-gap" in fl and "incoherent-but-confident" in fl
    a2 = audit_theme({}, ["GO:404"], idx)
    assert "terms-missing-from-enrichment" in theme_flags(a2)


if __name__ == "__main__":
    test_normalize()
    test_support_levels()
    test_dependency()
    test_theme_audit_flags()
    print("all provenance tests passed")
