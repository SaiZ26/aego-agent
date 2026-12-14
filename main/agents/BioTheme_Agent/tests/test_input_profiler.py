# -*- coding: utf-8 -*-
"""BioTheme_Agent/1_Detect_extract unit tests (LLM mocked via monkeypatch, no network).

Run: python -m pytest main/agents/BioTheme_Agent/tests -q
"""

from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "1_Detect_extract"))
import input_profiler as ip  # noqa: E402


# ---------- build inputs ----------
def write_csv(path: Path, rows: list[list[str]], delim: str = ",") -> Path:
    path.write_text("\n".join(delim.join(r) for r in rows) + "\n", encoding="utf-8")
    return path


DE_HEADER = ["GeneID", "Gene Name", "Description", "erfVII vs WT (Hypo)_FC",
             "erfVII vs WT (Hypo)_FDR"]
DE_ROWS = [
    ["AT3G50480", "HR4", "HOMOLOG OF RPW8 4", "10.04", "1.1e-09"],
    ["AT3G54530", "", "hypothetical protein", "-2.5", "1.9e-07"],
    ["AT1G18830", "", "", "0.3", "0.5"],
    ["AT3G50480", "HR4", "HOMOLOG OF RPW8 4", "10.04", "1.1e-09"],  # duplicate gene
]


@pytest.fixture()
def de_csv(tmp_path: Path) -> Path:
    return write_csv(tmp_path / "erfVII.csv", [DE_HEADER, *DE_ROWS])


def llm_reply(reply: dict | None, status: str = "ok") -> dict:
    if status == "ok":
        return {"status": "ok", "reply": reply}
    return {"status": status, "error": "mocked"}


def patch_llm(monkeypatch, result: dict, calls: list = None):
    def fake(*args, **kwargs):
        if calls is not None:
            calls.append(kwargs)
        return result
    monkeypatch.setattr(ip, "judge_by_llm", fake)


# ---------- fast paths ----------
def test_single_column_no_header(tmp_path):
    src = write_csv(tmp_path / "genes.csv", [["AT1G18830"], ["AT3G50480"], ["AT3G50480"]])
    m = ip.profile_input(src, log=lambda *_: None)
    assert m["detection"]["final"]["input_type"] == "gene_only"
    assert m["detection"]["resolution"] == "single_column"
    genes = [r[0] for r in list(csv.reader(open(m["outputs"]["genes_csv"])))][1:]
    assert genes == ["AT1G18830", "AT3G50480"]      # dedup, order preserved


def test_single_column_with_header(tmp_path):
    src = write_csv(tmp_path / "genes.csv", [["gene"], ["AT1G18830"]])
    m = ip.profile_input(src, log=lambda *_: None)
    assert m["table"]["has_header"] is True
    assert m["detection"]["resolution"] == "single_column"


def test_multi_column_no_signal(tmp_path, monkeypatch):
    # Gene column not in the first column (h2o2 key-genes format); the LLM should not be called
    calls: list = []
    patch_llm(monkeypatch, llm_reply(None, "error"), calls)
    src = write_csv(tmp_path / "kg.csv", [
        ["names", "id", "des"],
        ["ADH1", "AT1G77120", "Alcohol Dehydrogenase 1"],
        ["HB1", "AT2G46680", "Non-symbiotic Hemoglobin 1"],
    ])
    m = ip.profile_input(src, log=lambda *_: None)
    assert m["detection"]["resolution"] == "no_signal"
    assert m["detection"]["final"]["input_type"] == "gene_only"
    assert m["detection"]["final"]["gene_col"] == "id"
    assert calls == []
    genes = [r[0] for r in list(csv.reader(open(m["outputs"]["genes_csv"])))][1:]
    assert genes == ["AT1G77120", "AT2G46680"]


# ---------- full pipeline ----------
def test_de_table_case_format(tmp_path, monkeypatch):
    calls: list = []
    patch_llm(monkeypatch, llm_reply({
        "input_type": "de", "gene_col": "GeneID",
        "logfc_col": "erfVII vs WT (Hypo)_FC",
        "padj_col": "erfVII vs WT (Hypo)_FDR",
        "expr_cols": [], "confidence": 0.95, "reason": "FC/FDR naming"}), calls)
    write_csv(tmp_path / "erfVII.csv", [DE_HEADER, *DE_ROWS])
    m = ip.profile_input(tmp_path / "erfVII.csv", log=lambda *_: None)
    assert m["detection"]["resolution"] == "agree"
    assert m["detection"]["final"]["input_type"] == "de"
    assert m["stats"]["n_unique_genes"] == 3
    assert m["stats"]["n_up"] == 2 and m["stats"]["n_down"] == 1
    rows = list(csv.reader(open(m["outputs"]["de_table"])))
    assert rows[0][:3] == ["gene", "logFC", "padj"]  # canonical columns first, remaining columns kept verbatim
    assert "Gene Name" in rows[0] and "Description" in rows[0]
    assert rows[1][:3] == ["AT3G50480", "10.04", "1.1e-09"]
    genes = list(csv.reader(open(m["outputs"]["genes_csv"])))
    assert [r[0] for r in genes[1:]] == ["AT3G50480", "AT3G54530", "AT1G18830"]


def test_llm_override_valid(tmp_path, monkeypatch):
    # LLM supplements an abundance column the code missed
    src = write_csv(tmp_path / "weird.csv", [
        ["gene", "logFC", "ratio_vs_wt"],
        ["G1", "1.5", "120.5"],
        ["G2", "-0.5", "80.0"],
    ])
    patch_llm(monkeypatch, llm_reply({
        "input_type": "de", "gene_col": "gene", "logfc_col": "logFC",
        "padj_col": None, "expr_cols": ["ratio_vs_wt"], "confidence": 0.8,
        "reason": "ratio column values all positive, should be abundance"}))
    m = ip.profile_input(src, log=lambda *_: None)
    assert m["detection"]["resolution"] == "llm_override"
    assert m["detection"]["final"]["expr_cols"] == ["ratio_vs_wt"]
    header = list(csv.reader(open(m["outputs"]["de_table"])))[0]
    assert header == ["gene", "logFC", "baseMean"]


def test_llm_override_invalid_falls_back(tmp_path, monkeypatch):
    # LLM points a text column out as logFC -> validation fails -> falls back to code result
    src = write_csv(tmp_path / "weird.csv", [
        ["gene", "logFC", "note"],
        ["G1", "1.5", "up"],
        ["G2", "-0.5", "down"],
    ])
    patch_llm(monkeypatch, llm_reply({
        "input_type": "de", "gene_col": "gene", "logfc_col": "note",
        "padj_col": None, "expr_cols": [], "confidence": 0.9, "reason": "misjudged"}))
    m = ip.profile_input(src, log=lambda *_: None)
    assert m["detection"]["final"]["logfc_col"] == "logFC"
    header = list(csv.reader(open(m["outputs"]["de_table"])))[0]
    assert "note" in header                          # invalid column only dropped from roles, kept verbatim


def test_llm_unavailable_code_only(de_csv, monkeypatch):
    patch_llm(monkeypatch, llm_reply(None, "error"))
    m = ip.profile_input(de_csv, log=lambda *_: None)
    assert m["detection"]["resolution"] == "code_only"
    assert m["detection"]["final"]["input_type"] == "de"


def test_no_llm_flag(de_csv, monkeypatch):
    calls: list = []
    patch_llm(monkeypatch, llm_reply(None, "error"), calls)
    ip.profile_input(de_csv, use_llm=False, log=lambda *_: None)
    assert calls == []


def test_expression_table(tmp_path, monkeypatch):
    src = write_csv(tmp_path / "expr.csv", [
        ["gene", "baseMean", "padj"],
        ["G1", "120.5", "0.01"],
        ["G2", "80.0", "0.04"],
    ])
    patch_llm(monkeypatch, llm_reply({
        "input_type": "expression", "gene_col": "gene", "logfc_col": None,
        "padj_col": "padj", "expr_cols": ["baseMean"], "confidence": 0.9, "reason": "all positive"}))
    m = ip.profile_input(src, log=lambda *_: None)
    assert m["detection"]["final"]["input_type"] == "expression"
    rows = list(csv.reader(open(m["outputs"]["expression_table"])))
    assert rows[0][:2] == ["gene", "expression"]
    assert rows[1] == ["G1", "120.5", "0.01"]
    assert "de_table" not in m["outputs"]


def test_multiple_logfc_first_taken(tmp_path, monkeypatch):
    src = write_csv(tmp_path / "multi.csv", [
        ["gene", "d1_FC", "d2_FC"],
        ["G1", "1.0", "4.0"],
        ["G2", "-2.0", "5.0"],
    ])
    patch_llm(monkeypatch, llm_reply(None, "error"))
    m = ip.profile_input(src, log=lambda *_: None)
    assert m["detection"]["final"]["logfc_col"] == "d1_FC"
    rows = list(csv.reader(open(m["outputs"]["de_table"])))
    assert rows[0] == ["gene", "logFC", "d2_FC"]     # remaining logFC columns kept verbatim


def test_tab_delimited(tmp_path, monkeypatch):
    src = write_csv(tmp_path / "tab.csv", [DE_HEADER, *DE_ROWS], delim="\t")
    patch_llm(monkeypatch, llm_reply(None, "error"))
    m = ip.profile_input(src, log=lambda *_: None)
    assert m["table"]["delimiter"] == "\t"
    assert m["detection"]["final"]["input_type"] == "de"


# ---------- cache / manual override / edge cases ----------
def test_cache_hit_and_force(tmp_path, monkeypatch):
    src = write_csv(tmp_path / "erfVII.csv", [DE_HEADER, *DE_ROWS])
    calls = {"n": 0}

    def counting(*a, **k):
        calls["n"] += 1
        return llm_reply(None, "error")
        return llm_reply(None, "error")
    monkeypatch.setattr(ip, "judge_by_llm", counting)
    ip.profile_input(src, log=lambda *_: None)
    ip.profile_input(src, log=lambda *_: None)       # second call should hit the cache
    assert calls["n"] == 1
    m = ip.profile_input(src, force=True, log=lambda *_: None)  # force recompute
    assert calls["n"] == 2 and m["detection"]["resolution"] == "code_only"


def test_cache_invalidated_by_content_change(tmp_path, monkeypatch):
    patch_llm(monkeypatch, llm_reply(None, "error"))
    src = write_csv(tmp_path / "x.csv", [["gene"], ["G1"]])
    ip.profile_input(src, log=lambda *_: None)
    write_csv(src, [["gene"], ["G1"], ["G2"]])       # content changed -> cache invalidated
    m = ip.profile_input(src, log=lambda *_: None)
    assert m["stats"]["n_unique_genes"] == 2


def test_manual_override(de_csv, tmp_path):
    m = ip.profile_input(de_csv, logfc_col="erfVII vs WT (Hypo)_FC",
                         padj_col="erfVII vs WT (Hypo)_FDR", log=lambda *_: None)
    assert m["detection"]["resolution"] == "manual"
    assert m["detection"]["final"]["input_type"] == "de"
    assert m["stats"]["n_up"] == 2


def test_bad_input_type_raises(tmp_path):
    write_csv(tmp_path / "genes_only.csv", [["gene"], ["G1"]])
    with pytest.raises(ValueError, match="logFC"):
        ip.profile_input(tmp_path / "genes_only.csv", input_type="de",
                         log=lambda *_: None)


def test_empty_and_missing(tmp_path):
    with pytest.raises(FileNotFoundError):
        ip.profile_input(tmp_path / "nope.csv", log=lambda *_: None)
    empty = tmp_path / "empty.csv"
    empty.write_text("\n\n", encoding="utf-8")
    with pytest.raises(ValueError, match="empty"):
        ip.profile_input(empty, log=lambda *_: None)


def test_real_llm_reply_contract(de_csv, monkeypatch):
    """_roles_from_reply: case/whitespace tolerance for column names + unknown header columns rejected."""
    profiles = ip.column_profiles(ip.read_table(de_csv)[0], True)[1]
    name_map = {ip._norm(p.name): p for p in profiles}
    roles, notes = ip._roles_from_reply({
        "gene_col": " GeneID ", "logfc_col": "erfVII vs WT (Hypo)_FC",
        "padj_col": "not_exist", "expr_cols": ["Gene Name"],
    }, name_map)
    assert roles.gene_col == "GeneID"
    assert roles.logfc_col == "erfVII vs WT (Hypo)_FC"
    assert roles.padj_col is None and not roles.expr_cols
    assert len(notes) == 2
    assert json.dumps(roles.as_dict())               # serializable
