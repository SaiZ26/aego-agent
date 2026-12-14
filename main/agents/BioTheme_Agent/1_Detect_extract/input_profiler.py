#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""input_profiler.py -- BioTheme_Agent/1_Detect_extract core: input gene-table identification + split/extract

Three input types:
    gene_only    gene IDs only (single column, or multiple columns with no logFC/expression signal)
    de           logFC differential-expression results (may carry padj / abundance and other statistical columns)
    expression   no logFC, but abundance columns present (baseMean/TPM/FPKM/RPKM/CPM/counts ...)

Decision flow (fast paths first; the LLM is called only when needed):
    single column            -> gene_only (zero LLM)
    multi-col, no signal     -> gene_only, gene column identified by header, first column if no hit (zero LLM)
    multi-col with signal    -> detect_by_code (column profiles + role detection)
                              -> judge_by_llm  (header + column profiles + first 5 rows -> strict JSON verdict)
                              -> fuse          (manual override > LLM [must pass code validation] > code; type derived from fused column roles)
                              -> extract

Outputs (cached in <stem>.parsed/ next to the input file):
    genes.csv             single gene column, deduplicated, order preserved (always written)
    de_table.csv          gene, logFC, padj?, baseMean? + remaining statistical columns kept under original names (type=de)
    expression_table.csv  gene, expression, <remaining columns kept under original names>          (type=expression)
    input_profile.json    decision process and output inventory (cache key: sha256 + rules version + LLM model + override params)
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import os
import re
import time
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Callable

# Column-name matching rules version: update together with any rule change so old caches are invalidated automatically
RULES_VERSION = "2026-11-27"

# Header identification (normalized): common gene-list header names
GENE_HEADER_NAMES = {"gene", "geneid", "genes", "geneids", "id", "ids",
                     "locus", "locusid", "tairid", "entrezid"}
# padj / abundance column names (exact match after normalization + suffix match)
PADJ_NAMES = {"padj", "padjvalue", "fdr", "qvalue", "adjp", "adjpval", "adjpvalue", "padjval"}
EXPR_NAMES = {"basemean", "fpkm", "tpm", "rpkm", "cpm", "count", "counts",
              "expression", "expr", "avgexpr", "meanexpr", "exprmean", "abundance"}
EXPR_SUFFIXES = ("tpm", "fpkm", "rpkm", "cpm", "counts", "count", "expr")

NUMERIC_RATIO_MIN = 0.8   # minimum parseable-number ratio for candidate logFC/abundance columns
SAMPLE_ROWS = 5           # sample rows attached to the LLM judgment
CELL_TRUNC = 40           # sample cell truncation length
LLM_TIMEOUT = 120         # per-request LLM timeout (seconds)
LLM_ATTEMPTS = 2          # LLM request attempts


# =========================================================
# Column-name normalization and role matching
# =========================================================
def _norm(name: str) -> str:
    return re.sub(r"[\s_\-\.()\[\]]+", "", name.strip().lower())


def _try_float(cell: str) -> float | None:
    try:
        return float(cell)
    except (TypeError, ValueError):
        return None


def _is_logfc(name: str) -> bool:
    n = _norm(name)
    if n in ("fc", "foldchange"):
        return True
    if "logfc" in n or "log2fc" in n or "lfc" in n or "foldchange" in n:
        return True
    # Follow the run_case_batch convention: comparison columns ending in _FC (e.g. 'erfVII vs WT (Hypo)_FC')
    return n.endswith("fc") and "log" not in n


def _is_padj(name: str) -> bool:
    n = _norm(name)
    return (n in PADJ_NAMES or "padj" in n
            or n.startswith("fdr") or n.endswith("fdr"))


def _is_expr(name: str) -> bool:
    n = _norm(name)
    return n in EXPR_NAMES or n.startswith("expr") or n.endswith(EXPR_SUFFIXES)


# =========================================================
# Data structures
# =========================================================
@dataclass
class ColumnProfile:
    """Single-column profile: name + content statistics (numeric ratio filters text columns named 'expression')."""
    index: int
    name: str
    numeric_ratio: float
    n_unique: int
    examples: list[str]

    def numeric_ok(self) -> bool:
        return self.numeric_ratio >= NUMERIC_RATIO_MIN

    def as_dict(self) -> dict:
        return {"index": self.index, "name": self.name,
                "numeric_ratio": round(self.numeric_ratio, 3),
                "n_unique": self.n_unique, "examples": self.examples}


@dataclass
class Roles:
    """Fused column roles (all expressed as column names)."""
    gene_col: str
    logfc_col: str | None = None
    padj_col: str | None = None
    expr_cols: list[str] = field(default_factory=list)

    def as_dict(self) -> dict:
        return {"gene_col": self.gene_col, "logfc_col": self.logfc_col,
                "padj_col": self.padj_col, "expr_cols": list(self.expr_cols)}

    def __eq__(self, other: object) -> bool:
        return isinstance(other, Roles) and self.as_dict() == other.as_dict()


# =========================================================
# File reading / header detection / column profiles
# =========================================================
def read_table(path: Path) -> tuple[list[list[str]], str, str]:
    """Read CSV/TSV with delimiter sniffing; fall back to gbk when utf-8-sig fails. Returns (rows, delimiter, encoding)."""
    raw = None
    encoding = None
    for enc in ("utf-8-sig", "gbk"):
        try:
            raw = path.read_text(encoding=enc)
            encoding = enc
            break
        except UnicodeDecodeError:
            continue
    if raw is None:
        raw = path.read_text(encoding="utf-8", errors="replace")
        encoding = "utf-8(replace)"
    lines = [ln for ln in raw.splitlines() if ln.strip()]
    if not lines:
        raise ValueError(f"Input file is empty: {path}")
    delim = "\t" if lines[0].count("\t") >= lines[0].count(",") else ","
    rows = [[c.strip() for c in row] for row in csv.reader(lines, delimiter=delim)]
    return rows, delim, encoding


def _gene_like(token: str) -> bool:
    return bool(re.search(r"[A-Za-z]", token) and re.search(r"\d", token))


def looks_like_header(rows: list[list[str]]) -> bool:
    """Whether the first row is a header: single-column uses gene-ID traits; multi-column compares numeric ratios of row 1 vs row 2."""
    if len(rows) < 2:
        return False
    first = rows[0]
    if len(first) == 1:
        token = first[0]
        if token.lower() in GENE_HEADER_NAMES:
            return True
        return (not _gene_like(token)
                and any(r and _gene_like(r[0]) for r in rows[1:]))

    def num_ratio(row: list[str]) -> float:
        vals = [c for c in row[1:] if c]          # numeric ratio over columns other than the first
        return sum(1 for c in vals if _try_float(c) is not None) / len(vals) if vals else 0.0

    return len(first) >= 2 and num_ratio(first) < 0.5 and num_ratio(first) <= num_ratio(rows[1])


def column_profiles(rows: list[list[str]], has_header: bool) -> tuple[list[str], list[ColumnProfile]]:
    """Return (column names, column profiles). Without a header, names are col1/col2/... placeholders."""
    n_cols = max(len(r) for r in rows)
    names = [rows[0][i] if has_header and i < len(rows[0]) and rows[0][i]
             else f"col{i + 1}" for i in range(n_cols)]
    data = rows[1:] if has_header else rows
    profiles: list[ColumnProfile] = []
    for i in range(n_cols):
        cells = [r[i] for r in data if len(r) > i and r[i]]
        numeric = sum(1 for c in cells if _try_float(c) is not None)
        profiles.append(ColumnProfile(
            index=i, name=names[i],
            numeric_ratio=numeric / len(cells) if cells else 0.0,
            n_unique=len(set(cells)),
            examples=[c[:CELL_TRUNC] for c in cells[:3]],
        ))
    return names, profiles


# =========================================================
# Code-based detection
# =========================================================
def detect_by_code(names: list[str], profiles: list[ColumnProfile]) -> Roles:
    """Identify role columns by name rules; when the gene column hits no header name, take the first column."""
    gene = next((p.name for p in profiles if _norm(p.name) in GENE_HEADER_NAMES), names[0])
    gene_idx = names.index(gene)

    def ok(p: ColumnProfile) -> bool:
        return p.index != gene_idx and p.numeric_ok()

    logfc = next((p.name for p in profiles if ok(p) and _is_logfc(p.name)), None)
    padj = next((p.name for p in profiles if ok(p) and _is_padj(p.name)), None)
    exprs = [p.name for p in profiles if ok(p) and _is_expr(p.name)]
    return Roles(gene_col=gene, logfc_col=logfc, padj_col=padj, expr_cols=exprs)


def derive_type(roles: Roles) -> str:
    """Derive the type from column roles (guarantees type and columns always agree)."""
    if roles.logfc_col:
        return "de"
    if roles.expr_cols:
        return "expression"
    return "gene_only"


# =========================================================
# LLM judgment
# =========================================================
def _llm_env() -> tuple[str, str, str]:
    """LLM credentials: process environment variables first, then GLM_* from main/.env."""
    env_file = Path(__file__).resolve().parents[3] / ".env"   # main/.env
    if env_file.is_file():
        for line in env_file.read_text(encoding="utf-8").splitlines():
            line = line.strip()
            if line and not line.startswith("#") and "=" in line:
                k, v = line.split("=", 1)
                os.environ.setdefault(k.strip(), v.strip().strip('"').strip("'"))
    return (os.environ.get("GLM_BASE_URL", ""), os.environ.get("GLM_API_KEY", ""),
            os.environ.get("GLM_MODEL_NAME", ""))


_LLM_SYSTEM = (
    "You are a gene-table format adjudication assistant. The input is the column profiles and "
    "sample rows of a gene CSV/TSV. "
    "Decide which type the table is and give each role's column name. Output a single JSON object, fields: "
    '{"input_type": "gene_only"|"de"|"expression", "gene_col": "column name", '
    '"logfc_col": column name or null, "padj_col": column name or null, "expr_cols": [column names], '
    '"confidence": 0~1, "reason": "one-sentence rationale"}. '
    "Column names must exactly match the provided header; use null or [] for absent roles."
    "The logFC column holds differential-expression fold changes (may be negative, typical range -15~15); "
    "abundance columns hold expression abundance (usually all positive, e.g. baseMean/TPM/FPKM/counts)."
)


def judge_by_llm(source_name: str, delim: str, has_header: bool, n_rows: int,
                 profiles: list[ColumnProfile], sample_rows: list[list[str]],
                 code_roles: Roles, *, api_url: str, api_key: str, model: str) -> dict:
    """Call the LLM to adjudicate input type and column roles. Returns {"status": "ok", "reply": ..., "reason": ...}
    or {"status": "unavailable"|"error", "error": ...}."""
    if not (api_url and api_key and model):
        return {"status": "unavailable", "error": "missing GLM_BASE_URL/GLM_API_KEY/GLM_MODEL_NAME"}
    import requests  # deferred import: fast paths have zero dependencies

    payload = {
        "file": source_name, "delimiter": delim, "has_header": has_header,
        "n_rows": n_rows, "n_cols": len(profiles),
        "columns": [p.as_dict() for p in profiles],
        "sample_rows": [r[:CELL_TRUNC * 4] for r in sample_rows],
        "code_detection": code_roles.as_dict(),
    }
    request = {
        "model": model,
        "messages": [{"role": "system", "content": _LLM_SYSTEM},
                     {"role": "user", "content": json.dumps(payload, ensure_ascii=False)}],
        "temperature": 0, "max_tokens": 2048,
        "response_format": {"type": "json_object"},
    }
    host = api_url.lower()
    if "deepseek" in host:
        request["extra_body"] = {"thinking": {"type": "disabled"}}
    elif "bigmodel" in host or "glm" in host or "kimi" in host or "moonshot" in host:
        request["thinking"] = {"type": "disabled"}

    last_error = ""
    for _ in range(LLM_ATTEMPTS):
        try:
            resp = requests.post(api_url.rstrip("/") + "/chat/completions",
                                 headers={"Authorization": f"Bearer {api_key}",
                                          "Content-Type": "application/json"},
                                 json=request, timeout=LLM_TIMEOUT)
            resp.raise_for_status()
            content = resp.json()["choices"][0]["message"]["content"]
            reply = json.loads(content)
            if not isinstance(reply, dict) or "input_type" not in reply:
                raise ValueError(f"LLM reply missing input_type: {content[:200]}")
            return {"status": "ok", "reply": reply}
        except Exception as exc:  # noqa: BLE001 -- any failure degrades, never blocks
            last_error = f"{type(exc).__name__}: {exc}"
    return {"status": "error", "error": last_error}


# =========================================================
# Fusion: manual override > LLM (must pass code validation) > code
# =========================================================
def _roles_from_reply(reply: dict, name_map: dict[str, ColumnProfile]) -> tuple[Roles, list[str]]:
    """Validate each column name in the LLM reply (exists + numeric ratio); drop invalid fields and record notes."""
    notes: list[str] = []

    def valid(col: Any) -> ColumnProfile | None:
        p = name_map.get(_norm(str(col))) if col else None
        return p if p is not None and (p.numeric_ok() or p.name.lower() in GENE_HEADER_NAMES) else None

    roles = Roles(gene_col="")
    gene_p = valid(reply.get("gene_col"))
    if gene_p is None:
        notes.append(f"gene_col '{reply.get('gene_col')}' invalid, keeping code result")
    else:
        roles.gene_col = gene_p.name

    lfc = valid(reply.get("logfc_col"))
    if reply.get("logfc_col") and lfc is None:
        notes.append(f"logfc_col '{reply['logfc_col']}' is not a numeric column, dropped")
    roles.logfc_col = lfc.name if lfc else None

    padj = valid(reply.get("padj_col"))
    if reply.get("padj_col") and padj is None:
        notes.append(f"padj_col '{reply['padj_col']}' is not a numeric column, dropped")
    roles.padj_col = padj.name if padj else None

    for col in reply.get("expr_cols") or []:
        p = valid(col)
        if p is None:
            notes.append(f"expr_col '{col}' is not a numeric column, dropped")
        elif p.name not in roles.expr_cols:
            roles.expr_cols.append(p.name)
    if not roles.gene_col:
        return None, notes
    return roles, notes


def fuse(code_roles: Roles, llm_result: dict,
         name_map: dict[str, ColumnProfile]) -> tuple[Roles, str, list[str]]:
    """Fuse code and LLM results. Returns (final roles, resolution, notes)."""
    if llm_result.get("status") != "ok":
        return code_roles, "code_only", [f"LLM {llm_result.get('status')}: "
                                         f"{llm_result.get('error', '')}"[:120]]
    llm_roles, notes = _roles_from_reply(llm_result["reply"], name_map)
    if llm_roles is None:
        notes.append("LLM reply yielded no valid gene column; falling back entirely to code result")
        return code_roles, "code_only", notes

    merged = Roles(gene_col=llm_roles.gene_col)
    # logFC/padj: adopt the LLM column when valid (including odd names code missed), otherwise keep the code result
    merged.logfc_col = llm_roles.logfc_col or code_roles.logfc_col
    merged.padj_col = llm_roles.padj_col or code_roles.padj_col
    # Abundance columns: code ∪ LLM (dedup, order preserved)
    merged.expr_cols = list(dict.fromkeys(code_roles.expr_cols + llm_roles.expr_cols))
    resolution = "agree" if merged == code_roles else "llm_override"
    if resolution == "llm_override":
        notes.append(f"LLM override: {llm_result['reply'].get('reason', '')}")
    return merged, resolution, notes


# =========================================================
# Extraction and output
# =========================================================
def _write_csv(path: Path, header: list[str], rows: list[list[str]]) -> None:
    with path.open("w", newline="", encoding="utf-8") as fh:
        csv.writer(fh).writerows([header, *rows])


def _pick_expr_primary(roles: Roles) -> str | None:
    """Primary abundance column: baseMean first, otherwise the first abundance column."""
    if not roles.expr_cols:
        return None
    base = next((c for c in roles.expr_cols if _norm(c) == "basemean"), None)
    return base or roles.expr_cols[0]


def extract(rows: list[list[str]], has_header: bool, roles: Roles, final_type: str,
            out_dir: Path) -> tuple[dict, dict]:
    """Split and write outputs by final roles. Returns (outputs path map, stats)."""
    n_cols = max(len(r) for r in rows)
    col_names = [rows[0][i] if has_header and i < len(rows[0]) and rows[0][i]
                 else f"col{i + 1}" for i in range(n_cols)]
    data = rows[1:] if has_header else rows

    gene_i = col_names.index(roles.gene_col)
    logfc_i = col_names.index(roles.logfc_col) if roles.logfc_col else None
    padj_i = col_names.index(roles.padj_col) if roles.padj_col else None
    primary_expr = _pick_expr_primary(roles)
    expr_i = col_names.index(primary_expr) if primary_expr else None
    used = {gene_i, *[i for i in (logfc_i, padj_i, expr_i) if i is not None]}
    extras = [(i, col_names[i]) for i in range(n_cols) if i not in used]

    # --- genes.csv: single gene column, dedup, order preserved ---
    genes: list[str] = []
    seen: set[str] = set()
    n_rows_with_gene = 0
    for r in data:
        g = r[gene_i] if len(r) > gene_i else ""
        if not g:
            continue
        n_rows_with_gene += 1
        if g not in seen:
            seen.add(g)
            genes.append(g)
    genes_path = out_dir / "genes.csv"
    _write_csv(genes_path, ["gene"], [[g] for g in genes])

    outputs: dict[str, str] = {"genes_csv": str(genes_path)}
    stats: dict[str, Any] = {"n_genes": n_rows_with_gene, "n_unique_genes": len(genes)}

    # --- DE table / abundance table ---
    def _rows_with_gene() -> list[list[str]]:
        return [r for r in data if len(r) > gene_i and r[gene_i]]

    if final_type == "de":
        header = ["gene", "logFC"]
        if padj_i is not None:
            header.append("padj")
        if expr_i is not None:
            header.append("baseMean")
        header += [nm for _, nm in extras]
        body = []
        up = down = n_lfc = 0
        stats_seen: set[str] = set()
        for r in _rows_with_gene():
            row = [r[gene_i], r[logfc_i]]
            val = _try_float(r[logfc_i])
            if r[gene_i] not in stats_seen:   # stats dedup by gene, count first occurrence only
                stats_seen.add(r[gene_i])
                if val is not None:
                    n_lfc += 1
                    up += val > 0
                    down += val < 0
            if padj_i is not None:
                row.append(r[padj_i])
            if expr_i is not None:
                row.append(r[expr_i])
            row += [r[i] if len(r) > i else "" for i, _ in extras]
            body.append(row)
        de_path = out_dir / "de_table.csv"
        _write_csv(de_path, header, body)
        outputs["de_table"] = str(de_path)
        stats |= {"n_with_logfc": n_lfc, "n_up": up, "n_down": down}

    elif final_type == "expression":
        header = ["gene", "expression"]
        if padj_i is not None:
            header.append("padj")
        header += [nm for _, nm in extras]
        body = []
        for r in _rows_with_gene():
            row = [r[gene_i], r[expr_i]]
            if padj_i is not None:
                row.append(r[padj_i])
            row += [r[i] if len(r) > i else "" for i, _ in extras]
            body.append(row)
        expr_path = out_dir / "expression_table.csv"
        _write_csv(expr_path, header, body)
        outputs["expression_table"] = str(expr_path)
        stats["expression_primary_col"] = primary_expr

    return outputs, stats


# =========================================================
# Caching and main entry
# =========================================================
def _source_fingerprint(path: Path) -> dict:
    import hashlib
    data = path.read_bytes()
    return {"path": str(path.resolve()), "sha256": hashlib.sha256(data).hexdigest(),
            "size": len(data), "mtime": path.stat().st_mtime}


def _cache_hit(out_dir: Path, fp: dict, key_extra: dict) -> dict | None:
    """Manifest exists with matching fingerprint/params and all outputs present -> reuse directly."""
    manifest_path = out_dir / "input_profile.json"
    if not manifest_path.is_file():
        return None
    try:
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
        return None
    if manifest.get("rules_version") != RULES_VERSION:
        return None
    if manifest.get("source", {}).get("sha256") != fp["sha256"]:
        return None
    if manifest.get("cache_key") != key_extra:
        return None
    outputs = manifest.get("outputs", {})
    if not outputs.get("genes_csv") or not all(Path(v).is_file() for v in outputs.values()):
        return None
    return manifest


def profile_input(input_path: str | Path, out_dir: str | Path | None = None, *,
                  input_type: str | None = None, gene_col: str | None = None,
                  logfc_col: str | None = None, padj_col: str | None = None,
                  expr_cols: str | None = None, use_llm: bool = True,
                  api_url: str | None = None, api_key: str | None = None,
                  model: str | None = None, force: bool = False,
                  log: Callable[[str], None] = print) -> dict:
    """Main entry: identify + split + write manifest. Returns the contents of input_profile.json.

    With a manual override (any of input_type/gene_col/logfc_col/padj_col/expr_cols given),
    the LLM is skipped and resolution=manual."""
    src = Path(input_path)
    if not src.is_file():
        raise FileNotFoundError(f"Input gene file does not exist: {src}")
    dest = Path(out_dir) if out_dir else src.parent / f"{src.stem}.parsed"
    fp = _source_fingerprint(src)
    overrides = {"input_type": input_type, "gene_col": gene_col,
                 "logfc_col": logfc_col, "padj_col": padj_col,
                 "expr_cols": expr_cols}
    env_url, env_key, env_model = _llm_env()
    llm_cfg = {"enabled": use_llm, "model": model or env_model}
    cache_key = {"overrides": {k: v for k, v in overrides.items() if v},
                 "llm": llm_cfg, "rules_version": RULES_VERSION}

    if not force:
        cached = _cache_hit(dest, fp, cache_key)
        if cached is not None:
            log(f"[InputParse] cache hit ({dest}); use --force to recompute")
            return cached

    rows, delim, encoding = read_table(src)
    has_header = looks_like_header(rows)
    names, profiles = column_profiles(rows, has_header)
    name_map = {_norm(p.name): p for p in profiles}
    sample_rows = (rows[1:] if has_header else rows)[:SAMPLE_ROWS]
    data_cols = max((len(r) for r in (rows[1:] if has_header else rows)), default=0)

    manual_given = any(overrides.values())
    if manual_given:
        roles = _manual_roles(overrides, names, name_map, log)
        final_type = overrides["input_type"] or derive_type(roles)
        resolution = "manual"
        llm_result: dict = {"status": "unavailable", "error": "manual override, LLM skipped"}
    elif data_cols <= 1:
        roles = Roles(gene_col=names[0])
        final_type = "gene_only"
        resolution = "single_column"
        llm_result = {"status": "unavailable", "error": "single-column input, LLM skipped"}
    else:
        code_roles = detect_by_code(names, profiles)
        if not code_roles.logfc_col and not code_roles.expr_cols:
            roles = code_roles
            final_type = "gene_only"
            resolution = "no_signal"
            llm_result = {"status": "unavailable", "error": "multiple columns but no logFC/abundance signal, LLM skipped"}
            log("[InputParse] no logFC / abundance column found -> treating as a pure gene table (zero LLM)")
        else:
            llm_result = (judge_by_llm(
                src.name, delim, has_header, len(rows) - int(has_header), profiles,
                sample_rows, code_roles,
                api_url=api_url or env_url, api_key=api_key or env_key,
                model=model or env_model) if use_llm
                else {"status": "unavailable", "error": "--no_llm"})
            roles, resolution, fuse_notes = fuse(code_roles, llm_result, name_map)
            for note in fuse_notes:
                log(f"[InputParse] {note}")
            final_type = derive_type(roles)

    if roles.gene_col not in names:
        raise ValueError(f"Gene column '{roles.gene_col}' not in header: {names}")
    if final_type == "de" and not roles.logfc_col:
        raise ValueError("type=de requires a logFC column (--logfc_col)")
    if final_type == "expression" and not roles.expr_cols:
        raise ValueError("type=expression requires abundance columns (--expr_cols)")

    dest.mkdir(parents=True, exist_ok=True)
    outputs, stats = extract(rows, has_header, roles, final_type, dest)

    manifest = {
        "schema_version": 1,
        "rules_version": RULES_VERSION,
        "cache_key": cache_key,
        "generated_at": time.strftime("%Y-%m-%dT%H:%M:%S"),
        "source": fp,
        "table": {"delimiter": delim, "encoding": encoding, "has_header": has_header,
                  "n_rows": len(rows) - int(has_header), "n_cols": len(names)},
        "column_profiles": [p.as_dict() for p in profiles],
        "detection": {
            "code": detect_by_code(names, profiles).as_dict(),
            "llm": llm_result.get("reply") or {"status": llm_result.get("status"),
                                               "error": llm_result.get("error")},
            "final": {**roles.as_dict(), "input_type": final_type, **outputs},
            "resolution": resolution,
        },
        "llm": llm_cfg,
        "outputs": outputs,
        "stats": stats,
    }
    (dest / "input_profile.json").write_text(
        json.dumps(manifest, ensure_ascii=False, indent=2), encoding="utf-8")

    log(f"[InputParse] type={final_type} (resolution={resolution}), "
        f"{stats['n_genes']} genes (unique {stats['n_unique_genes']})"
        + (f"; up {stats['n_up']} / down {stats['n_down']}" if "n_up" in stats else ""))
    role_desc = [f"gene ← '{roles.gene_col}'"]
    if roles.logfc_col:
        role_desc.append(f"logFC ← '{roles.logfc_col}'")
    if roles.padj_col:
        role_desc.append(f"padj ← '{roles.padj_col}'")
    if primary_expr := _pick_expr_primary(roles):
        role_desc.append(f"abundance <- '{primary_expr}'")
    log(f"[InputParse] {'; '.join(role_desc)}")
    log(f"[InputParse] outputs: {', '.join(Path(v).name for v in outputs.values())}"
        f" + input_profile.json ({dest})")
    return manifest


def _manual_roles(overrides: dict, names: list[str],
                  name_map: dict[str, ColumnProfile], log: Callable[[str], None]) -> Roles:
    """Manual override: adopt directly after validating the columns exist; missing items fall back to header rules."""
    def must(col: str | None, role: str, numeric: bool) -> str | None:
        if col is None:
            return None
        p = name_map.get(_norm(col))
        if p is None:
            raise ValueError(f"{role} column '{col}' not in header: {names}")
        if numeric and not p.numeric_ok():
            raise ValueError(f"{role} column '{col}' numeric parse ratio too low ({p.numeric_ratio:.0%})")
        return p.name

    gene_col = must(overrides["gene_col"], "gene", numeric=False) or names[0]
    expr_list = ([c.strip() for c in overrides["expr_cols"].split(",") if c.strip()]
                 if overrides["expr_cols"] else None)
    roles = Roles(
        gene_col=gene_col,
        logfc_col=must(overrides["logfc_col"], "logFC", numeric=True),
        padj_col=must(overrides["padj_col"], "padj", numeric=True),
        expr_cols=[c for c in (must(c, "abundance", numeric=True) for c in (expr_list or [])) if c],
    )
    if not overrides["gene_col"] or not overrides["logfc_col"] and not overrides["expr_cols"]:
        base = detect_by_code(names, list(name_map.values()))
        roles.gene_col = gene_col
        roles.logfc_col = roles.logfc_col or base.logfc_col
        roles.padj_col = roles.padj_col or base.padj_col
        roles.expr_cols = roles.expr_cols or base.expr_cols
    return roles


# =========================================================
# CLI
# =========================================================
def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Identify input gene-table type (gene_only/de/expression) and split/extract")
    parser.add_argument("--input_genes", required=True, help="input gene CSV/TSV")
    parser.add_argument("--out_dir", default=None,
                        help="output directory (default <input dir>/<filename>.parsed/)")
    parser.add_argument("--input_type", choices=["gene_only", "de", "expression"],
                        default=None, help="manual type (default: auto-detected)")
    parser.add_argument("--gene_col", default=None, help="manual gene column name")
    parser.add_argument("--logfc_col", default=None, help="manual logFC column name")
    parser.add_argument("--padj_col", default=None, help="manual padj/FDR column name")
    parser.add_argument("--expr_cols", default=None,
                        help="manual abundance column names (comma-separated)")
    parser.add_argument("--no_llm", action="store_true", help="disable LLM judgment (code rules only)")
    parser.add_argument("--api_url", default=None, help="override GLM_BASE_URL")
    parser.add_argument("--api_key", default=None, help="override GLM_API_KEY")
    parser.add_argument("--llm_model", default=None, help="override GLM_MODEL_NAME")
    parser.add_argument("--force", action="store_true", help="ignore cache and recompute")
    return parser


def main(argv: list[str] | None = None) -> None:
    args = build_parser().parse_args(argv)
    t0 = time.perf_counter()
    profile_input(
        args.input_genes, args.out_dir,
        input_type=args.input_type, gene_col=args.gene_col,
        logfc_col=args.logfc_col, padj_col=args.padj_col, expr_cols=args.expr_cols,
        use_llm=not args.no_llm, api_url=args.api_url, api_key=args.api_key,
        model=args.llm_model, force=args.force,
    )
    print(f"[timing] BioTheme_Agent/1_Detect_extract\t{time.perf_counter() - t0:.1f}")


if __name__ == "__main__":
    main()
