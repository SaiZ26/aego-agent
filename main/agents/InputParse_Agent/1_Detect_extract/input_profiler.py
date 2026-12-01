#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""input_profiler.py — InputParse_Agent 核心: 输入基因表识别 + 拆分提取

三类输入:
    gene_only    只有基因 ID (单列, 或多列但无 logFC/表达量信号)
    de           含 logFC 差异表达结果 (可带 padj / 表达量等统计列)
    expression   无 logFC, 但有表达量列 (baseMean/TPM/FPKM/RPKM/CPM/counts ...)

判定流程 (快路径优先, LLM 只在必要时调用):
    单列          → gene_only (零 LLM)
    多列无信号    → gene_only, 基因列按表头识别、无命中取第一列 (零 LLM)
    多列有信号    → detect_by_code (列画像 + 角色识别)
                  → judge_by_llm  (表头 + 列画像 + 前 5 行 → 严格 JSON 判定)
                  → fuse          (手动覆盖 > LLM[须过代码校验] > 代码; 类型由融合后列角色推导)
                  → extract

产物 (缓存于输入文件同目录 <stem>.parsed/):
    genes.csv             单列 gene, 去重保序 (恒生成)
    de_table.csv          gene, logFC, padj?, baseMean? + 其余统计列原名保留 (type=de)
    expression_table.csv  gene, expression, <其余列原名保留>          (type=expression)
    input_profile.json    判定过程与产物清单 (缓存键: sha256 + 规则版本 + LLM 模型 + 覆盖参数)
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

# 列名匹配规则版本: 变更匹配规则时同步更新, 使旧缓存自动失效
RULES_VERSION = "2026-11-27"

# 表头识别 (归一化后): 常见基因列表头名
GENE_HEADER_NAMES = {"gene", "geneid", "genes", "geneids", "id", "ids",
                     "locus", "locusid", "tairid", "entrezid"}
# padj / 表达量列名 (归一化后精确匹配 + 后缀匹配)
PADJ_NAMES = {"padj", "padjvalue", "fdr", "qvalue", "adjp", "adjpval", "adjpvalue", "padjval"}
EXPR_NAMES = {"basemean", "fpkm", "tpm", "rpkm", "cpm", "count", "counts",
              "expression", "expr", "avgexpr", "meanexpr", "exprmean", "abundance"}
EXPR_SUFFIXES = ("tpm", "fpkm", "rpkm", "cpm", "counts", "count", "expr")

NUMERIC_RATIO_MIN = 0.8   # 候选 logFC/表达量列的数字可解析率下限
SAMPLE_ROWS = 5           # LLM 判断附带的样例行数
CELL_TRUNC = 40           # 样例单元格截断长度
LLM_TIMEOUT = 120         # LLM 单次请求超时 (秒)
LLM_ATTEMPTS = 2          # LLM 请求尝试次数


# =========================================================
# 列名归一化与角色匹配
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
    # 沿用 run_case_batch 约定: 以 _FC 结尾的对比名列 (如 'erfVII vs WT (Hypo)_FC')
    return n.endswith("fc") and "log" not in n


def _is_padj(name: str) -> bool:
    n = _norm(name)
    return (n in PADJ_NAMES or "padj" in n
            or n.startswith("fdr") or n.endswith("fdr"))


def _is_expr(name: str) -> bool:
    n = _norm(name)
    return n in EXPR_NAMES or n.startswith("expr") or n.endswith(EXPR_SUFFIXES)


# =========================================================
# 数据结构
# =========================================================
@dataclass
class ColumnProfile:
    """单列画像: 名字 + 内容统计 (数字率用于过滤名为 expression 的文本列)。"""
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
    """融合后的列角色 (均以列名表示)。"""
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
# 文件读取 / 表头判定 / 列画像
# =========================================================
def read_table(path: Path) -> tuple[list[list[str]], str, str]:
    """读 CSV/TSV, 嗅探分隔符; utf-8-sig 失败回退 gbk。返回 (行, 分隔符, 编码)。"""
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
        raise ValueError(f"输入文件为空: {path}")
    delim = "\t" if lines[0].count("\t") >= lines[0].count(",") else ","
    rows = [[c.strip() for c in row] for row in csv.reader(lines, delimiter=delim)]
    return rows, delim, encoding


def _gene_like(token: str) -> bool:
    return bool(re.search(r"[A-Za-z]", token) and re.search(r"\d", token))


def looks_like_header(rows: list[list[str]]) -> bool:
    """首行是否表头: 单列用基因 ID 特征; 多列用首行/次行数字占比对比。"""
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
        vals = [c for c in row[1:] if c]          # 除第一列外看数字率
        return sum(1 for c in vals if _try_float(c) is not None) / len(vals) if vals else 0.0

    return len(first) >= 2 and num_ratio(first) < 0.5 and num_ratio(first) <= num_ratio(rows[1])


def column_profiles(rows: list[list[str]], has_header: bool) -> tuple[list[str], list[ColumnProfile]]:
    """返回 (列名列表, 列画像列表)。无表头时列名用 col1/col2/... 占位。"""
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
# 代码检测
# =========================================================
def detect_by_code(names: list[str], profiles: list[ColumnProfile]) -> Roles:
    """列名规则识别各角色列; 基因列无表头命中时取第一列。"""
    gene = next((p.name for p in profiles if _norm(p.name) in GENE_HEADER_NAMES), names[0])
    gene_idx = names.index(gene)

    def ok(p: ColumnProfile) -> bool:
        return p.index != gene_idx and p.numeric_ok()

    logfc = next((p.name for p in profiles if ok(p) and _is_logfc(p.name)), None)
    padj = next((p.name for p in profiles if ok(p) and _is_padj(p.name)), None)
    exprs = [p.name for p in profiles if ok(p) and _is_expr(p.name)]
    return Roles(gene_col=gene, logfc_col=logfc, padj_col=padj, expr_cols=exprs)


def derive_type(roles: Roles) -> str:
    """类型由列角色推导 (保证类型与列永远一致)。"""
    if roles.logfc_col:
        return "de"
    if roles.expr_cols:
        return "expression"
    return "gene_only"


# =========================================================
# LLM 判断
# =========================================================
def _llm_env() -> tuple[str, str, str]:
    """LLM 凭证: 进程环境变量优先, 其次 main/.env 的 GLM_*。"""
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
    "你是基因表格式判定助手。输入是基因 CSV/TSV 的列画像与样例行。"
    "请判断该表属于哪类并给出各角色列名。只输出一个 JSON 对象, 字段: "
    '{"input_type": "gene_only"|"de"|"expression", "gene_col": "列名", '
    '"logfc_col": 列名或null, "padj_col": 列名或null, "expr_cols": [列名], '
    '"confidence": 0~1, "reason": "一句话理由"}。'
    "列名必须与提供的表头完全一致; 不存在的角色填 null 或 []。"
    "logFC 列是差异表达倍数变化 (可含负值, 典型范围 -15~15); "
    "表达量列是表达丰度 (通常全为正, 如 baseMean/TPM/FPKM/counts)。"
)


def judge_by_llm(source_name: str, delim: str, has_header: bool, n_rows: int,
                 profiles: list[ColumnProfile], sample_rows: list[list[str]],
                 code_roles: Roles, *, api_url: str, api_key: str, model: str) -> dict:
    """调 LLM 判定输入类型与列角色。返回 {"status": "ok", "reply": ..., "reason": ...}
    或 {"status": "unavailable"|"error", "error": ...}。"""
    if not (api_url and api_key and model):
        return {"status": "unavailable", "error": "缺少 GLM_BASE_URL/GLM_API_KEY/GLM_MODEL_NAME"}
    import requests  # 延迟导入: 快路径完全零依赖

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
                raise ValueError(f"LLM 返回缺少 input_type: {content[:200]}")
            return {"status": "ok", "reply": reply}
        except Exception as exc:  # noqa: BLE001 — 任何失败都降级, 不阻断
            last_error = f"{type(exc).__name__}: {exc}"
    return {"status": "error", "error": last_error}


# =========================================================
# 融合: 手动覆盖 > LLM (须过代码校验) > 代码
# =========================================================
def _roles_from_reply(reply: dict, name_map: dict[str, ColumnProfile]) -> tuple[Roles, list[str]]:
    """校验 LLM 返回的每个列名 (存在 + 数字率); 非法字段丢弃并记 note。"""
    notes: list[str] = []

    def valid(col: Any) -> ColumnProfile | None:
        p = name_map.get(_norm(str(col))) if col else None
        return p if p is not None and (p.numeric_ok() or p.name.lower() in GENE_HEADER_NAMES) else None

    roles = Roles(gene_col="")
    gene_p = valid(reply.get("gene_col"))
    if gene_p is None:
        notes.append(f"gene_col '{reply.get('gene_col')}' 非法, 保留代码结果")
    else:
        roles.gene_col = gene_p.name

    lfc = valid(reply.get("logfc_col"))
    if reply.get("logfc_col") and lfc is None:
        notes.append(f"logfc_col '{reply['logfc_col']}' 非数字列, 已丢弃")
    roles.logfc_col = lfc.name if lfc else None

    padj = valid(reply.get("padj_col"))
    if reply.get("padj_col") and padj is None:
        notes.append(f"padj_col '{reply['padj_col']}' 非数字列, 已丢弃")
    roles.padj_col = padj.name if padj else None

    for col in reply.get("expr_cols") or []:
        p = valid(col)
        if p is None:
            notes.append(f"expr_col '{col}' 非数字列, 已丢弃")
        elif p.name not in roles.expr_cols:
            roles.expr_cols.append(p.name)
    if not roles.gene_col:
        return None, notes
    return roles, notes


def fuse(code_roles: Roles, llm_result: dict,
         name_map: dict[str, ColumnProfile]) -> tuple[Roles, str, list[str]]:
    """融合代码与 LLM 结果。返回 (最终角色, resolution, notes)。"""
    if llm_result.get("status") != "ok":
        return code_roles, "code_only", [f"LLM {llm_result.get('status')}: "
                                         f"{llm_result.get('error', '')}"[:120]]
    llm_roles, notes = _roles_from_reply(llm_result["reply"], name_map)
    if llm_roles is None:
        notes.append("LLM 返回无法解析出有效基因列, 完全采用代码结果")
        return code_roles, "code_only", notes

    merged = Roles(gene_col=llm_roles.gene_col)
    # logFC/padj: LLM 给出合法列则采纳 (包括代码漏判的怪名), 否则保留代码结果
    merged.logfc_col = llm_roles.logfc_col or code_roles.logfc_col
    merged.padj_col = llm_roles.padj_col or code_roles.padj_col
    # 表达量列: 代码 ∪ LLM (去重保序)
    merged.expr_cols = list(dict.fromkeys(code_roles.expr_cols + llm_roles.expr_cols))
    resolution = "agree" if merged == code_roles else "llm_override"
    if resolution == "llm_override":
        notes.append(f"LLM 覆盖: {llm_result['reply'].get('reason', '')}")
    return merged, resolution, notes


# =========================================================
# 提取与写出
# =========================================================
def _write_csv(path: Path, header: list[str], rows: list[list[str]]) -> None:
    with path.open("w", newline="", encoding="utf-8") as fh:
        csv.writer(fh).writerows([header, *rows])


def _pick_expr_primary(roles: Roles) -> str | None:
    """主表达量列: baseMean 优先, 否则首个表达量列。"""
    if not roles.expr_cols:
        return None
    base = next((c for c in roles.expr_cols if _norm(c) == "basemean"), None)
    return base or roles.expr_cols[0]


def extract(rows: list[list[str]], has_header: bool, roles: Roles, final_type: str,
            out_dir: Path) -> tuple[dict, dict]:
    """按最终角色拆分写出。返回 (outputs 路径表, stats 统计)。"""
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

    # --- genes.csv: 单列 gene, 去重保序 ---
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

    # --- DE 表 / 表达量表 ---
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
            if r[gene_i] not in stats_seen:   # 统计按基因去重, 只看首次出现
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
# 缓存与主入口
# =========================================================
def _source_fingerprint(path: Path) -> dict:
    import hashlib
    data = path.read_bytes()
    return {"path": str(path.resolve()), "sha256": hashlib.sha256(data).hexdigest(),
            "size": len(data), "mtime": path.stat().st_mtime}


def _cache_hit(out_dir: Path, fp: dict, key_extra: dict) -> dict | None:
    """manifest 存在且指纹/参数一致、产物齐全 → 直接复用。"""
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
    """主入口: 识别 + 拆分 + 写 manifest。返回 input_profile.json 的内容。

    手动覆盖 (input_type/gene_col/logfc_col/padj_col/expr_cols 任一给出) 时
    跳过 LLM, resolution=manual。"""
    src = Path(input_path)
    if not src.is_file():
        raise FileNotFoundError(f"输入基因文件不存在: {src}")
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
            log(f"[InputParse] 缓存命中 ({dest}), --force 可强制重算")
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
        llm_result: dict = {"status": "unavailable", "error": "手动覆盖, 跳过 LLM"}
    elif data_cols <= 1:
        roles = Roles(gene_col=names[0])
        final_type = "gene_only"
        resolution = "single_column"
        llm_result = {"status": "unavailable", "error": "单列输入, 跳过 LLM"}
    else:
        code_roles = detect_by_code(names, profiles)
        if not code_roles.logfc_col and not code_roles.expr_cols:
            roles = code_roles
            final_type = "gene_only"
            resolution = "no_signal"
            llm_result = {"status": "unavailable", "error": "多列但无 logFC/表达量信号, 跳过 LLM"}
            log("[InputParse] 未发现 logFC / 表达量列 → 按纯基因表处理 (零 LLM)")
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
        raise ValueError(f"基因列 '{roles.gene_col}' 不在表头中: {names}")
    if final_type == "de" and not roles.logfc_col:
        raise ValueError("type=de 需要指定 logFC 列 (--logfc_col)")
    if final_type == "expression" and not roles.expr_cols:
        raise ValueError("type=expression 需要指定表达量列 (--expr_cols)")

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
        role_desc.append(f"表达量 ← '{primary_expr}'")
    log(f"[InputParse] {'; '.join(role_desc)}")
    log(f"[InputParse] 产物: {', '.join(Path(v).name for v in outputs.values())}"
        f" + input_profile.json ({dest})")
    return manifest


def _manual_roles(overrides: dict, names: list[str],
                  name_map: dict[str, ColumnProfile], log: Callable[[str], None]) -> Roles:
    """手动覆盖: 校验列存在后直接采用; 缺省项回退表头规则。"""
    def must(col: str | None, role: str, numeric: bool) -> str | None:
        if col is None:
            return None
        p = name_map.get(_norm(col))
        if p is None:
            raise ValueError(f"{role} 列 '{col}' 不在表头中: {names}")
        if numeric and not p.numeric_ok():
            raise ValueError(f"{role} 列 '{col}' 数字可解析率过低 ({p.numeric_ratio:.0%})")
        return p.name

    gene_col = must(overrides["gene_col"], "基因", numeric=False) or names[0]
    expr_list = ([c.strip() for c in overrides["expr_cols"].split(",") if c.strip()]
                 if overrides["expr_cols"] else None)
    roles = Roles(
        gene_col=gene_col,
        logfc_col=must(overrides["logfc_col"], "logFC", numeric=True),
        padj_col=must(overrides["padj_col"], "padj", numeric=True),
        expr_cols=[c for c in (must(c, "表达量", numeric=True) for c in (expr_list or [])) if c],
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
        description="识别输入基因表类型 (gene_only/de/expression) 并拆分提取")
    parser.add_argument("--input_genes", required=True, help="输入基因 CSV/TSV")
    parser.add_argument("--out_dir", default=None,
                        help="产物目录 (默认 <输入目录>/<文件名>.parsed/)")
    parser.add_argument("--input_type", choices=["gene_only", "de", "expression"],
                        default=None, help="手动指定类型 (默认自动判定)")
    parser.add_argument("--gene_col", default=None, help="手动指定基因列名")
    parser.add_argument("--logfc_col", default=None, help="手动指定 logFC 列名")
    parser.add_argument("--padj_col", default=None, help="手动指定 padj/FDR 列名")
    parser.add_argument("--expr_cols", default=None,
                        help="手动指定表达量列名 (逗号分隔)")
    parser.add_argument("--no_llm", action="store_true", help="关闭 LLM 判断 (仅代码规则)")
    parser.add_argument("--api_url", default=None, help="覆盖 GLM_BASE_URL")
    parser.add_argument("--api_key", default=None, help="覆盖 GLM_API_KEY")
    parser.add_argument("--llm_model", default=None, help="覆盖 GLM_MODEL_NAME")
    parser.add_argument("--force", action="store_true", help="忽略缓存强制重算")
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
    print(f"[timing] InputParse_Agent/1_Detect_extract\t{time.perf_counter() - t0:.1f}")


if __name__ == "__main__":
    main()
