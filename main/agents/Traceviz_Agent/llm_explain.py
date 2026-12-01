# -*- coding: utf-8 -*-
"""llm_explain.py — GLM (glm-5.3) explanations for theme / gene nodes, with a
content-hash cache so re-runs never re-call.

调用方式复制自 Thememiner_agent/step3_llm_theme.py::call_glm（不跨 agent import）：
requests + Bearer + response_format=json_object；GLM 是推理模型，需
"thinking":{"type":"disabled"} 让 JSON 直接落在 content；4 次指数退避。
配置来源 main/.env 的 GLM_BASE_URL / GLM_API_KEY / GLM_MODEL_NAME（真实环境变量可覆盖）。
"""
from __future__ import annotations

import hashlib
import json
import os
import random
import re
import time
from pathlib import Path

import requests

from graph_builder import CAT_GENE, CAT_THEME

CACHE_VERSION = 6  # v6: Reported evidence = 全部检索文献（含 abstract）的总结，悬浮窗下方
                   #     列出全部文献引用（不再让模型筛选/转抄，列表直接取自检索数据）；
                   #     mechanism_inference 由注释信息 + 该总结生成（旧 v5 缓存全部作废）
                   # 注（2026-10 展示规则更新，缓存 schema 不变）：HTML 的 References 只
                   # 保留两段解释实际引用的文献——读取/新生成后经
                   # _filter_cited_literature 过滤+重编号，缓存仍存完整列表可复用；
                   # 引用标记解析支持组合式 [12,14]/[16, 17] 与区间 [1-3]（schema
                   # 仍不变——旧缓存里的组合标记由修复后的过滤层重映射，无需重算）。
TEMPERATURE = 0.3
MAX_TOKENS = 8192
MIN_CALL_INTERVAL = 1.0  # 连续 LLM 调用之间的最小间隔（秒），降低端点 429 概率
_LAST_CALL = [0.0]


def _pace() -> None:
    """调用间隔节流：保证两次请求至少间隔 MIN_CALL_INTERVAL 秒。"""
    dt = time.time() - _LAST_CALL[0]
    if dt < MIN_CALL_INTERVAL:
        time.sleep(MIN_CALL_INTERVAL - dt)
    _LAST_CALL[0] = time.time()


def load_env() -> dict:
    env = {}
    for p in (Path(__file__).resolve().parents[2] / ".env", Path("main/.env"), Path(".env")):
        if p.is_file():
            for raw in p.read_text(encoding="utf-8").splitlines():
                line = raw.strip()
                if not line or line.startswith("#") or "=" not in line:
                    continue
                k, v = line.split("=", 1)
                env[k.strip()] = v.strip().strip('"').strip("'")
            break
    for k in ("GLM_BASE_URL", "GLM_API_KEY", "GLM_MODEL_NAME", "GLM_THINKING"):
        if os.environ.get(k):
            env[k] = os.environ[k]
    return env


def _is_glm(base_url: str, model: str) -> bool:
    low = (base_url or "").lower()
    return (model or "").lower().startswith("glm") or "bigmodel" in low or "z.ai" in low


def _is_kimi(base_url: str, model: str) -> bool:
    """Kimi coding 端点: 关推理仅接受 temperature=0.6, 开启仅接受 1 (传 0 会 400)。"""
    low = (base_url or "").lower()
    return (model or "").lower().startswith("k3") or "kimi" in low or "moonshot" in low


def _is_deepseek(base_url: str, model: str) -> bool:
    """DeepSeek 端点: v4 默认开推理, thinking 为顶层参数。"""
    low = (base_url or "").lower()
    return "deepseek" in low or (model or "").lower().startswith("deepseek")


def _extract_json_object(content: str):
    """剥掉 ```json 围栏 / 散文包围后解析 JSON（与 step3_llm_theme 一致）。"""
    s = str(content).strip()
    if s.startswith("```"):
        s = re.sub(r"^```[a-zA-Z0-9_+.-]*\s*\n?", "", s, count=1)
        s = re.sub(r"\n?```\s*$", "", s, count=1)
        s = s.strip()
    try:
        return json.loads(s)
    except Exception:
        pass
    start = s.find("{")
    if start == -1:
        raise ValueError(f"no JSON object found; head={s[:160]!r}")
    depth, in_str, esc = 0, False, False
    for i in range(start, len(s)):
        ch = s[i]
        if in_str:
            if esc:
                esc = False
            elif ch == "\\":
                esc = True
            elif ch == '"':
                in_str = False
        elif ch == '"':
            in_str = True
        elif ch == "{":
            depth += 1
        elif ch == "}":
            depth -= 1
            if depth == 0:
                return json.loads(s[start:i + 1])
    raise ValueError(f"unbalanced JSON; head={s[:160]!r}")


def call_glm(system_prompt: str, user_prompt: str):
    """返回解析后的 dict；配置缺失或 4 次重试后仍失败返回 None。

    LLM 凭证/模型：main/.env 的 GLM_*（GLM_BASE_URL / GLM_API_KEY /
    GLM_MODEL_NAME）优先，旧键 BASE_URL / API_KEY / MODEL 仅作回退（与更新后
    的 thememiner_driver 同一约定），可用真实环境变量覆盖。
    """
    env = load_env()
    base_url = (env.get("GLM_BASE_URL") or env.get("BASE_URL") or "").rstrip("/")
    api_key = env.get("GLM_API_KEY") or env.get("API_KEY") or ""
    model = env.get("GLM_MODEL_NAME") or env.get("MODEL") or "glm-5.3"
    if not api_key or not base_url:
        print("[llm] 缺少 GLM_API_KEY / GLM_BASE_URL 配置，跳过 LLM 阶段")
        return None
    url = f"{base_url}/chat/completions"
    payload = {
        "model": model,
        "temperature": TEMPERATURE,
        "messages": [
            {"role": "system", "content": system_prompt},
            {"role": "user", "content": user_prompt},
        ],
        "response_format": {"type": "json_object"},
        "max_tokens": MAX_TOKENS,
    }
    # GLM_THINKING: "disabled"(默认) | "enabled"/"max" — 与 step3/mechanism 引擎同款约定
    mode = (env.get("GLM_THINKING") or "disabled").strip().lower()
    is_glm, is_kimi = _is_glm(base_url, model), _is_kimi(base_url, model)
    if is_glm or is_kimi or _is_deepseek(base_url, model):
        if mode in ("enabled", "max"):
            if is_glm or is_kimi:
                payload["thinking"] = {"type": "enabled"}
                if mode == "max":
                    payload["thinking"]["budget_tokens"] = 65536
                payload["max_tokens"] = 98304
                if is_kimi:
                    payload["temperature"] = 1
            else:  # deepseek: 默认开推理, 显式 enabled (不支持 budget_tokens)
                payload["thinking"] = {"type": "enabled"}
                payload["max_tokens"] = 16384
        else:
            payload["thinking"] = {"type": "disabled"}
            if is_kimi:
                payload["temperature"] = 0.6
    headers = {"Authorization": f"Bearer {api_key}", "Content-Type": "application/json"}
    # 端点限流（429）用更长退避 + 尊重 Retry-After；成功返回后做调用间隔节流。
    attempts = 6
    for attempt in range(attempts):
        _pace()
        try:
            r = requests.post(url, json=payload, headers=headers, timeout=180)
            if r.status_code == 429:
                ra = r.headers.get("Retry-After")
                wait = float(ra) if (ra and str(ra).strip().replace(".", "", 1).isdigit()) \
                    else min(90.0, 8.0 * (2 ** attempt) + random.uniform(0, 2))
                if attempt < attempts - 1:
                    print(f"[llm] GLM 429 限流，等待 {wait:.0f}s 后重试（{attempt + 1}/{attempts}）",
                          flush=True)
                    time.sleep(wait)
                    continue
                r.raise_for_status()
            r.raise_for_status()
            content = r.json()["choices"][0]["message"]["content"]
            parsed = _extract_json_object(content)
            return parsed if isinstance(parsed, dict) else None
        except Exception as exc:  # noqa: BLE001 - 端点偶发抖动
            if attempt < attempts - 1:
                time.sleep(min(30.0, (2 ** attempt) + random.uniform(0, 1)))
            else:
                print(f"[llm] GLM 调用失败: {exc}", flush=True)
                return None
    return None


# ============================== 缓存 ==============================

class ExplainCache:
    """<dataset>/Traceviz_Agent/llm_cache.json — key = sha256(model+kind+inputs)。"""

    def __init__(self, path: Path):
        self.path = Path(path)
        self.model = (load_env().get("GLM_MODEL_NAME") or "glm-5.3")
        self.entries: dict = {}
        if self.path.exists():
            try:
                data = json.loads(self.path.read_text(encoding="utf-8"))
                if data.get("version") == CACHE_VERSION and data.get("model") == self.model:
                    self.entries = data.get("entries", {})
            except Exception:
                self.entries = {}

    def key(self, kind: str, inputs: dict) -> str:
        blob = json.dumps({"v": CACHE_VERSION, "model": self.model, "kind": kind, "inputs": inputs},
                          sort_keys=True, ensure_ascii=False)
        return hashlib.sha256(blob.encode("utf-8")).hexdigest()

    def get(self, key: str):
        return self.entries.get(key, {}).get("result")

    def put(self, key: str, result):
        self.entries[key] = {"result": result, "created_at": time.strftime("%Y-%m-%dT%H:%M:%S")}
        self.save()

    def save(self):
        self.path.parent.mkdir(parents=True, exist_ok=True)
        self.path.write_text(
            json.dumps({"version": CACHE_VERSION, "model": self.model, "entries": self.entries},
                       ensure_ascii=False, indent=1),
            encoding="utf-8")


# ============================== 输入与提示词 ==============================

def _cut(s, n):
    s = s or ""
    return s if len(s) <= n else s[:n] + "…"


def theme_inputs(payload: dict, gokegg_payload: dict | None) -> dict:
    """主题解释输入：GO 条目与 KEGG 锚定来自 gokegg:{tid} 合并节点
    （主题节点自身不带条目列表）。"""
    go = ((gokegg_payload or {}).get("go")) or {}
    kegg = ((gokegg_payload or {}).get("kegg")) or {}
    terms = go.get("terms") or []
    kegg_anchors = [t.get("name") or t.get("term_id")
                    for t in (kegg.get("terms") or []) if t.get("anchor")]
    return {
        "theme_id": payload.get("theme_id"),
        "name_en": payload.get("name_en"),
        "rationale": payload.get("rationale", ""),
        "terms": [
            {"term_id": t.get("term_id"), "description": _cut(t.get("name") or t.get("description"), 80),
             "p_adjusted": t.get("p_adjusted")}
            for t in terms[:24]
        ],
        "kegg_anchors": kegg_anchors,
        "gene_count": payload.get("gene_count"),
        "theme_weight": payload.get("weight"),
    }


def theme_prompt(inputs: dict) -> tuple[str, str]:
    system = (
        "You are an expert in plant molecular biology and bioinformatics. Given the GO/KEGG terms "
        "and statistics of a functional theme module, summarize what the theme means biologically. "
        'Output JSON only: {"theme_explanation": "ONE concise English sentence (max 45 words) '
        'summarizing the biological meaning of the theme", '
        '"core_terms": ["up to 5 most important term_ids"]}'
    )
    user = json.dumps(inputs, ensure_ascii=False, indent=1)
    return system, user


def gene_inputs(payload: dict, phenotype_terms: list[str] | None = None) -> dict:
    """基因解释输入 = 悬浮窗 Overview 卡片同源数据（mockup 样式）：
    RRA 三腿位次/原始值 + 注释 + 最优 GO/KEGG + PPI 伙伴 + 检索文献。

    v6：literature.papers 携带全部检索论文（含 abstract——Reported evidence
    总结的依据）；phenotype_terms 把总结锚定到所研究表型（可选）。"""
    prof = payload.get("profiler") or {}
    rra = payload.get("rra") or {}
    go_best = payload.get("go_best") or None
    kegg_best = payload.get("kegg_best") or None
    lit = payload.get("literature") or None
    return {
        "gene_id": payload.get("gene_id"),
        "display_id": payload.get("display_id") or None,
        "rra_rank": payload.get("rra_rank"),
        "rra": {
            "p": rra.get("p"),
            "best_k": rra.get("best_k"),
            "n_total": rra.get("n_total"),
            "legs": [
                {"leg": l.get("leg"), "rank": l.get("rank"), "available": l.get("available"),
                 "used_for_pvalue": l.get("used"),
                 **({"raw_value": l.get("raw")} if l.get("raw") is not None else {})}
                for l in (rra.get("legs") or [])
            ],
        } if rra else None,
        "final_score": payload.get("final_score"),
        "studied_phenotype": [t for t in (phenotype_terms or [])][:6] or None,
        "top_theme": (
            {"theme_id": payload.get("top_conf_theme_id"), "name": payload.get("top_conf_theme_name"),
             "confidence": payload.get("top_conf_theme_confidence")}
            if payload.get("top_conf_theme_id") else None
        ),
        "function": _cut(payload.get("function"), 600),
        "family": _cut("; ".join(prof.get("family") or []), 200),
        "domains": _cut("; ".join(prof.get("domains") or []), 200),
        "subcellular_location": _cut("; ".join(prof.get("subcellular_location") or []), 200),
        "best_go_term": ({"term_id": go_best.get("term_id"), "name": go_best.get("name")}
                         if go_best else None),
        "best_kegg_term": ({"term_id": kegg_best.get("term_id"), "name": kegg_best.get("name")}
                           if kegg_best else None),
        "ppi_partners": [
            {"gene": p.get("display") or p.get("gene"), "interaction_score": p.get("score")}
            for p in (payload.get("partners") or [])
        ],
        "literature": (
            {
                "papers": [
                    {"ref": i + 1, "title": _cut(p.get("title"), 200), "year": p.get("year"),
                     "journal": p.get("journal"), "pmid": p.get("pmid"),
                     "authors": _cut(p.get("authors"), 140), "doi": p.get("doi"),
                     **({"abstract": _cut(p.get("abstract"), 800)} if p.get("abstract") else {})}
                    for i, p in enumerate(lit.get("papers") or [])
                ],
                "retrieved_summary": _cut(lit.get("summary"), 900),
            } if lit else None
        ),
    }


def gene_prompt(inputs: dict) -> tuple[str, str]:
    system = (
        "You are an expert in plant molecular biology writing the evidence card of one candidate "
        "gene from a prioritization pipeline. You receive the studied phenotype, the gene's RRA "
        "rank (robust rank aggregation of three legs: evidence score, PPI-network degree, "
        "expression log2FC; rra.best_k legs with the smallest normalized ranks drive the p-value "
        "— legs marked used_for_pvalue=false or available=false did not), its annotations "
        "(function, family, domains, subcellular location, best enriched GO/KEGG term, "
        "top-confidence theme, PPI partners with interaction scores), and ALL literature "
        "retrieved for this gene (papers with titles/PMIDs/authors/abstracts plus a retrieval "
        "summary). "
        "Follow this STRICT workflow: "
        "(1) Write reported_evidence: a summary of what the provided papers collectively report "
        "about this gene or its close homologs, focusing on findings that connect it to the "
        "studied phenotype; cover every genuinely relevant paper and cite it as [n] using the "
        "paper's \"ref\" number; if none of the papers is relevant, state that no directly "
        "relevant published evidence was retrieved. "
        "(2) Write mechanism_inference using ONLY (a) the gene's annotations (top-confidence "
        "theme, function, family, domains, subcellular location, best GO/KEGG term, PPI "
        "partners) and (b) the findings you summarized in reported_evidence — never any other "
        "paper, and never fabricated findings. "
        "Output JSON only with keys: "
        '"function_annotation": one concise English phrase (max 25 words) describing the gene '
        "from its annotations; "
        '"reported_evidence": a concise English summary (2-4 sentences, max 120 words) of the '
        "published evidence across the provided papers that relates this gene (or a close "
        'homolog) to the studied phenotype, with [n] markers; "" if no papers were provided; '
        "if papers were provided but none is relevant, exactly: No directly relevant published "
        "evidence was retrieved for this gene.; "
        '"mechanism_inference": a concise English summary (max 2 sentences, 80 words) that, '
        "based on the annotations and the papers summarized in reported_evidence, infers how "
        "this gene may affect the studied phenotype; cite the supporting papers as [n] where "
        "used; if no phenotype link is supported by the data, summarize the gene's known "
        "function instead. "
        "Citations use the paper's \"ref\" number from the provided list, with IDENTICAL "
        "numbering in reported_evidence and mechanism_inference. "
        "Never invent papers, titles, PMIDs or findings."
    )
    user = json.dumps(inputs, ensure_ascii=False, indent=1)
    return system, user


def _normalize_theme_result(result: dict, payload: dict, known_terms: set | None = None) -> dict | None:
    # 模型偶发键名变体（_zh 后缀等），取第一个非空别名，统一存英文键
    text = ""
    for k in ("theme_explanation", "theme_explanation_zh", "explanation"):
        v = result.get(k) if isinstance(result.get(k), str) else ""
        if v and v.strip():
            text = v.strip()
            break
    if not text:
        return None
    core = [t for t in (result.get("core_terms") or []) if isinstance(t, str)][:5]
    if known_terms is not None:
        core = [t for t in core if t in known_terms]  # 有已知条目表时严格过滤幻觉 ID
    return {"theme_explanation": text, "core_terms": core}


# 引用标记形态：[3] / [12,14] / [16, 17] / [1-3]（连字符/en-dash 区间）。
# 模型常输出组合式标记——旧正则只认单数字 [n]，组合式既不进 cited 集合也
# 不被重编号，References 过滤后残留指向全量列表的越界编号（ACO3 卡 [12,14]、
# LOV1 卡 [16, 17] 事故，2026-10-16 修复）。
_CITE_RE = re.compile(r"\[\s*\d+(?:\s*[,–—-]\s*\d+)*\s*\]")
# sub 用：捕获组 1 = 纯标记（group(0) 含前导空白，不能直接进 _expand_marker）
_CITE_SUB_RE = re.compile(r"\s*(" + _CITE_RE.pattern + r")")


def _expand_marker(marker: str) -> list[int]:
    """'[12, 14]' -> [12, 14]；'[1-3]'/'[1–3]' -> [1, 2, 3]（保持顺序、去重）。

    区间仅升序展开且跨度 ≤30（防误吞年份区间式乱输出），否则只取两端点；
    无法解析的片段静默跳过（标记整体仍会经 keep 过滤兜底）。
    """
    nums: list[int] = []
    for part in marker[1:-1].split(","):
        part = part.strip()
        m = re.fullmatch(r"(\d+)\s*[–—-]\s*(\d+)", part)
        if m:
            lo, hi = int(m.group(1)), int(m.group(2))
            if hi > lo and hi - lo <= 30:
                nums.extend(range(lo, hi + 1))
            else:
                nums.extend((lo, hi))
        elif part.isdigit():
            nums.append(int(part))
    return list(dict.fromkeys(nums))


def _map_citations(text: str, keep) -> str:
    """按 _CITE_RE 逐标记展开编号、经 keep(n) 过滤/映射后重建标记。

    keep 返回 int（保留，可能已重映射）或 None（丢弃）；标记内全部编号被
    丢弃则整个标记删除。重建统一为 '[a, b]' 形态（单编号 '[a]'）。
    """
    def _rep(m) -> str:
        mapped = list(dict.fromkeys(
            n2 for n2 in (keep(n) for n in _expand_marker(m.group(1))) if n2 is not None))
        return f" [{', '.join(map(str, mapped))}]" if mapped else ""

    out = _CITE_SUB_RE.sub(_rep, text or "")
    return re.sub(r"\s{2,}", " ", out).strip()


def _drop_bogus_citations(text: str, n_max: int) -> str:
    """删除指向不存在文献（编号超出 1..n_max）的引用编号，其余编号保持不变。

    v6 文献列表 = 检索到的全部论文（编号 1..N 稳定），模型按该编号引用，
    故只需清理超出编号域的编号。组合标记 [12,14] 逐编号清理（全无效则删
    整个标记）；n_max<=0（无检索文献）时清空全部标记。
    """
    return _map_citations(text, lambda n: n if 1 <= n <= n_max else None)


def _filter_cited_literature(result: dict) -> dict:
    """HTML References 只保留解释文本实际引用的文献（用户指定, 2026-10）。

    输入是 _normalize_gene_result 的产物（literature = 全部检索论文，编号
    1..N 与 LLM 输入一致）。此处：
      - 取 reported_evidence 与 mechanism_inference 两段文本中出现的引用
        编号（含组合标记 [12,14] / 区间 [1-3]，按首次出现顺序，两段共用
        一套编号）；
      - literature 过滤为该子集并重编号 1..K；
      - 两段文本中的引用标记（含组合式）同步重映射（不在子集中的编号已
        在归一化阶段清理，理论上不存在）。
    两段文本都展示在基因卡/文献卡/机制卡里，故取并集。返回新 dict、不改
    入参——cache-hit 路径传入的是缓存条目本体，缓存必须保持完整列表。
    """
    if not isinstance(result, dict):
        return result
    lit = result.get("literature") or []
    texts = [result.get("reported_evidence") or "", result.get("mechanism_inference") or ""]
    cited: list[int] = []
    for t in texts:
        for m in _CITE_RE.finditer(t):
            for n in _expand_marker(m.group(0)):
                if 1 <= n <= len(lit) and n not in cited:
                    cited.append(n)
    if not cited:
        # 文本中可能残留编号全越界的组合标记（旧缓存/旧归一化产物），一并清掉
        out = {**result, "literature": []}
        for k in ("reported_evidence", "mechanism_inference"):
            v = result.get(k)
            if isinstance(v, str) and v:
                out[k] = _map_citations(v, lambda n: None)
        return out
    old2new = {old: i + 1 for i, old in enumerate(cited)}

    out = dict(result)
    for k in ("reported_evidence", "mechanism_inference"):
        v = result.get(k)
        if isinstance(v, str) and v:
            out[k] = _map_citations(v, lambda n: old2new.get(n))
    out["literature"] = [dict(lit[n - 1], ref=i + 1) for i, n in enumerate(cited)]
    return out


def _normalize_gene_result(result: dict, payload: dict) -> dict | None:
    """v6 基因卡 schema（缓存存储形态）。

    - literature = 检索到的全部论文，逐字取自检索数据（title/pmid/authors/
      year/journal/doi），模型不再转抄文献列表——从根上杜绝幻觉条目。缓存与
      LLM 输入保持完整列表；HTML 的 References 由 _filter_cited_literature
      在回填 payload 时过滤为解释文本实际引用的子集（用户指定, 2026-10）。
    - reported_evidence = 全部检索文献的总结（模型基于 abstracts 生成）。
    - mechanism_inference 基于注释信息 + reported_evidence 的信息（提示词约束）。
    - 两段文本中超出编号域 1..N 的 [n] 引用一律删除（不能留下指向不存在
      文献的引用）；无检索文献时清空全部引用标记。
    - function_annotation 回退数据集 function 字符串。
    """
    text = ""
    for k in ("mechanism_inference", "mechanism_inference_zh", "inference",
              "rank_explanation"):
        v = result.get(k) if isinstance(result.get(k), str) else ""
        if v and v.strip():
            text = v.strip()
            break
    if not text:
        return None

    fa = result.get("function_annotation")
    function_annotation = (fa.strip()[:220] if isinstance(fa, str) and fa.strip()
                           else _cut(payload.get("function"), 220))

    # 全部检索论文 -> 引用列表（逐字取自检索数据，编号 1..N 即输入 papers 的 ref）
    provided = ((payload.get("literature") or {}).get("papers")) or []
    literature = [
        {"ref": i + 1,
         "title": p.get("title") or "",
         "pmid": p.get("pmid") or "",
         # 引用格式（作者. 年份. 期刊. 文章名. doi）所需的字段一律以检索原文为准
         "authors": p.get("authors") or "",
         "year": p.get("year"),
         "journal": p.get("journal") or "",
         "doi": p.get("doi") or ""}
        for i, p in enumerate(provided)
    ]
    n = len(literature)

    reported = result.get("reported_evidence")
    reported = reported.strip() if isinstance(reported, str) else ""
    if reported:
        reported = _drop_bogus_citations(reported, n)
    text = _drop_bogus_citations(text, n)

    return {
        "mechanism_inference": text,
        "function_annotation": function_annotation,
        "reported_evidence": reported,
        "literature": literature,
    }


# ============================== 阶段入口 ==============================

def run_llm_stage(graph: dict, cache_path: Path, llm_genes: int = 20,
                  cache_only: bool = False,
                  phenotype_terms: list[str] | None = None) -> dict:
    """就地填充 theme/gene 节点 payload.llm；返回统计。

    phenotype_terms：研究表型描述（基因解释输入的表型锚定，可选）。
    cache_only=True：只回放已有缓存（命中即填充），不发起任何 LLM 调用；
    未命中的节点保持 payload.llm=None（用原来的数据 = 复刻既有解释）。
    """
    cache = ExplainCache(cache_path)
    stats = {"new": 0, "hits": 0, "failures": 0, "misses": 0}

    def _run(kind, payload, inputs, prompt_fn, normalize_fn, label):
        key = cache.key(kind, inputs)
        hit = cache.get(key)
        if hit is not None:
            # 基因结果回填前过滤 References（展示副本；缓存条目保持完整列表）
            payload["llm"] = _filter_cited_literature(hit) if kind == "gene" else hit
            stats["hits"] += 1
            print(f"[llm] {kind} {label} … cache hit", flush=True)
            return
        if cache_only:
            # 跳过 LLM 生成：复用原有数据；未命中节点保留 payload.llm=None
            stats["misses"] += 1
            print(f"[llm] {kind} {label} … skip (cache-only, no cache entry)", flush=True)
            return
        result = call_glm(*prompt_fn(inputs))
        norm = normalize_fn(result, payload) if result else None
        if norm:
            # 缓存存完整列表；payload 用过滤后的展示副本（与 cache-hit 路径一致）
            cache.put(key, norm)
            payload["llm"] = _filter_cited_literature(norm) if kind == "gene" else norm
            stats["new"] += 1
            print(f"[llm] {kind} {label} … ok", flush=True)
        else:
            stats["failures"] += 1
            head = repr(result)[:200] if result else "call returned None"
            print(f"[llm] {kind} {label} … FAILED ({head})", flush=True)

    # 基因解释按 genes_order（RRA 排名优先，排序感知同步）取前 llm_genes 个——
    # 与 HTML 默认 Top-N 视图看到的基因一致；无 RRA 时即 final_score 前 N。
    order_index = {gid: i for i, gid in enumerate(graph.get("genes_order") or [])}
    gene_nodes = sorted(
        (n for n in graph["nodes"] if n["category"] == CAT_GENE),
        key=lambda n: order_index.get(n["payload"].get("gene_id"), len(order_index)),
    )[:llm_genes]
    theme_nodes = [n for n in graph["nodes"] if n["category"] == CAT_THEME]
    by_id = {n["id"]: n for n in graph["nodes"]}
    for node in theme_nodes:
        tid = node["payload"]["theme_id"]
        gk_pl = by_id.get(f"gokegg:{tid}", {}).get("payload")
        known = {t.get("term_id") for t in ((gk_pl or {}).get("go") or {}).get("terms", [])}
        _run("theme", node["payload"], theme_inputs(node["payload"], gk_pl),
             theme_prompt,
             lambda result, payload, _k=known: _normalize_theme_result(result, payload, _k),
             tid)
    for node in gene_nodes:
        _run("gene", node["payload"], gene_inputs(node["payload"], phenotype_terms),
             gene_prompt, _normalize_gene_result, node["payload"]["gene_id"])

    graph["meta"]["llm_genes"] = llm_genes if llm_genes > 0 else 0
    graph["meta"]["llm_stats"] = stats
    return stats
