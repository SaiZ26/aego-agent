#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Step 3 | 仅用核心 term 的描述信息，让 LLM 生成模块主题（方案 3A）
================================================================
输入：step2 的 results/02_core_terms.csv
输出：
    results/03_llm_payload.json        送给 LLM 的结构化输入（可审计）
    results/03_llm_prompt.txt          完整 prompt（无 API key 时可手动粘贴）
    results/03_module_themes.csv       模块主题表
    results/03_final_annotated.csv     核心 term + 主题的最终合并表

方法
----
- 只送 term 的 description（+ 本体来源），不送基因、不送 p 值。理由：主题是对
  功能语义的概括，喂 p 值会诱导 LLM 用"显著富集于…"这类空话，喂基因 ID 对
  非模式物种（Bna 基因号）没有任何语义价值，只会挤占注意力。
- 一次性提交所有模块，而不是逐个调用。逐个调用时 LLM 看不到其他模块，极易
  产出互相重叠的近义标签（"胁迫响应" / "逆境应答"）。
- 强制结构化 JSON 输出，并给出 coherent=false 的出口。聚类不可能完美，逼 LLM
  给杂糅模块硬编一个名字，比让它承认不连贯更糟。
- 只有 >=2 个核心 term 的模块才送 LLM。单核心 term 模块直接用该 term 的描述
  当主题——让 LLM 给单个 term 换个说法没有任何信息增益。
"""

import json
import os
import re
import sys
import time
from pathlib import Path

import pandas as pd

# ============================== CONFIG ==============================
# 与 step1/step2 一致：锚定到 Evidencemap/res/thememiner_agent（供 Evidence Agent 消费）
_RES = Path(__file__).resolve().parent.parent / "Evidencemap" / "res"
OUTDIR = _RES / "thememiner_agent"
CORE_TERMS = OUTDIR / "02_core_terms.csv"

# >>> 实验上下文是标签质量最大的单一影响因素 <<<
# 物种不再硬编码: 由 run() 依据 --species / --species_id / --species_ref_csv 解析
# (见 _resolve_experiment_context)。BN 仅作为无法解析物种时的兜底默认值。
_ANALYSIS_TAIL = (
    "Analysis: over-representation analysis (g:Profiler) of a differentially "
    "expressed gene set; GO (BP/MF/CC) and KEGG terms combined."
)
_DEFAULT_SPECIES_LABEL = "Brassica napus (allotetraploid oilseed rape)"
EXPERIMENT_CONTEXT = f"Species: {_DEFAULT_SPECIES_LABEL}. {_ANALYSIS_TAIL}"

# 物种参考基因组表（taxid/species 名 -> 拉丁名）；可被 config 覆盖。
SPECIES_REF_CSV = (
    Path(__file__).resolve().parents[3] / "species" / "species_reference_genomes.csv"
)


def _species_label_from_ref_csv(species: str, species_id: str, ref_csv) -> str:
    """在 species_reference_genomes.csv 中按 taxid 或 genome_token 查拉丁名。

    返回形如 ``Triticum aestivum`` 的拉丁名；查不到返回空串。表带 BOM/CRLF，
    统一用 utf-8-sig + csv 读取。
    """
    if not ref_csv or not Path(ref_csv).is_file():
        return ""
    import csv

    want_tax, want_tok = str(species_id or "").strip(), str(species or "").strip()
    try:
        with open(ref_csv, encoding="utf-8-sig", newline="") as fh:
            for row in csv.DictReader(fh):
                latin = (row.get("species_latin") or "").strip()
                if not latin:
                    continue
                if want_tax and (row.get("taxid") or "").strip() == want_tax:
                    return latin
                if want_tok and (row.get("genome_token") or "").strip() == want_tok:
                    return latin
    except OSError:
        return ""
    return ""


def _resolve_experiment_context(explicit=None, species=None, species_id=None,
                                ref_csv=None) -> str:
    """组装送给 LLM 的 ``Experimental context`` 文本。

    优先级: 显式传入的完整上下文 > 参考表查得的拉丁名 > 兜底默认物种。
    这样默认行为随 --species 变化, 而调用方仍可一次性覆盖整段描述。
    """
    if explicit and str(explicit).strip():
        return str(explicit).strip()
    latin = _species_label_from_ref_csv(species, species_id, ref_csv) if (species or species_id) else ""
    label = latin or _DEFAULT_SPECIES_LABEL
    return f"Species: {label}. {_ANALYSIS_TAIL}"

MODEL       = "glm-5.2"      # 默认模型；可被 main/.env 的 GLM_MODEL_NAME 覆盖
MAX_TOKENS  = 8192           # 给推理模型留足预算，thinking 关闭后不会浪费
TEMPERATURE = 0
UNASSIGNED  = "M00_unassigned"
MIN_CORE_FOR_LLM = 2       # 核心 term 数 < 此值的模块不送 LLM

# --- 分批并发生成 (大模块数时启用): 单次大 payload (genes3000: 47 模块 9.3KB) 是
# glm-5.2 空响应的主触发条件; 分批后每批 payload 缩小, 且 3 并发在 coding-paas
# 限流安全线内。跨批标签冲突由 "已占用标签" 约束 + 冲突重命名轮解决。 ---
BATCH_MIN_MODULES = 20     # 送 LLM 模块数 > 此值才分批; 否则保持原单次调用
BATCH_SIZE         = 16    # 每批模块数
BATCH_WORKERS      = 3     # 并发批数 (GLM 429 退避安全上限)
DEDUP_MAX_ROUNDS   = 3     # 跨批重名重命名的最大轮次, 超出用模块号后缀兜底
INCLUDE_UNASSIGNED = False  # M00 不是一个模块，默认不参与主题命名
# ====================================================================

SYSTEM_PROMPT = """You are a plant molecular biologist annotating functional modules \
derived from GO/KEGG enrichment clustering.

You will receive modules, each defined ONLY by the descriptions of its core terms.

Rules:
- Base each label ONLY on the term descriptions given. Never introduce pathways, \
stresses, tissues, or mechanisms not implied by them.
- Name the UNIFYING biology one level up, not a concatenation. When the core terms \
share a mechanism, pathway, enzyme class, precursor->product, or process category, \
use that single upstream concept as the label (e.g. "Shikimate pathway aromatic \
biosynthesis", "Cytochrome P450 secondary metabolism", "Nucleotide sugar \
interconversion"). Do NOT just join two or three raw term names with "and"/"/" \
(e.g. avoid "Chorismate and quorum sensing", "dTDP-rhamnose biosynthesis") — that \
restates the input instead of summarizing it. The abstraction must still be implied \
by the given core terms; never invent a mechanism they do not support.
- Each label: 2-6 words, concrete and specific. Provide both English and Chinese.
- Labels must be mutually distinguishable across all modules in this batch. \
Do not emit two labels that a reader could confuse.
- Banned as labels: "biological process", "metabolic process", "regulation of \
cellular process", "stress response" alone, or any wording that would fit half \
the modules.
- If a module's core terms share no coherent biological theme, set "coherent": false \
and give a plainly descriptive label listing what it mixes.
- "rationale": <= 20 words, naming which core terms drove the label.

Return ONLY a JSON array, no markdown fences, no preamble:
[{"module_id": "...", "label_en": "...", "label_zh": "...", "rationale": "...", \
"coherent": true}]"""


# Tokens kept in their canonical casing when normalising labels: real
# acronyms, roman numerals, single-letter codes, eponyms and pH — words the
# sentence-case rule would otherwise mangle ("DNA replication" → "Dna …").
_CANON = {w.lower(): w for w in (
    # nucleic acids / molecular biology
    "DNA", "RNA", "TRNA", "RNP", "RISC", "MCM", "RFC", "U2AF", "NTP",
    "H3K27", "K48",
    # cofactors / metabolites
    "NAD", "NAD+", "NADH", "NADP", "NADP+", "NADPH", "ATP", "ADP", "GTP",
    "GDP", "UTP", "UDP", "CTP", "FMN", "FAD", "FADH2", "PAPS", "ACP",
    "PEPCK", "PEP", "IMP", "GABA", "NAE", "VLCFA", "MHC", "SAM", "CoA",
    "cAMP", "cGMP", "GSSG",
    # signalling / protein families / compartments
    "ROS", "RNS", "NO", "CO", "ER", "ABC", "P450", "MAPK", "CDK", "SAR",
    "PTI", "PAMP", "PSII", "RING", "SCF", "ERAD", "ACA", "HSP", "SOD",
    "CAT", "PAL", "bZIP", "ERF", "DREB", "NAC", "WRKY", "MYB",
    # elements & ion forms
    "Fe", "Fe2", "Fe3", "Cu", "Cu2", "Mn", "Mn2", "Zn", "Zn2", "Ca",
    "Ca2", "Mg", "Mg2", "Mo", "Se", "K", "Na", "Cl", "H2", "NO3",
    "NH4", "PO4", "SO4",
    # hormones / second messengers
    "ABA", "SA", "JA", "IAA", "GA", "ACC", "MEP",
    # roman numerals / class codes
    "II", "III", "IV", "G1", "G2", "T2", "B2", "A1", "B6", "R7", "N4",
    "C4", "U4",
    # small molecules / stress
    "CO2", "H2O2", "UV", "OH", "NH", "CH", "SSU",
    # eponyms & special casing
    "Calvin", "Krebs", "Warburg", "Mehler", "Hill", "Rubisco", "pH",
    # single-letter codes (type I, vitamin C, L-ascorbic, …) — only restored
    # when the source token was already uppercase, so "Poly(u)" stays lower
    "A", "B", "C", "D", "E", "F", "G", "H", "I", "J", "K", "L", "M",
    "N", "O", "P", "Q", "R", "S", "T", "U", "V", "W", "X", "Y", "Z",
)}
_TOKEN_RE = re.compile(r"[A-Za-z0-9]+")


def _sentence_case(name):
    """Normalise a theme label to sentence case: the first letter of the
    whole label uppercase, every other letter lowercase — except tokens in
    ``_CANON`` (DNA, NAD+, II, Calvin, pH, single-letter codes …) which keep
    their canonical casing so we never emit "Dna replication". A protected
    token is only restored when the source token already carries an
    uppercase letter ("type I" → "type I", "Poly(u)" → "Poly(u)"). LLM
    labels arrive in mixed case (some Title Case, some all-lowercase); this
    makes the output casing deterministic regardless of how the model cased
    its answer.
    """
    if not isinstance(name, str) or not name.strip():
        return name

    def _tok(m):
        t = m.group(0)
        low = t.lower()
        if low in _CANON and any(c.isupper() for c in t):
            return _CANON[low]
        return low

    s = _TOKEN_RE.sub(_tok, name.strip())
    m0 = _TOKEN_RE.match(s)
    first = m0.group(0) if m0 else ""
    # Skip the leading cap only when the first token was actually restored
    # to a protected canonical form (DNA…, pH… — it carries an uppercase
    # letter); a lower-case "dna" still gets its leading cap.
    if not (first and first != first.lower() and first.lower() in _CANON):
        s = s[0].upper() + s[1:]
    return s


def build_payload(core):
    """构造送给 LLM 的最小输入：只有模块号与核心 term 描述。"""
    payload = []
    for m, g in core.groupby("module"):
        if m == UNASSIGNED and not INCLUDE_UNASSIGNED:
            continue
        if len(g) < MIN_CORE_FOR_LLM:
            continue
        payload.append({
            "module_id": m,
            "core_terms": [f"[{r.source}] {r.description}"
                           for r in g.sort_values("core_rank").itertuples()],
        })
    return payload


def _load_glm_config():
    """读取 GLM 配置：优先 main/.env，再允许真实环境变量覆盖。"""
    env = {}
    for p in (Path(__file__).resolve().parents[2] / ".env",   # main/.env
              Path("main/.env"), Path(".env")):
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


def _is_glm(base_url, model):
    """是否为 GLM 端点（推理模型，需关掉 thinking 让 JSON 直接落在 content）。"""
    low = (base_url or "").lower()
    return (model or "").lower().startswith("glm") or "bigmodel" in low or "z.ai" in low


def _is_kimi(base_url, model):
    """是否为 Kimi coding 端点（api.kimi.com/coding）。

    k3 是推理模型且 thinking 可关（关掉后 JSON 直接落在 content）；
    thinking-disabled 模式下端点仅接受 temperature=0.6（传 0 会 400）。"""
    low = (base_url or "").lower()
    return (model or "").lower().startswith("k3") or "kimi" in low or "moonshot" in low


def _is_deepseek(base_url, model):
    """是否为 DeepSeek 端点（v4 默认开推理；thinking 参数顶层传递）。"""
    low = (base_url or "").lower()
    return "deepseek" in low or (model or "").lower().startswith("deepseek")


def _extract_json_object(content):
    """解析可能被 markdown 围栏包裹或被散文环绕的 JSON（GLM/Claude 常围栏化）；
    对裸 JSON 是 no-op。与 Thememiner_agent/model-test 的解析方式一致。"""
    s = str(content).strip()
    if s.startswith("```"):
        s = re.sub(r"^```[a-zA-Z0-9_+.-]*\s*\n?", "", s, count=1)
        s = re.sub(r"\n?```\s*$", "", s, count=1)
        s = s.strip()
    try:
        return json.loads(s)
    except Exception:
        pass
    for open_ch, close_ch in (("{", "}"), ("[", "]")):
        start = s.find(open_ch)
        if start == -1:
            continue
        depth = 0
        in_str = False
        esc = False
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
            elif ch == open_ch:
                depth += 1
            elif ch == close_ch:
                depth -= 1
                if depth == 0:
                    return json.loads(s[start:i + 1])
    raise ValueError(f"no JSON object found; head={s[:160]!r}")


def call_glm(system_prompt, user_prompt):
    """调用 GLM（OpenAI 兼容 /chat/completions）生成主题 list；无配置返回 None。

    与 Thememiner_agent/stage4_naming.py::LLMClient.chat_json 同款调用方式：
    requests + Bearer + response_format=json_object + 4 次指数退避重试。
    GLM 是推理模型，关掉 thinking 让 JSON 直接落到 content。"""
    env = _load_glm_config()
    base_url = (env.get("GLM_BASE_URL") or "").rstrip("/")
    api_key = env.get("GLM_API_KEY") or ""
    model = env.get("GLM_MODEL_NAME") or MODEL
    if not api_key or not base_url:
        return None
    import requests  # 与 stage4_naming.py 一致：用到时才导入
    url = f"{base_url}/chat/completions"
    payload = {
        "model": model,
        "temperature": TEMPERATURE,
        "messages": [{"role": "system", "content": system_prompt},
                     {"role": "user", "content": user_prompt}],
        "response_format": {"type": "json_object"},
        "max_tokens": MAX_TOKENS,
    }
    # GLM_THINKING: "disabled"(默认, 关推理保 JSON 确定性) | "enabled"/"max"
    # (开推理; max = thinking.budget_tokens 直接给到端点上限 65536)。
    mode = (env.get("GLM_THINKING") or "disabled").strip().lower()
    is_glm, is_kimi = _is_glm(base_url, model), _is_kimi(base_url, model)
    if is_glm or is_kimi or _is_deepseek(base_url, model):
        if mode in ("enabled", "max"):
            if is_glm or is_kimi:
                payload["thinking"] = {"type": "enabled"}
                if mode == "max":
                    payload["thinking"]["budget_tokens"] = 65536
                payload["max_tokens"] = 98304   # 预算 65536 + JSON 正文余量
                if is_kimi:
                    payload["temperature"] = 1   # k3 thinking-enabled 仅允许 t=1
            else:  # deepseek: 默认开推理, 显式 enabled (不支持 budget_tokens)
                payload["thinking"] = {"type": "enabled"}
                payload["max_tokens"] = 16384
        else:
            payload["thinking"] = {"type": "disabled"}
            if is_kimi:
                payload["temperature"] = 0.6   # k3 thinking-disabled 仅允许 0.6
    headers = {"Authorization": f"Bearer {api_key}", "Content-Type": "application/json"}
    for attempt in range(4):
        try:
            r = requests.post(url, json=payload, headers=headers, timeout=180)
            r.raise_for_status()
            content = r.json()["choices"][0]["message"]["content"]
            parsed = _extract_json_object(content)
            # response_format=json_object 时部分供应商强制顶层为 object -> 取出内层 list
            if isinstance(parsed, dict):
                for v in parsed.values():
                    if isinstance(v, list):
                        parsed = v
                        break
                else:
                    parsed = [parsed]
            return parsed
        except Exception as exc:  # noqa: BLE001 - 代理/端点偶发抖动
            if attempt < 3:
                time.sleep(2 ** attempt)  # 1, 2, 4 s 退避
            else:
                print(f"[step3] GLM 调用失败: {exc}", flush=True)
                return None
    return None


def write_thememiner_json():
    """把 step3 主题 + step1 的模块 term 归属写成 Thememiner.json。

    schema 适配 evidence/Evidence Agent.py：
        [{"module_id","theme_name","theme_description","term_ids","kegg_pathways"}]
    - module_id/theme_name 来自 03_module_themes.csv（label_en）；
    - term_ids(GO) / kegg_pathways(KEGG) 来自 01_term_table.csv 按模块归属；
    - M00_unassigned 不输出（与生产一致），Evidence Agent 的 Stage1_unassigned 会因此跳过。
    Evidence Agent 的 Stage1_core 按 term_table.module == Thememiner.json.module_id 连接，
    两者都用本管线的 "M01.." 编号，故严格一致。
    """
    themes_tbl = pd.read_csv(OUTDIR / "03_module_themes.csv")
    terms_tbl = pd.read_csv(OUTDIR / "01_term_table.csv")
    terms_tbl = terms_tbl[terms_tbl["module"] != UNASSIGNED]
    go_sources = {"BP", "CC", "MF"}
    out = []
    for _, th in themes_tbl.iterrows():
        m = th["module"]
        if m == UNASSIGNED:
            continue
        # 过滤占位/空主题: step3 LLM prompt 里的 "..." 示例可能被原样返回,
        # 或某些兜底主题无 term; 这类主题不写进 Thememiner.json, 避免下游
        # compute_theme_scores 对空主题报错。
        if not isinstance(m, str) or m.strip() in {"", "..."}:
            continue
        g = terms_tbl[terms_tbl["module"] == m]
        term_ids = g[g["source"].isin(go_sources)]["term_id"].tolist()
        kegg = g[g["source"] == "KEGG"]["term_id"].tolist()
        if not term_ids and not kegg:
            continue
        out.append({
            "module_id": m,
            "theme_name": th["label_en"],
            "theme_description": "",
            "term_ids": term_ids,
            "kegg_pathways": kegg,
        })
    (OUTDIR / "Thememiner.json").write_text(
        json.dumps(out, ensure_ascii=False, indent=2))
    print(f"\n[OK] Thememiner.json -> {OUTDIR / 'Thememiner.json'}"
          f"（{len(out)} 个主题，供 Evidence Agent.py 消费）")


def run(outdir, api_url=None, api_key=None, model=None,
        batch_min_modules=None, batch_size=None, batch_workers=None, dedup_max_rounds=None,
        species=None, species_id=None, species_ref_csv=None, experiment_context=None):
    """Pipeline entry point: run step3 against ``outdir`` (reads step2's
    02_core_terms.csv there, writes 03_* and the evidence-compatible
    Thememiner.json). Optional GLM overrides take precedence over main/.env --
    they are pushed to env vars, which ``_load_glm_config`` honors.
    分批并发生成的 4 个参数 (None = 用模块常量默认 20/16/3/3)。
    species/species_id/species_ref_csv 用于解析送 LLM 的物种上下文;
    experiment_context 给定时整段覆盖 (None = 按物种自动解析)。"""
    global OUTDIR, CORE_TERMS, EXPERIMENT_CONTEXT
    global BATCH_MIN_MODULES, BATCH_SIZE, BATCH_WORKERS, DEDUP_MAX_ROUNDS
    OUTDIR = Path(outdir)
    CORE_TERMS = OUTDIR / "02_core_terms.csv"
    EXPERIMENT_CONTEXT = _resolve_experiment_context(
        explicit=experiment_context, species=species, species_id=species_id,
        ref_csv=species_ref_csv,
    )
    if api_url:
        os.environ["GLM_BASE_URL"] = api_url
    if api_key:
        os.environ["GLM_API_KEY"] = api_key
    if model:
        os.environ["GLM_MODEL_NAME"] = model
    if batch_min_modules is not None:
        BATCH_MIN_MODULES = int(batch_min_modules)
    if batch_size is not None:
        BATCH_SIZE = int(batch_size)
    if batch_workers is not None:
        BATCH_WORKERS = int(batch_workers)
    if dedup_max_rounds is not None:
        DEDUP_MAX_ROUNDS = int(dedup_max_rounds)
    main()


def _norm_label(name: str) -> str:
    """标签规范化键: 小写 + 压缩空白, 用于跨批重名检测 (大小写/多空格差异视为重名)."""
    return " ".join(str(name or "").lower().split())


def _chunked(lst: list, size: int):
    """顺序切批, 不重不漏."""
    for i in range(0, len(lst), size):
        yield lst[i:i + size]


def _batch_user_prompt(payload_slice: list, taken: list) -> str:
    """批 payload -> user prompt; taken 为已确定的其他批标签, 要求避开."""
    base = (f"Experimental context: {EXPERIMENT_CONTEXT}\n\n"
            f"Modules:\n{json.dumps(payload_slice, ensure_ascii=False, indent=2)}")
    if taken:
        base += ("\n\nLabels already used by OTHER modules of this experiment "
                 "(do NOT reuse or closely mirror any of them):\n"
                 + json.dumps(sorted(taken), ensure_ascii=False, indent=2))
    return base


def _find_label_conflicts(themes: list) -> dict:
    """返回 {规范化标签: [theme, ...]}; 仅含 >=2 个主题的冲突组."""
    groups: dict = {}
    for th in themes:
        if not isinstance(th, dict) or not th.get("module_id"):
            continue
        groups.setdefault(_norm_label(th.get("label_en", "")), []).append(th)
    return {k: v for k, v in groups.items() if len(v) >= 2}


def generate_themes_batched(payload: list):
    """分批并发生成主题标签 + 跨批去重。

    1) 按模块顺序切 BATCH_SIZE 一批, BATCH_WORKERS 并发调 call_glm;
    2) 合并后检测跨批重名 (规范标签相同), 冲突模块连同已占用标签重发一小批
       要求重新命名, 循环 DEDUP_MAX_ROUNDS;
    3) 仍有冲突的, 模块号后缀兜底 (确定性, 保证标签全局唯一)。
    返回 list[dict] (与单次 call_glm 相同结构); 全部批次失败返回 None。"""
    batches = list(_chunked(payload, BATCH_SIZE))
    print(f"[1b] 分批并发生成: {len(payload)} 模块 / {len(batches)} 批 × "
          f"~{BATCH_SIZE} 模块, 并发 {BATCH_WORKERS}", flush=True)
    from concurrent.futures import ThreadPoolExecutor, as_completed
    themes: list = []
    added: set = set()

    def _merge(part, allowed: set) -> int:
        """并入 part 中属于本批 allowed 且未见过的模块 (模型可能越界/重复返回,
        严格按 module_id 过滤去重, 保留首次)."""
        n = 0
        for t in part or []:
            if not isinstance(t, dict):
                continue
            mid = t.get("module_id")
            if mid and mid in allowed and mid not in added:
                themes.append(t)
                added.add(mid)
                n += 1
        return n

    with ThreadPoolExecutor(max_workers=BATCH_WORKERS) as ex:
        futs = {ex.submit(call_glm, SYSTEM_PROMPT,
                          _batch_user_prompt(b, [])): b for b in batches}
        for fut in as_completed(futs):
            allowed = {p["module_id"] for p in futs[fut]}
            n = _merge(fut.result(), allowed)
            print(f"    批完成: 请求 {len(allowed)} 模块, 采纳 {n} 条", flush=True)
    if not themes:
        return None

    # 跨批重名: 冲突模块重命名 (带上全部已占用标签做避让清单)
    for round_no in range(1, DEDUP_MAX_ROUNDS + 1):
        conflicts = _find_label_conflicts(themes)
        if not conflicts:
            break
        dup_ids = sorted({th["module_id"] for grp in conflicts.values() for th in grp})
        print(f"[1c] 去重轮 {round_no}: {len(conflicts)} 组重名, 重命名模块 "
              f"{dup_ids}", flush=True)
        retry_payload = [p for p in payload if p.get("module_id") in dup_ids]
        if not retry_payload:
            break
        allowed = {p["module_id"] for p in retry_payload}
        taken = [th["label_en"] for th in themes
                 if th["module_id"] not in allowed and th.get("label_en")]
        fixed = call_glm(SYSTEM_PROMPT, _batch_user_prompt(retry_payload, taken))
        if not fixed:
            break
        by_module = {t["module_id"]: t for t in fixed
                     if isinstance(t, dict) and t.get("module_id") in allowed}
        themes = [by_module.get(th["module_id"], th) for th in themes]

    # 兜底: 仍未消解的重名加模块号后缀 (确定性)
    seen: dict = {}
    for th in themes:
        key = _norm_label(th.get("label_en", ""))
        if not key:
            continue
        if key in seen:
            th["label_en"] = f'{th["label_en"]} ({th["module_id"]})'
            th["rationale"] = (str(th.get("rationale", "")) +
                               " [deduplicated with module suffix]").strip()
        else:
            seen[key] = th
    print(f"[2] LLM 返回 {len(themes)} 条主题 (分批路径)", flush=True)
    return themes


def main():
    OUTDIR.mkdir(parents=True, exist_ok=True)
    core = pd.read_csv(CORE_TERMS)
    payload = build_payload(core)

    user_prompt = (f"Experimental context: {EXPERIMENT_CONTEXT}\n\n"
                   f"Modules:\n{json.dumps(payload, ensure_ascii=False, indent=2)}")
    (OUTDIR / "03_llm_payload.json").write_text(
        json.dumps(payload, ensure_ascii=False, indent=2))
    (OUTDIR / "03_llm_prompt.txt").write_text(
        f"===== SYSTEM =====\n{SYSTEM_PROMPT}\n\n===== USER =====\n{user_prompt}\n")
    print(f"[1] {len(payload)} 个模块送 LLM（核心 term >= {MIN_CORE_FOR_LLM}）")

    # 大模块数: 分批并发生成 (缩小单次 payload, 避开 glm-5.2 大输入空响应);
    # 小模块数: 原单次调用, 行为不变。
    if len(payload) > BATCH_MIN_MODULES:
        themes = generate_themes_batched(payload)
    else:
        themes = call_glm(SYSTEM_PROMPT, user_prompt)
    if themes is None:
        manual = OUTDIR / "03_module_themes_manual.json"
        print("[2] 未检测到 GLM 配置（GLM_API_KEY/GLM_BASE_URL），已写出 prompt。")
        print(f"    设置 key 后重跑，或把模型返回的 JSON 存为 {manual} 再重跑。")
        if manual.exists():
            themes = json.loads(manual.read_text())
            print(f"    -> 检测到 {manual.name}，读入 {len(themes)} 条")
        else:
            sys.exit(0)
    else:
        print(f"[2] LLM 返回 {len(themes)} 条主题")

    # 防御: themes 可能为空 (LLM 返回空 / 无模块达 MIN_CORE_FOR_LLM 不送 LLM),
    # 此时 pd.DataFrame([]) 无列 -> 下面 set(th["module"]) 会 KeyError;
    # 用空 module 列初始化, 让后续 solo 逻辑给这些模块沿用 term 描述。
    th = pd.DataFrame(themes)
    th = th.rename(columns={"module_id": "module"}) if not th.empty else pd.DataFrame(columns=["module"])

    # 单核心 term 的模块：直接用 term 描述当主题，不调用 LLM
    solo = []
    for m, g in core.groupby("module"):
        if m in set(th["module"]):
            continue
        if m == UNASSIGNED and not INCLUDE_UNASSIGNED:
            continue
        solo.append({"module": m,
                     "label_en": g.sort_values("core_rank")["description"].iloc[0],
                     "label_zh": "", "rationale": "single core term, used verbatim",
                     "coherent": True})
    if solo:
        th = pd.concat([th, pd.DataFrame(solo)], ignore_index=True)
        print(f"[3] {len(solo)} 个单核心模块直接沿用 term 描述")

    stat = (core.groupby("module")
            .agg(n_core=("term_id", "size"), best_p_adjusted=("p_adjusted", "min"))
            .reset_index())
    th = (th.merge(stat, on="module", how="left")
            .sort_values("module", key=lambda s: s.replace(UNASSIGNED, "M99")))
    # Normalise label capitalisation to sentence case (first letter of the
    # label uppercase, the rest lowercase) so LLM and solo labels share one
    # consistent format regardless of how each was cased.
    if "label_en" in th.columns:
        th["label_en"] = th["label_en"].map(_sentence_case)
    th.to_csv(OUTDIR / "03_module_themes.csv", index=False)

    final = core.merge(th[["module", "label_en", "label_zh", "coherent"]],
                       on="module", how="left")
    final.to_csv(OUTDIR / "03_final_annotated.csv", index=False)

    print(f"\n[OK] 主题表 -> {OUTDIR/'03_module_themes.csv'}")
    if (~th["coherent"].fillna(True)).any():
        bad = th.loc[~th["coherent"].fillna(True), "module"].tolist()
        print(f"[!] LLM 判定不连贯的模块（需人工复核聚类）: {bad}")
    print(th[["module", "n_core", "label_en", "label_zh", "coherent"]]
          .to_string(index=False, max_colwidth=48))

    write_thememiner_json()


if __name__ == "__main__":
    main()
