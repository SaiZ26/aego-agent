# -*- coding: utf-8 -*-
"""llm_explain.py — GLM (glm-5.3) explanations for theme / gene nodes, with a
content-hash cache so re-runs never re-call.

Invocation copied from Thememiner_agent/step3_llm_theme.py::call_glm (no cross-agent import):
requests + Bearer + response_format=json_object; GLM is a reasoning model, so
"thinking":{"type":"disabled"} is needed to land JSON directly in content; 4× exponential backoff.
Config source: main/.env GLM_BASE_URL / GLM_API_KEY / GLM_MODEL_NAME (real environment
variables override).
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

CACHE_VERSION = 6  # v6: Reported evidence = summary of ALL retrieved literature (with
                   #     abstracts), with the full citation list shown below in the hover
                   #     (the model no longer filters/transcribes the list; the list is
                   #     taken directly from retrieval data); mechanism_inference is
                   #     generated from annotation info + that summary (all old v5 cache
                   #     entries invalidated)
                   # Note (2026-10 display rule update, cache schema unchanged): the HTML
                   #  References keep only the literature actually cited by the two
                   #  explanation texts — after read/generation they are filtered and
                   #  renumbered by _filter_cited_literature; the cache still stores the
                   #  full list for reuse; citation-marker parsing supports combined
                   #  [12,14]/[16, 17] and range [1-3] (schema still unchanged — combined
                   #  markers in old caches are remapped by the fixed filter layer, no
                   #  recompute needed).
TEMPERATURE = 0.3
MAX_TOKENS = 8192
MIN_CALL_INTERVAL = 1.0  # minimum interval (seconds) between consecutive LLM calls, reducing 429 likelihood
_LAST_CALL = [0.0]


def _pace() -> None:
    """Call-interval throttle: guarantee at least MIN_CALL_INTERVAL seconds between requests."""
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
    """Kimi coding endpoint: reasoning-off only accepts temperature=0.6, on only 1 (0 returns 400)."""
    low = (base_url or "").lower()
    return (model or "").lower().startswith("k3") or "kimi" in low or "moonshot" in low


def _is_deepseek(base_url: str, model: str) -> bool:
    """DeepSeek endpoint: v4 has reasoning on by default, thinking is a top-level parameter."""
    low = (base_url or "").lower()
    return "deepseek" in low or (model or "").lower().startswith("deepseek")


def _extract_json_object(content: str):
    """Strip ```json fences / prose wrapper then parse JSON (same as step3_llm_theme)."""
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
    """Return the parsed dict; None when config is missing or all 4 retries fail.

    LLM credentials/model: GLM_* in main/.env (GLM_BASE_URL / GLM_API_KEY /
    GLM_MODEL_NAME) take priority; legacy keys BASE_URL / API_KEY / MODEL are fallback
    only (same convention as the updated thememiner_driver); real environment variables
    override.
    """
    env = load_env()
    base_url = (env.get("GLM_BASE_URL") or env.get("BASE_URL") or "").rstrip("/")
    api_key = env.get("GLM_API_KEY") or env.get("API_KEY") or ""
    model = env.get("GLM_MODEL_NAME") or env.get("MODEL") or "glm-5.3"
    if not api_key or not base_url:
        print("[llm] missing GLM_API_KEY / GLM_BASE_URL config, skipping LLM stage")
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
    # GLM_THINKING: "disabled" (default) | "enabled"/"max" — same convention as the step3/mechanism engines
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
            else:  # deepseek: reasoning on by default, explicit enabled (no budget_tokens support)
                payload["thinking"] = {"type": "enabled"}
                payload["max_tokens"] = 16384
        else:
            payload["thinking"] = {"type": "disabled"}
            if is_kimi:
                payload["temperature"] = 0.6
    headers = {"Authorization": f"Bearer {api_key}", "Content-Type": "application/json"}
    # endpoint rate-limiting (429): longer backoff + respect Retry-After; throttle call intervals after a successful return.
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
                    print(f"[llm] GLM 429 rate-limited, retrying in {wait:.0f}s ({attempt + 1}/{attempts})",
                          flush=True)
                    time.sleep(wait)
                    continue
                r.raise_for_status()
            r.raise_for_status()
            content = r.json()["choices"][0]["message"]["content"]
            parsed = _extract_json_object(content)
            return parsed if isinstance(parsed, dict) else None
        except Exception as exc:  # noqa: BLE001 - occasional endpoint flakiness
            if attempt < attempts - 1:
                time.sleep(min(30.0, (2 ** attempt) + random.uniform(0, 1)))
            else:
                print(f"[llm] GLM call failed: {exc}", flush=True)
                return None
    return None


# ============================== cache ==============================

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


# ============================== inputs & prompts ==============================

def _cut(s, n):
    s = s or ""
    return s if len(s) <= n else s[:n] + "…"


def theme_inputs(payload: dict, gokegg_payload: dict | None) -> dict:
    """Theme explanation inputs: GO terms and KEGG anchors come from the gokegg:{tid}
    merged node (the theme node itself carries no term list)."""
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
    """Gene explanation inputs = the same source data as the hover Overview card (mockup style):
    RRA three-leg ranks/raw values + annotations + best GO/KEGG + PPI partners + retrieved literature.

    v6: literature.papers carries all retrieved papers (with abstracts — the basis of the
    Reported evidence summary); phenotype_terms anchors the summary to the studied
    phenotype (optional)."""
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
    # the model occasionally emits key-name variants (_zh suffix etc.); take the first non-empty alias, store under the English key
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
        core = [t for t in core if t in known_terms]  # strictly filter hallucinated IDs when a known-term table is available
    return {"theme_explanation": text, "core_terms": core}


# citation-marker forms: [3] / [12,14] / [16, 17] / [1-3] (hyphen/en-dash ranges).
# The model often outputs combined markers — the old regex only matched single-number
# [n]; combined markers neither entered the cited set nor got renumbered, leaving
# out-of-range numbers pointing at the full list after References filtering (ACO3 card
# [12,14], LOV1 card [16, 17] incidents, fixed 2026-10-16).
_CITE_RE = re.compile(r"\[\s*\d+(?:\s*[,–—-]\s*\d+)*\s*\]")
# for sub: capture group 1 = the bare marker (group(0) includes leading whitespace, cannot go into _expand_marker directly)
_CITE_SUB_RE = re.compile(r"\s*(" + _CITE_RE.pattern + r")")


def _expand_marker(marker: str) -> list[int]:
    """'[12, 14]' -> [12, 14]; '[1-3]'/'[1–3]' -> [1, 2, 3] (order kept, deduplicated).

    Ranges expand ascending only and span ≤30 (to avoid swallowing year-range-like
    garbage output); otherwise only the two endpoints are kept.
    Unparseable fragments are silently skipped (the whole marker still passes through
    the keep filter as a backstop).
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
    """Expand each marker's numbers per _CITE_RE, filter/map via keep(n), rebuild the markers.

    keep returns an int (keep, possibly remapped) or None (drop); when every number in a
    marker is dropped the whole marker is removed. Rebuilt markers are uniformly '[a, b]'
    form (single number '[a]').
    """
    def _rep(m) -> str:
        mapped = list(dict.fromkeys(
            n2 for n2 in (keep(n) for n in _expand_marker(m.group(1))) if n2 is not None))
        return f" [{', '.join(map(str, mapped))}]" if mapped else ""

    out = _CITE_SUB_RE.sub(_rep, text or "")
    return re.sub(r"\s{2,}", " ", out).strip()


def _drop_bogus_citations(text: str, n_max: int) -> str:
    """Remove citation numbers pointing at nonexistent literature (numbers outside 1..n_max); other numbers unchanged.

    The v6 literature list = all retrieved papers (numbering 1..N stable), and the model
    cites by those numbers, so only numbers outside the domain need cleaning. Combined
    markers [12,14] are cleaned number-by-number (whole marker dropped when all invalid);
    when n_max<=0 (no retrieved literature) all markers are cleared.
    """
    return _map_citations(text, lambda n: n if 1 <= n <= n_max else None)


def _filter_cited_literature(result: dict) -> dict:
    """HTML References keep only literature actually cited by the explanation texts (user-specified, 2026-10).

    Input is the output of _normalize_gene_result (literature = all retrieved papers,
    numbered 1..N matching the LLM input). Here:
      - collect citation numbers appearing in reported_evidence and mechanism_inference
        (including combined markers [12,14] / range [1-3]; in order of first appearance;
        both texts share one numbering);
      - literature is filtered to that subset and renumbered 1..K;
      - citation markers in both texts (including combined forms) are remapped in sync
        (numbers outside the subset were already cleaned during normalization, so none
        should remain).
    Both texts are shown on the gene/literature/mechanism cards, hence the union.
    Returns a new dict without mutating the input — the cache-hit path passes the cache
    entry itself, and the cache must keep the full list.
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
        # combined markers with all-out-of-range numbers may remain in the texts (old cache / old normalization output); clear them too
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
    """v6 gene card schema (cache storage form).

    - literature = all retrieved papers, verbatim from retrieval data (title/pmid/authors/
      year/journal/doi); the model no longer transcribes the literature list — this
      eliminates hallucinated entries at the root. The cache and LLM input keep the full
      list; the HTML References are filtered by _filter_cited_literature, when backfilling
      the payload, to the subset actually cited by the explanation texts
      (user-specified, 2026-10).
    - reported_evidence = summary of all retrieved literature (model-generated from abstracts).
    - mechanism_inference is based on annotation info + reported_evidence info (prompt constraint).
    - [n] citations in either text exceeding the 1..N number domain are removed outright
      (never leave citations pointing at nonexistent literature); with no retrieved
      literature, all citation markers are cleared.
    - function_annotation falls back to the dataset function string.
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

    # all retrieved papers -> citation list (verbatim from retrieval data; numbering 1..N = input papers' ref)
    provided = ((payload.get("literature") or {}).get("papers")) or []
    literature = [
        {"ref": i + 1,
         "title": p.get("title") or "",
         "pmid": p.get("pmid") or "",
         # citation-format (author. year. journal. title. doi) fields always follow the retrieved source data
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


# ============================== stage entry ==============================

def run_llm_stage(graph: dict, cache_path: Path, llm_genes: int = 20,
                  cache_only: bool = False,
                  phenotype_terms: list[str] | None = None) -> dict:
    """Fill theme/gene node payload.llm in place; returns statistics.

    phenotype_terms: studied phenotype descriptions (phenotype anchoring for the gene
    explanation input, optional).
    cache_only=True: replay the existing cache only (fill on hit), no LLM calls at all;
    nodes with no hit keep payload.llm=None (original data = replicate existing explanations).
    """
    cache = ExplainCache(cache_path)
    stats = {"new": 0, "hits": 0, "failures": 0, "misses": 0}

    def _run(kind, payload, inputs, prompt_fn, normalize_fn, label):
        key = cache.key(kind, inputs)
        hit = cache.get(key)
        if hit is not None:
            # filter References before backfilling gene results (display copy; the cache entry keeps the full list)
            payload["llm"] = _filter_cited_literature(hit) if kind == "gene" else hit
            stats["hits"] += 1
            print(f"[llm] {kind} {label} … cache hit", flush=True)
            return
        if cache_only:
            # skip LLM generation: reuse existing data; nodes without a hit keep payload.llm=None
            stats["misses"] += 1
            print(f"[llm] {kind} {label} … skip (cache-only, no cache entry)", flush=True)
            return
        result = call_glm(*prompt_fn(inputs))
        norm = normalize_fn(result, payload) if result else None
        if norm:
            # the cache stores the full list; the payload uses the filtered display copy (same as the cache-hit path)
            cache.put(key, norm)
            payload["llm"] = _filter_cited_literature(norm) if kind == "gene" else norm
            stats["new"] += 1
            print(f"[llm] {kind} {label} … ok", flush=True)
        else:
            stats["failures"] += 1
            head = repr(result)[:200] if result else "call returned None"
            print(f"[llm] {kind} {label} … FAILED ({head})", flush=True)

    # gene explanations take the first llm_genes genes by genes_order (RRA rank first, rank-aware sync) —
    # matching the genes the HTML default Top-N view shows; without RRA this is the final_score top N.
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
