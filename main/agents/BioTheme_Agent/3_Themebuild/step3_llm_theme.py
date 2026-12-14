#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Step 3 | Generate module themes with an LLM using only core-term descriptions (scheme 3A)
=========================================================================================
Input: step2's results/02_core_terms.csv
Output:
    results/03_llm_payload.json        structured input sent to the LLM (auditable)
    results/03_llm_prompt.txt          full prompt (can be pasted manually when no API key)
    results/03_module_themes.csv       module theme table
    results/03_final_annotated.csv     final merged table of core terms + themes

Method
------
- Send only the terms' descriptions (+ ontology source), not genes, not p-values. Rationale:
  a theme is a summary of functional semantics; feeding p-values induces the LLM to write
  filler like "significantly enriched in...", and feeding gene IDs (Bna gene numbers) has no
  semantic value for non-model species and only crowds out attention.
- Submit all modules in one call instead of calling per module. With per-module calls the LLM
  cannot see the other modules and easily produces overlapping near-synonymous labels
  ("stress response" / "adversity response").
- Force structured JSON output with a coherent=false escape hatch. Clustering can never be
  perfect; forcing the LLM to invent a name for a hodgepodge module is worse than letting it
  admit incoherence.
- Only modules with >=2 core terms are sent to the LLM. Single-core-term modules use that
  term's description as the theme directly — rephrasing a single term yields no information gain.
"""

import json
import os
import re
import sys
import time
from pathlib import Path

import pandas as pd

# ============================== CONFIG ==============================
# Consistent with step1/step2: anchored to Evidencemap/res/thememiner_agent (consumed by the Evidence Agent)
_RES = Path(__file__).resolve().parent.parent / "Evidencemap" / "res"
OUTDIR = _RES / "thememiner_agent"
CORE_TERMS = OUTDIR / "02_core_terms.csv"

# >>> The experiment context is the single biggest factor on label quality <<<
# Species is no longer hardcoded: run() resolves it from --species / --species_id /
# --species_ref_csv (see _resolve_experiment_context). BN is only the fallback default
# when the species cannot be resolved.
_ANALYSIS_TAIL = (
    "Analysis: over-representation analysis (g:Profiler) of a differentially "
    "expressed gene set; GO (BP/MF/CC) and KEGG terms combined."
)
_DEFAULT_SPECIES_LABEL = "Brassica napus (allotetraploid oilseed rape)"
EXPERIMENT_CONTEXT = f"Species: {_DEFAULT_SPECIES_LABEL}. {_ANALYSIS_TAIL}"

# Species reference genome table (taxid/species name -> latin name); overridable via config.
SPECIES_REF_CSV = (
    Path(__file__).resolve().parents[3] / "species" / "species_reference_genomes.csv"
)


def _species_label_from_ref_csv(species: str, species_id: str, ref_csv) -> str:
    """Look up the latin name in species_reference_genomes.csv by taxid or genome_token.

    Returns a latin name like ``Triticum aestivum``; empty string if not found. The table
    has BOM/CRLF, so read uniformly with utf-8-sig + csv.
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
    """Assemble the ``Experimental context`` text sent to the LLM.

    Priority: explicitly provided full context > latin name found in the reference table >
    fallback default species. The default behavior thus varies with --species, while the
    caller can still override the whole description in one go.
    """
    if explicit and str(explicit).strip():
        return str(explicit).strip()
    latin = _species_label_from_ref_csv(species, species_id, ref_csv) if (species or species_id) else ""
    label = latin or _DEFAULT_SPECIES_LABEL
    return f"Species: {label}. {_ANALYSIS_TAIL}"

MODEL       = "glm-5.2"      # default model; overridable via GLM_MODEL_NAME in main/.env
MAX_TOKENS  = 8192           # generous budget for reasoning models; no waste once thinking is off
TEMPERATURE = 0
UNASSIGNED  = "M00_unassigned"
MIN_CORE_FOR_LLM = 2       # modules with fewer core terms than this are not sent to the LLM

# --- Batched concurrent generation (enabled for many modules): a single large payload
# (genes3000: 47 modules, 9.3KB) was the main trigger of glm-5.2 empty responses;
# batching shrinks each payload, and 3-way concurrency stays within the coding-paas
# rate-limit safety margin. Cross-batch label conflicts are resolved by the "labels already
# used" constraint + a conflict-renaming round. ---
BATCH_MIN_MODULES = 20     # batch only when the number of modules sent to the LLM exceeds this; otherwise keep the original single call
BATCH_SIZE         = 16    # modules per batch
BATCH_WORKERS      = 3     # concurrent batches (safe upper bound vs GLM 429 backoff)
DEDUP_MAX_ROUNDS   = 3     # max rounds of cross-batch rename-on-collision; beyond this, fall back to a module-number suffix
INCLUDE_UNASSIGNED = False  # M00 is not a real module and does not participate in theme naming by default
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
    """Build the minimal input for the LLM: only module ids and core-term descriptions."""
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
    """Read GLM config: prefer main/.env, then allow real environment variables to override."""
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
    """Whether this is a GLM endpoint (reasoning model; thinking must be off so the JSON lands in content)."""
    low = (base_url or "").lower()
    return (model or "").lower().startswith("glm") or "bigmodel" in low or "z.ai" in low


def _is_kimi(base_url, model):
    """Whether this is a Kimi coding endpoint (api.kimi.com/coding).

    k3 is a reasoning model with switchable thinking (off -> JSON lands in content);
    in thinking-disabled mode the endpoint only accepts temperature=0.6 (0 returns 400)."""
    low = (base_url or "").lower()
    return (model or "").lower().startswith("k3") or "kimi" in low or "moonshot" in low


def _is_deepseek(base_url, model):
    """Whether this is a DeepSeek endpoint (v4 enables reasoning by default; thinking passed at top level)."""
    low = (base_url or "").lower()
    return "deepseek" in low or (model or "").lower().startswith("deepseek")


def _extract_json_object(content):
    """Parse JSON that may be wrapped in markdown fences or surrounded by prose
    (GLM/Claude often fence their output); a no-op for bare JSON. Matches the parsing
    used in Thememiner_agent/model-test."""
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
    """Call GLM (OpenAI-compatible /chat/completions) to generate the theme list; returns None without config.

    Same call style as Thememiner_agent/stage4_naming.py::LLMClient.chat_json:
    requests + Bearer + response_format=json_object + 4 exponential-backoff retries.
    GLM is a reasoning model; turn thinking off so the JSON lands directly in content."""
    env = _load_glm_config()
    base_url = (env.get("GLM_BASE_URL") or "").rstrip("/")
    api_key = env.get("GLM_API_KEY") or ""
    model = env.get("GLM_MODEL_NAME") or MODEL
    if not api_key or not base_url:
        return None
    import requests  # same as stage4_naming.py: import only when needed
    url = f"{base_url}/chat/completions"
    payload = {
        "model": model,
        "temperature": TEMPERATURE,
        "messages": [{"role": "system", "content": system_prompt},
                     {"role": "user", "content": user_prompt}],
        "response_format": {"type": "json_object"},
        "max_tokens": MAX_TOKENS,
    }
    # GLM_THINKING: "disabled" (default, reasoning off for deterministic JSON) | "enabled"/"max"
    # (reasoning on; max = thinking.budget_tokens set directly to the endpoint cap of 65536).
    mode = (env.get("GLM_THINKING") or "disabled").strip().lower()
    is_glm, is_kimi = _is_glm(base_url, model), _is_kimi(base_url, model)
    if is_glm or is_kimi or _is_deepseek(base_url, model):
        if mode in ("enabled", "max"):
            if is_glm or is_kimi:
                payload["thinking"] = {"type": "enabled"}
                if mode == "max":
                    payload["thinking"]["budget_tokens"] = 65536
                payload["max_tokens"] = 98304   # budget 65536 + headroom for the JSON body
                if is_kimi:
                    payload["temperature"] = 1   # k3 thinking-enabled only allows t=1
            else:  # deepseek: reasoning on by default, set enabled explicitly (no budget_tokens support)
                payload["thinking"] = {"type": "enabled"}
                payload["max_tokens"] = 16384
        else:
            payload["thinking"] = {"type": "disabled"}
            if is_kimi:
                payload["temperature"] = 0.6   # k3 thinking-disabled only allows 0.6
    headers = {"Authorization": f"Bearer {api_key}", "Content-Type": "application/json"}
    for attempt in range(4):
        try:
            r = requests.post(url, json=payload, headers=headers, timeout=180)
            r.raise_for_status()
            content = r.json()["choices"][0]["message"]["content"]
            parsed = _extract_json_object(content)
            # with response_format=json_object some providers force a top-level object -> unwrap the inner list
            if isinstance(parsed, dict):
                for v in parsed.values():
                    if isinstance(v, list):
                        parsed = v
                        break
                else:
                    parsed = [parsed]
            return parsed
        except Exception as exc:  # noqa: BLE001 - occasional proxy/endpoint flakiness
            if attempt < 3:
                time.sleep(2 ** attempt)  # 1, 2, 4 s backoff
            else:
                print(f"[step3] GLM call failed: {exc}", flush=True)
                return None
    return None


def write_thememiner_json():
    """Write step3 themes + step1's module-term assignment into Thememiner.json.

    Schema adapted to evidence/Evidence Agent.py:
        [{"module_id","theme_name","theme_description","term_ids","kegg_pathways"}]
    - module_id/theme_name come from 03_module_themes.csv (label_en);
    - term_ids (GO) / kegg_pathways (KEGG) come from 01_term_table.csv by module assignment;
    - M00_unassigned is not emitted (consistent with production), so the Evidence Agent's
      Stage1_unassigned skips it.
    The Evidence Agent's Stage1_core joins on term_table.module == Thememiner.json.module_id;
    both use this pipeline's "M01.." numbering, so they match exactly.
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
        # Filter placeholder/empty themes: the "..." example in the step3 LLM prompt may be
        # echoed verbatim, or some fallback themes have no terms; such themes are not written
        # to Thememiner.json to avoid downstream compute_theme_scores errors on empty themes.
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
          f" ({len(out)} themes, consumed by Evidence Agent.py)")


def run(outdir, api_url=None, api_key=None, model=None,
        batch_min_modules=None, batch_size=None, batch_workers=None, dedup_max_rounds=None,
        species=None, species_id=None, species_ref_csv=None, experiment_context=None):
    """Pipeline entry point: run step3 against ``outdir`` (reads step2's
    02_core_terms.csv there, writes 03_* and the evidence-compatible
    Thememiner.json). Optional GLM overrides take precedence over main/.env --
    they are pushed to env vars, which ``_load_glm_config`` honors.
    The 4 batching parameters (None = module-constant defaults 20/16/3/3).
    species/species_id/species_ref_csv resolve the species context sent to the LLM;
    when experiment_context is given it overrides the whole thing (None = auto-resolve by species)."""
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
    """Label normalization key: lowercase + collapsed whitespace, for cross-batch duplicate
    detection (case/whitespace differences count as duplicates)."""
    return " ".join(str(name or "").lower().split())


def _chunked(lst: list, size: int):
    """Slice into sequential batches, no overlap, no omission."""
    for i in range(0, len(lst), size):
        yield lst[i:i + size]


def _batch_user_prompt(payload_slice: list, taken: list) -> str:
    """Batch payload -> user prompt; ``taken`` lists labels already assigned in other batches, to avoid."""
    base = (f"Experimental context: {EXPERIMENT_CONTEXT}\n\n"
            f"Modules:\n{json.dumps(payload_slice, ensure_ascii=False, indent=2)}")
    if taken:
        base += ("\n\nLabels already used by OTHER modules of this experiment "
                 "(do NOT reuse or closely mirror any of them):\n"
                 + json.dumps(sorted(taken), ensure_ascii=False, indent=2))
    return base


def _find_label_conflicts(themes: list) -> dict:
    """Return {normalized label: [theme, ...]}; only conflict groups with >=2 themes."""
    groups: dict = {}
    for th in themes:
        if not isinstance(th, dict) or not th.get("module_id"):
            continue
        groups.setdefault(_norm_label(th.get("label_en", "")), []).append(th)
    return {k: v for k, v in groups.items() if len(v) >= 2}


def generate_themes_batched(payload: list):
    """Batched concurrent theme generation + cross-batch dedup.

    1) Slice into BATCH_SIZE batches in module order, call call_glm with BATCH_WORKERS concurrency;
    2) After merging, detect cross-batch duplicate labels (same normalized label); conflict modules
       are re-sent in a small batch together with all occupied labels for renaming, looping up to
       DEDUP_MAX_ROUNDS;
    3) Any remaining conflicts get a module-number suffix as fallback (deterministic, ensures
       globally unique labels).
    Returns list[dict] (same structure as a single call_glm); None if all batches failed."""
    batches = list(_chunked(payload, BATCH_SIZE))
    print(f"[1b] batched concurrent generation: {len(payload)} modules / {len(batches)} batches × "
          f"~{BATCH_SIZE} modules, concurrency {BATCH_WORKERS}", flush=True)
    from concurrent.futures import ThreadPoolExecutor, as_completed
    themes: list = []
    added: set = set()

    def _merge(part, allowed: set) -> int:
        """Merge modules of ``part`` that belong to this batch's ``allowed`` and are unseen
        (the model may return out-of-scope/duplicate modules; filter strictly by module_id,
        dedup, keep first)."""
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
            print(f"    batch done: requested {len(allowed)} modules, accepted {n}", flush=True)
    if not themes:
        return None

    # Cross-batch duplicates: rename conflicting modules (with all occupied labels as an avoidance list)
    for round_no in range(1, DEDUP_MAX_ROUNDS + 1):
        conflicts = _find_label_conflicts(themes)
        if not conflicts:
            break
        dup_ids = sorted({th["module_id"] for grp in conflicts.values() for th in grp})
        print(f"[1c] dedup round {round_no}: {len(conflicts)} conflicting groups, renaming modules "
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

    # Fallback: unresolved duplicates get a module-number suffix (deterministic)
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
    print(f"[2] LLM returned {len(themes)} themes (batched path)", flush=True)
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
    print(f"[1] {len(payload)} modules sent to the LLM (core terms >= {MIN_CORE_FOR_LLM})")

    # Many modules: batched concurrent generation (shrinks the per-call payload, avoiding
    # glm-5.2 empty responses on large inputs);
    # few modules: original single call, behavior unchanged.
    if len(payload) > BATCH_MIN_MODULES:
        themes = generate_themes_batched(payload)
    else:
        themes = call_glm(SYSTEM_PROMPT, user_prompt)
    if themes is None:
        manual = OUTDIR / "03_module_themes_manual.json"
        print("[2] No GLM config detected (GLM_API_KEY/GLM_BASE_URL); prompt written out.")
        print(f"    Set the key and rerun, or save the model's returned JSON as {manual} and rerun.")
        if manual.exists():
            themes = json.loads(manual.read_text())
            print(f"    -> detected {manual.name}, read {len(themes)} entries")
        else:
            sys.exit(0)
    else:
        print(f"[2] LLM returned {len(themes)} themes")

    # Guard: themes may be empty (LLM returned nothing / no module reached MIN_CORE_FOR_LLM and
    # none were sent); pd.DataFrame([]) has no columns -> set(th["module"]) below would KeyError.
    # Initialize with an empty module column so the solo logic below reuses term descriptions
    # for those modules.
    th = pd.DataFrame(themes)
    th = th.rename(columns={"module_id": "module"}) if not th.empty else pd.DataFrame(columns=["module"])

    # Single-core-term modules: use the term description as the theme directly, no LLM call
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
        print(f"[3] {len(solo)} single-core modules reuse the term description directly")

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

    print(f"\n[OK] theme table -> {OUTDIR/'03_module_themes.csv'}")
    if (~th["coherent"].fillna(True)).any():
        bad = th.loc[~th["coherent"].fillna(True), "module"].tolist()
        print(f"[!] modules the LLM judged incoherent (manual clustering review needed): {bad}")
    print(th[["module", "n_core", "label_en", "label_zh", "coherent"]]
          .to_string(index=False, max_colwidth=48))

    write_thememiner_json()


if __name__ == "__main__":
    main()
