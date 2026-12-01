# Traceviz_Agent — Gene Provenance Explainable Network Visualization

> Source location: `main/agents/Traceviz_Agent/`:
> `build_trace_network.py` (main CLI entry), `data_loading.py` (stage 1), `graph_builder.py` (stage 2),
> `llm_explain.py` (stage 3, **currently enabled**), `provenance.py` (**Plan A: auditable LLM decision annotation layer**),
> `html_renderer.py` (stage 4), `templates/trace_network.html.j2` (frontend template),
> `vendor/echarts.min.js` (ECharts 5.5.1 offline cache), `tests/test_provenance.py`,
> `tools/audit_sanity_check.py`
> Entry script: `run_Traceviz_Agent.py`

## 1. Overall Responsibility

**The pipeline's terminal summarization/visualization agent**: builds a **single self-contained offline HTML** gene
provenance network from the outputs of one pipeline run — starting from the ranked genes in `gene_rank.json`, it organizes
the 3 components of final_score, themes, GO/KEGG term groups, GeneProfiler evidence, and LLM explanations into an interactive ECharts network,
openable directly via `file://` with no external links.

Design goals: all data embedded (Top-N switching happens client-side), deterministic radial layout (no force-directed jitter),
accessible color palette (light theme, CVD-verified + per-category shape as secondary encoding — the early Light/Dark dual-theme
toggle has been removed from the template; it is now a single light theme), build-time self-checks (`verify_bundle`),
and **auditable LLM decisions** (Plan A).

> **Current code status**: the LLM explanation stage (`llm_explain.run_llm_stage`) **is currently enabled** —
> `build_trace_network.main()` calls it normally and issues LLM requests when `--no-llm` is not passed; with `--no-llm` it is
> skipped, `meta.llm_genes` is set to 0, and `meta.llm_used=false` (the cache is untouched).

### Plan A: Auditable LLM Decision Annotation Layer (`provenance.py`)

A **reliability design** new in the current version: throughout the pipeline, LLMs participate in theme clustering/naming,
gene→theme confidence, and more; Traceviz, as the terminal visualization, must be able to mark "which conclusions come from the
LLM and which from statistics" instead of blending the two into the same visual channel. Three mechanisms:

1. **Provenance categories**: every node / edge is annotated with an information-source category
   `llm` (LLM judgement) / `hybrid` (LLM scope + statistics) / `statistical` (Statistical) /
   `derived` (Derived / config);
2. **Statistical cross-validation of gene_theme edges** (`evaluate_support`): for each LLM-asserted gene→theme edge, it checks whether the
   gene actually appears in that theme's **term gene lists**, assigning a four-level support:
   `corroborated` (hit a significant term) / `weak` (only non-significant terms) / `unsupported` (zero hits) /
   `unknown` (terms not in the index; not negative evidence); zero hits with confidence ≥ `FLAG_CONFIDENCE(0.70)` are marked **flagged**;
3. **LLM dependency** (`llm_dependency`): the proportion of `final_score` attributable to LLM judgment:
   `dep = Σ wᵢ·sᵢ·taintᵢ / Σ wᵢ·sᵢ`, where `COMPONENT_TAINT = {gene_relevance: 0.5,
   theme_evidence: 1.0, ppi_support: 0.0}` (theme_evidence's confidence comes from the LLM → 1.0;
   gene_relevance is compared against text with LLM-written components → a conservative 0.5; ppi_support is unrelated to the LLM → 0.0).

> **`unsupported` ≠ wrong**: zero hits only means "this claim lacks independent evidence within this pipeline"; it may come from the LLM's genuine
> prior knowledge (beyond enrichment coverage) or from a hallucination — `provenance.py` only annotates, never adjudicates, leaving the call to humans.

## 2. Inputs and Invocation

### 2.1 Entry Script Mechanics (`run_Traceviz_Agent.py`)

- Loads `build_trace_network.py` by path with `importlib` (**after inserting the agent directory into `sys.path`**, since internally it
  imports sibling modules as `from data_loading import ...`), registers it in `sys.modules`, then execs it;
- After replacing `sys.argv`, it calls `ag.main()` in the same process; at runtime it wraps `sys.stdout`, and per stage marker lines
  (the Chinese-literal markers `data loading complete` / `graph built` / `LLM: newly generated` or `LLM stage skipped`, shown here translated) prints
  `[timing] Traceviz_Agent/<segment> <seconds>` (segments `0_load_dataset` / `1_build_graph` /
  `2_llm_explain` / `3_checks_render`);
- CLI parameters: `--output_name` (default `out/new`, **must already contain BioTheme/GenePrioritizer results**),
  `--top` (default 20, the HTML default Top-N gene count, options 10/20/50/-1 all), `--no_llm`,
  `--llm_genes` (default 20), `--refresh_echarts` / `--skip_checks` / `--open`;
- On completion it prints the `trace_network.html` path and size.

### 2.2 Upstream Inputs (`data_loading._DIRS`: new layout first, legacy-numbered/flat legacy names auto-fallback)

| Upstream agent (step) | Output files | Traceviz usage |
|---|---|---|
| BioTheme/1_Enrich | `gokegg/go_{nonsig,highlighted,sig}_terms.json`, `rescue_filter/go_sig_merged.json`, `gokegg/kegg_{sig,nonsig}_terms.json` | Builds the GO/KEGG term statistics index (p-values/term_size/genes) → aggregated node details + each gene's most significant term |
| BioTheme/2_Themebuild | `Thememiner.json` (**the sole authority for GO term aggregation counts**), `01_term_table.csv`, `03_module_themes.csv` | Theme nodes / GO aggregation / KEGG anchoring, term membership and rescued flags, theme Chinese/English names and rationale |
| BioTheme/3_Gene_annotate | `GeneProfiler.json` (Function/Family/Domains/Subcellular/GO/KEGG) | Gene node evidence tooltips + LLM gene prompt input |
| BioTheme/4_Evidence_map | `final_mapping.json`, `theme_gene_pairs.json` | gene↔theme provenance pairs (→ gene_theme edges and confidence), theme member gene tables |
| GenePrioritizer/1_Gene_PPI | `all_themes/all_themes_ppi_edges.json` (**optional**, empty when missing) | Per-gene Top-8 partners → PPI_support tooltip (the network is still built when missing) |
| GenePrioritizer/2_Gene_evidence | `gene_rank.json` (ranking[]/fusion_weights/theme_weights), `deterministic/theme_scores.json` | **The network skeleton's starting point**: ranked genes + three components + theme weights |

Path resolution is handled uniformly by `data_loading.resolve(ds, key, filename)` (`_DIRS` provides a list of candidate directories
per key, "newest first, legacy-name fallback"; `--dataset` is the dataset root directory).

Note: Traceviz **does not consume Mechanism_Agent's outputs** — the two are sibling downstream agents that jointly consume
BioTheme/GenePrioritizer results; Mechanism uses the RRA ranking table, Traceviz uses the deterministic two-factor scoring's `gene_rank.json`.

## 3. Step-by-Step Analysis

Main flow order: `load_dataset` → `build_graph` → (`run_llm_stage`, skippable with `--no-llm`) → `verify_bundle` self-checks →
`ensure_echarts` → `render_html` → write `build_meta.json`.

### Stage 1: Data Loading and Cleaning (`data_loading.py::load_dataset`)

- **Cleaning utilities**: `to_float` (confidence is usually a string), `to_bool`, multi-values split by `|` (then strip, compatible
  with and without surrounding spaces), KEGG columns additionally split by `;`, term_table's genes column split by `/`; pathlib throughout
  (dataset paths may contain spaces).
- **Term statistics index (two tiers)**: a priority index for display — GO priority `go_sig_merged` (rescue-merged version) →
  `go_nonsig` → `go_highlighted`; KEGG: `kegg_sig` → `kegg_nonsig` (first one read wins).
  Additionally there are **full-union indexes `go_stats_all` / `kegg_stats_all`** (`load_term_stats_all`, the direct data source for
  Plan A support judgments): when the same term appears in multiple files, genes take the **union**, p_adjusted/p_value take the **minimum**,
  rescued takes the **OR**; terms unique to `go_sig_merged` (absent from go_sig) fall back to a rescued judgment. term_index must use
  the union version — using the priority version causes "later-read files overwriting gene lists", producing **false unsupported** results.
- **Per-gene most significant term**: a gene is a member of the term's `genes` list; significance = smallest `(p_adjusted, p_value)`.
- **PPI partners**: edges are expanded bidirectionally into an adjacency table; the same partner across themes is deduplicated by partner,
  keeping the max score + up to 6 theme_ids; per gene, the **Top-8** by descending score.
- **Theme four-way join**: `Thememiner.json` × `theme_scores.json` (semantic_similarity/theme_weight etc.) ×
  `03_module_themes.csv` (label_en/label_zh/coherent/rationale) × `theme_gene_pairs.json`
  (theme_confidence/member genes).
- **Display-level theme id renaming**: after all joins, `M(\d+) → T\1` (M01→T01) is applied in a single pass, covering all structures.

**Outputs** (data dict, 16 keys): `ranking, genes_by_id, profiler, themes, mapping, go_stats, kegg_stats,
go_stats_all, kegg_stats_all, term_table, ppi_partners, gene_best_terms, counts{...}` plus the metadata keys
`dataset_path / params / fusion_weights / score_version / theme_weights`. Note that it does **not** contain
`gene_alias_map` (see below).

### Stage 2: Provenance Network Construction (`graph_builder.py::build_graph`)

**7 node categories** (`CATEGORIES`, the index is the frontend category number): 0 Gene, 1 Relevance, 2 Theme evidence,
3 PPI support, 4 Theme, 5 GO terms, 6 KEGG terms; all nodes are uniformly sized (`NODE_SIZE=22`).

Node and edge construction:

1. Ranked gene nodes + per gene 3 **score component nodes** (`comp:<gene>:relevance|evidence|ppi`) +
   `score_component` edges (value = fusion weight, read from `gene_rank.json`'s `params.fusion_weights`;
   the three keys have default fallbacks `gene_relevance→0.4 / theme_evidence→0.4 / ppi_support→0.2`, for display only —
   the current two-factor scoring actually writes gene_relevance/theme_evidence at 0.50 each);
2. Quantitative contributions between component nodes and themes (`confidence × theme_weight`, with is_max flagged);
3. PPI information (best_theme/core_score/weighted_degree/Top-8 partners);
4. One **`gene_theme` edge** per gene per theme: `comp:<g>:evidence → theme:<t>`, value = confidence;
5. Theme nodes + **GO aggregation nodes** (the term list comes strictly from Thememiner.json's term_ids — the GO-only authority;
   statistics fields are backfilled from go_stats/term_table dual sources) + **`theme_terms` edges**;
6. KEGG aggregation nodes: **anchor terms** (Thememiner kegg_pathways, anchor=True) + **enrichment-derived terms**
   (theme member genes ∩ term genes ≥1, anchor=False); sorted by `(not anchor, -n_gene_in_theme, p_value)`.

**Plan A injection points (completed within the same build pass)**:

- Every node/edge carries `prov` (categories per `NODE_PROV_BY_CATEGORY` / `EDGE_PROV_BY_TYPE`); among **nodes**, the six
  categories gene/comp:evidence/comp:ppi/theme/go/kegg additionally carry `payload.prov_note` (comp:relevance does not;
  **edges** only have the short `prov` field; a gene_theme edge's payload is `support`);
- **Every `gene_theme` edge** (`comp:<g>:evidence → theme:<t>`) additionally runs `prov.evaluate_support`:
  writing `sup` (support level, short field for the frontend), `flag` (1 = high-confidence zero-support), `payload.support` (containing
  `sig_hits`/`weak_hits`/`n_sig`/`n_weak`/`n_checked`), and adds a confidence line-width encoding to the edge
  (`lineStyle.width = 1.0 + 3.0×confidence`, also active outside audit mode);
- **Every gene node** additionally writes `payload.llm_dependency` and the top-level short field `dep` (for frontend visual encoding:
  gene node border width encodes LLM dependency);
- **Every theme node** additionally writes `payload.audit` (the `audit_theme` result) and the top-level `flag` (1 = statistical grounding warning for the theme);
- The build collects `audit_records` (edges / genes / themes), finally compressed by `_summarize_audit` into `graph["audit"]`.

**Scale baseline** (measured on the Arabidopsis dataset): ~750 nodes = 180 genes + 540 components + 10 themes + 10 GO aggs +
10 KEGG aggs; 965 edges = 540 score_component + 405 gene_theme + 20 theme_terms.
LLM dependency is typically high (theme_evidence holds half the weight with taint=1.0; mean ≈ 0.7 magnitude) — which is exactly the
information the audit mode is meant to expose explicitly.

### Stage 3: LLM Explanations (`llm_explain.py::run_llm_stage`, **currently enabled**)

- **Configuration**: `GLM_BASE_URL/GLM_API_KEY/GLM_MODEL_NAME` from `main/.env` (real environment variables can override;
  `GLM_MODEL_NAME` falls back to `glm-5.3` when absent); OpenAI-compatible interface, `temperature=0.3`, `max_tokens=8192`,
  `response_format=json_object`, 4 retries with exponential backoff (per-attempt timeout 180s); the endpoint is auto-detected across three families —
  GLM (glm*/bigmodel/z.ai) appends `thinking={"type":"disabled"}` (`GLM_THINKING` switches
  disabled/enabled/max; enabled/max use budget_tokens=65536, max_tokens=98304, Kimi temperature 1.0,
  DeepSeek mode max_tokens=16384), Kimi (k3*/kimi/moonshot) only accepts temperature 0.6/1.0 depending on the reasoning switch,
  and DeepSeek's thinking is a top-level parameter. Without a key it prints a notice and skips (returning `None`,
  no error; the notice line is reprinted on every call, not once).
- **Cache**: `Traceviz_Agent/llm_cache.json` (`CACHE_VERSION = 2`; from v2 on the prompts/outputs are English,
  incompatible with the v1 Chinese cache), key = sha256(version+model+category+input); a version/model mismatch invalidates the entire cache,
  and **failures are never written to cache**. Reruns only incrementally compute missing entries.
- **Theme explanations** (all themes): the input is each theme's first 24 GO terms + KEGG anchor term names + Chinese/English theme names; the LLM explains
  "why these terms cluster into one theme and what it means biologically", outputting English ≤120 words + ≤5 core term ids.
- **Gene explanations** (the top `--llm_genes` genes by `final_score`, default 20): the input is rank/final_score/three-component detail/
  annotations; the LLM explains "what drives this gene's ranking", outputting ≤120 words + `main_driver` (one of the three components; invalid
  values fall back to the weighted-contribution argmax). **Note**: the gene-explanation system prompt hard-codes the weight copy "weight 0.4 / 0.4 / 0.2",
  unrelated to the actual fusion_weights — with the current two-factor scoring actually at 0.50/0.50, the weights told to the model in the prompt
  disagree with the real weights (a known blemish; keep it in mind when interpreting main_driver).
- **Hallucination filtering**: `core_terms` are filtered against the theme's known term_ids set; on failure it falls back — the tooltip still shows all
  deterministic information.
- **Statistics line**: `[traceviz] LLM: N newly generated · M cache hits · K failures` (the marker is emitted in Chinese by the code; the same counts also go into `meta.llm_stats` and are
  persisted to build_meta.json); with `--no-llm` it prints `--no-llm: LLM stage skipped` (Chinese literal) instead and sets `meta.llm_genes` to 0.

### Stage 3.5: Build-Time Self-Checks (`verify_bundle`)

**①–⑪ Structural consistency checks** (any failure → returns `ok=False`, but does not abort the build):

① gene node count == ranking count; ② component nodes == 3×genes; ③ theme nodes == Thememiner theme count;
④ gene_theme edge count == final_mapping pair count; ⑤ each theme's GO aggregation count == Thememiner term_ids count;
⑥ GO term rows' statistics complete (`p_adjusted`/`n_gene`/`rescued` all non-empty); ⑦ KEGG aggregation nodes non-empty;
⑧ KEGG anchor term count == Thememiner kegg_pathways; ⑨ confidence converted to numeric (spot-checking the first gene node's `top_conf_theme_confidence` field, not exhaustive);
⑩ required payload fields non-empty for each node category; ⑪ no residual `M\d+`-style theme ids (M→T renaming applied).

**⑫–⑯ Plan A audit self-checks** (`_verify_provenance`, defined in `build_trace_network.py`; only prints
`[OK]/[WARN]`, **does not affect the `ok` semantics of ①–⑪**):

| # | Check | Warning threshold |
|---|---|---|
| ⑫ | Every node/edge has a `prov` field (full coverage) | WARN if any is missing |
| ⑬ | `gene_theme` support distribution (corroborated/weak/unsupported/unknown + unsupported rate) | unsupported rate > `UNSUPPORTED_WARN_RATIO(0.30)`; plus ⑬b: `unknown` share > 10% hints the term index does not cover the theme's terms |
| ⑭ | High-confidence (≥`FLAG_CONFIDENCE(0.70)`) gene→theme assertions with zero enrichment hits, listed individually (first 15) | WARN if any exist |
| ⑮ | Theme statistical-grounding warnings (`rescue-heavy` / `no-significant-term` / `confidence-similarity-gap` / `incoherent-but-confident` / `terms-missing-from-enrichment`) | WARN if any theme is flagged |
| ⑯ | LLM dependency statistics over **all ranked genes** (mean/median/p90 + among the top 30 genes by descending dependency, the
number >`DEPENDENCY_WARN(0.60)` — unrelated to the frontend Top-N concept) | Report only |

> The flagged edges from ⑭ are also written to `build_meta.json`'s `audit.flagged_edges` (up to 200, by descending confidence),
> so they can be diffed **without opening a browser**.
> `tools/audit_sanity_check.py` is instead a **pre-run pre-check** (Phase 0): it verifies that ranking gene names can be hit in the enrichment terms'
> genes lists (ID-system consistency is the precondition for unsupported judgments to be meaningful), outputting raw/norm hit rates in two tiers —
> norm ≥90% can proceed to Phase 1; 70–90% indicates an alias-mapping problem (an alias table must be added to `provenance.normalize_gene`;
> note that `graph_builder`'s `gene_alias_map` mount point is reserved but `data_loading` never generates that key, so the alias capability is
> currently **dormant** and must be wired up manually); below 70% do not continue (there, unsupported only reflects ID-system inconsistency, not
> LLM quality). The pre-check hard-codes only **new-layout** dataset paths; for the legacy layout, edit the constants inside the script manually.


### Stage 4: HTML Rendering (`html_renderer.py` + Jinja2 template)

- **`ensure_echarts`**: prefers the `vendor/echarts.min.js` cache (>100KB validation); otherwise downloads ECharts 5.5.1 along a 3-CDN chain
  (jsdelivr → unpkg → npmmirror); if all three chains fail and an old local cache exists, it prints `[warn]` and falls back to the
  old cache (no size validation); in no case does it produce HTML referencing a CDN.
- **`render_html`**: Jinja2 renders the template, injecting the data JSON / ECharts source / DEFAULT_TOP etc. (it also injects
  7 Jinja variables such as DATASET_NAME that the template currently does not use — dead parameters; the frontend audit mode's initial state is hard-coded
  `AUDIT_MODE=false`, so the injected `AUDIT_DEFAULT` has no effect); JSON escapes `< > &` and U+2028/2029,
  and it checks whether echarts.min.js itself contains `</script` (raising if found) to prevent `</script>` escape.

**Template frontend essentials**:

- **Layout algorithm**: `layout:'none'` + frontend deterministic polar radial layout — R1 genes inner ring, R2 components second ring,
  R3 themes third ring, R4 GO/KEGG outermost ring; start angle -π/2; Top-N/Single switching recomputes coordinates client-side (no rebuild);
- **Visual encoding**: 7 node categories map one-to-one to 7 shapes (circle/diamond/triangle/pin/roundRect/rect/arrow,
  legend uses the same shapes); the 7-color palette is CVD-verified (light theme); edges are uniform 1.5px gray straight lines with arrows (gene→score→theme→GO/KEGG
  one-way); emphasis focuses adjacency, labels avoid overlap, roam supports zoom/pan;
- **Interactions**: Genes dropdown Top 10/20/50/All/**Single gene** (with a three-tier gene lookup strategy: case-insensitive exact →
  unique prefix → unique substring, compatible with isoform suffixes); Data table button; clicking a node → tooltip rendered by category
  (gene Score composition table, Theme contributions table with ★max items, Top partners table, collapsible GO/KEGG detail table,
  the theme's raw rationale, LLM interpretation section); cross-node navigation;
- Raw PPI edges (thousands) **do not enter the graph**; each gene's Top-8 partners go only into the PPI_support tooltip.

**Audit mode (Plan A, frontend `AUDIT_MODE`)**:

- **`Audit mode` toggle** (`#auditToggle`): when on, **color yields to information source** (`color = PROV_COLORS[n.prov]`),
  while **shapes still encode node category** (each category's symbol unchanged), and the legend switches to the provenance legend — i.e. the color/shape
  dual channels do not conflict; simultaneously gene nodes' **border width** encodes LLM dependency (`0.5 + 3.5×dep`), theme nodes with statistical-grounding
  warnings get a thick orange border, gene_theme edges are colored by support level (`SUPPORT_STYLE[unsupported/weak/corroborated/unknown]`, flagged edges
  thickened to ≥3px and opaque), and **other edges are colored by provenance and dimmed** (opacity 0.35, yielding to gene_theme);
- **Normal-mode encoding** (only one item also applies without audit mode): gene_theme edge **line width** encodes confidence
  (`1.0 + 3.0×confidence`, written by graph_builder); gene border width and theme warning marks are audit-mode exclusive;
- **`Audit report` button** (`#auditReportBtn`): pops up a three-tab report —
  ① **Flagged assertions** (high-confidence gene→theme assertions with zero enrichment hits, clickable to jump to the gene),
  ② **Theme grounding** (per-theme term counts/significant counts/rescued ratio/semantic_similarity/confidence/coherent/flags),
  ③ **Gene LLM-dependency** (full ranking by descending dependency);
- **Provenance badges**: every tooltip's top shows the node's information-source category (`provBadge`, with a `prov_note` explanation);
- The HTML injects `PROV_META` via `<script type="application/json" id="tv-prov">`
  (actually containing the five keys `taint / flag_confidence / sig_alpha / unsupported_warn_ratio / dependency_warn`;
  `PROV_LABEL` / `PROV_COLORS` are JS constants hard-coded in the template, not injected through it); `DATA` embeds `graph["audit"]`;
  for older builds (no audit section) `AUDIT = null` and the two audit controls are auto-disabled (backward compatible).

**Outputs** (`<output_name>/Traceviz_Agent/`): `trace_network.html` (data + ECharts fully embedded,
typically 1–10 MB), `llm_cache.json` (LLM explanation cache), `build_meta.json` (build metadata).

`build_meta.json` contents:

- Full expansion of `graph["meta"]`: `dataset_path` / `score_version` / `fusion_weights` / `formulas`
  (final/evidence/relevance formula texts) / `ppi_edges_total` / `built_at` / `counts`
  (genes/components/themes/go_aggs/kegg_aggs/nodes/edges/gene_theme_edges) / `llm_genes` /
  `llm_stats` (new/hits/failures counts);
- `default_top` (`--top`), `llm_used` (whether the LLM stage ran);
- **`audit`** (`schema_version: 1`): `gene_theme_support` (total/corroborated/weak/unsupported/
  unknown/flagged), `flagged_edges` (≤200, by descending confidence), `themes` (per-theme `audit_theme` +
  `flags`), `llm_dependency` (mean/median/p90 + top 30 genes), `component_taint`, `thresholds`
  (`sig_alpha` / `flag_confidence`);
- `html_bytes` / `elapsed_sec` / `generated_at`.

## 4. Data Flow Overview

```
run_Traceviz_Agent.py (argv forwarding + stdout wrapping for timing)
  └─ build_trace_network.main()
       ├─ [1] load_dataset ──reads──> BioTheme / GenePrioritizer six file groups
       ├─ [2] build_graph ──> {categories, nodes, edges, gene_themes, genes_order, audit, meta}
       │        └─ Plan A: provenance annotation + evaluate_support + llm_dependency + audit_theme
       ├─ [3] run_llm_stage (fills payload.llm in place)──> llm_cache.json        [--no-llm can skip]
       ├─ [3.5] verify_bundle ──> [OK]/[WARN] (①–⑪ structural + ⑫–⑯ audit, skippable with --skip-checks)
       ├─ [4] ensure_echarts + render_html ──> trace_network.html (data + ECharts + PROV_META fully embedded)
       └─ build_meta.json (including the audit summary)
```

## 5. External Dependencies

1. **GLM LLM API** (`GLM_*` from `main/.env`) — used by stage 3 (**currently enabled**, disable with `--no-llm`);
2. **ECharts 5.5.1 CDN** — downloaded via the three-chain only on first build and cached into `vendor/` (jsdelivr → unpkg → npmmirror,
   >100KB validation), fully offline afterwards; **never produces HTML referencing a CDN**;
3. **Upstream pipeline local outputs** — BioTheme + GenePrioritizer six file groups (PPI optional);
4. **Python libraries**: `requests`, `jinja2` (agent itself); the runner additionally uses `python-dotenv`.

**Prerequisites**: `<output_name>` must already contain BioTheme_Agent and GenePrioritizer_Agent results
(run `run_BioTheme_Agent.py` + `run_GenePrioritizer_Agent.py` first).

## 6. How to Run

```bash
# Default: out/new, LLM explanations for the top 20 genes
python run_Traceviz_Agent.py

# Purely deterministic build (0 LLM calls)
python run_Traceviz_Agent.py --no_llm

# Larger default Top-N + more gene explanations
python run_Traceviz_Agent.py --top 50 --llm_genes 50

# Call the agent CLI directly (equivalent)
python main/agents/Traceviz_Agent/build_trace_network.py --dataset out/new --top 20
```

In the pipeline this is the `traceviz` stage: `--top` is forwarded from the pipeline's `--top_n`, and `--no_llm` from the pipeline's
`--no_llm`.

## 7. Notes (Implementation Details Worth Knowing)

- **`unsupported` is an annotation, not a verdict**: `provenance.py` only answers "does this claim have independent statistical support
  within this pipeline", making no right/wrong judgment; `unknown` means a missing index (not negative evidence), and ⑬b flags it separately;
- `COMPONENT_TAINT`'s `gene_relevance = 0.5` is a **conservative midpoint** (compared against text with LLM-written components);
  the value is written into `build_meta.json` and displayed in the frontend panel, and can be reweighted as needed;
- The theme id renaming `M(\d+) → T\1` runs **in a single pass after all joins**, covering all structures (the frontend displays T01,
  upstream files still have M01);
- The self-check `verify_bundle` returns `ok` but **does not abort the build** (problems are only printed), and ⑫–⑯ warnings likewise do not affect `ok`;
- `tests/test_provenance.py` covers the key functions of `provenance.py` (that module does not import
  `graph_builder`/`data_loading`, so it can be unit-tested independently);
- **Known frontend/backend disconnect**: the Data table's "Evidence category" column reads `pl.evidence_category`, but
  `_gene_payload` never writes that field → the column always shows "—";
- The runner sets `KMP_DUPLICATE_LIB_OK=TRUE` (protection against numpy/torch OpenMP conflicts) and redirects
  stdout/stderr to UTF-8.
