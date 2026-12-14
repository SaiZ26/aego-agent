# aego-agent Analysis Pipeline in Detail (Based on Source Code)

> This document was verified file-by-file against the source code of `run_pipeline.py`, the four runners, and all step modules under `main/agents/`.
> It describes the aego-agent analysis methodology in full pipeline order: the inputs, algorithms, formulas, thresholds, caching mechanisms, and output files of each step.
> All formulas, constants, and file names are taken directly from the code and can be cross-checked against the source.
> (The document only references the **key names** in `main/.env` and `1_Gene_PPI/.api_keys`, and never any credential contents.)

---

## Table of Contents

1. [Overall Architecture](#1-overall-architecture)
2. [Scheduling Layer: run_pipeline.py and the Four Runners](#2-scheduling-layer)
3. [Stage 1 BioTheme_Agent: Enrichment and Themes](#3-stage-1-biotheme_agent)
4. [Stage 2 GenePrioritizer_Agent: PPI and Ranking](#4-stage-2-geneprioritizer_agent)
5. [Stage 3 Mechanism_Agent: Mechanism Network and Interpretation](#5-stage-3-mechanism_agent)
6. [Stage 4 Traceviz_Agent: Provenance Visualization](#6-stage-4-traceviz_agent)
7. [Shared Infrastructure](#7-shared-infrastructure)
8. [Output Directory Overview](#8-output-directory-overview)
9. [Summary of Design Points](#9-summary-of-design-points)

---

## 1. Overall Architecture

aego-agent is a four-stage pipeline that turns "a list of differentially expressed genes → interpretable gene priorities + a mechanism network + provenance visualization".
The whole flow is orchestrated by [run_pipeline.py](../run_pipeline.py) in the repository root, which chains four independent runners in a fixed order; any stage failure aborts immediately:

```
Input gene CSV (+ background phenotype YAML, DE table optional)
        │
        ▼
┌─────────────────────┐   ┌──────────────────────┐   ┌────────────────────┐   ┌──────────────────┐
│ BioTheme_Agent      │   │ GenePrioritizer_     │   │ Mechanism_Agent    │   │ Traceviz_Agent   │
│ 1_Detect_extract    │──▶│ Agent                │──▶│ Evidence graph +   │──▶│ Provenance       │
│ 2_Enrich enrichment │   │ 1_Gene_PPI PPI       │   │ directional clues  │   │ network HTML     │
│ 3_Themebuild themes │   │ 2_Gene_evidence      │   │ Literature expand  │   │ (self-contained  │
│ 4_Gene_annotate     │   │ 3_Gene_Rank RRA      │   │ Generator/Reviewer │   │ ECharts) + LLM   │
│ 5_Evidence_map      │   │                      │   │ enforce/assemble   │   │ audit + Plan A   │
└─────────────────────┘   └──────────────────────┘   └────────────────────┘   │ annotation layer │
        │                          │                           │              └──────────────────┘
        └──────────────────────────┴───────────────────────────┴──────────────────┘
                                                             ▼
                                             <output_name>/ mirrored per-agent subdirectories
                                             + pipeline.log + timing_summary.{json,md}
```

| Stage | Runner | Core deliverables | LLM usage |
|---|---|---|---|
| BioTheme | `run_BioTheme_Agent.py` | `1_Detect_extract/input_profile.json`, `3_Themebuild/Thememiner.json`, `5_Evidence_map/{final_mapping,theme_gene_pairs}.json` | Input column judgment (step1, multi-column numeric only); theme naming (step3); theme confidence scoring when `--experiment_context` is set |
| GenePrioritizer | `run_GenePrioritizer_Agent.py` | `3_Gene_Rank/stage2_final_ranking.csv` (RRA ranking), `2_Gene_evidence/gene_rank.json` | None by default (only `--reason` generates Top-50 rationale text, never used in ranking) |
| Mechanism | `run_Mechanism_Agent.py` | `03_final/directed_network.tsv + mechanism_text.md` | Generator/Reviewer/Narrator/global synthesis; literature filtering and summarization |
| Traceviz | `run_Traceviz_Agent.py` | `trace_network.html` (self-contained offline) | Theme/gene node explanations (cached, incremental) |

**Two "threads" that run through the entire pipeline**:

- **Rank-aware**: the RRA rank in `stage2_final_ranking.csv` (1 = highest) is the single unified gene priority across the pipeline — Mechanism anchors its network on the top-N RRA genes, and Traceviz uses rra_rank for the Top-N view and gene-ring ordering.
- **Traceable evidence**: every Mechanism edge carries citable evidence IDs (`EV-*`/`CLUE-*`), and every LLM judgment in Traceviz gets a Plan A statistical support audit (corroborated / weak / unsupported / unknown).

---

## 2. Scheduling Layer

### 2.1 Stage Execution Model

In [run_pipeline.py](../run_pipeline.py):

- `STAGES = ["biotheme", "geneprioritizer", "mechanism", "traceviz"]`, executed in order.
- Each stage runs as an **independent subprocess** (the corresponding runner is launched with `sys.executable`, `cwd=` repository root); stdout/stderr are merged and tee'd in real time to `<output_name>/pipeline.log` while also printing to the terminal.
- Non-zero return code → `sys.exit(rc)` aborts immediately; later stages are not executed (on failure the output directory usually contains only `pipeline.log`).
- `--only <stage>` takes priority over `--from_stage <stage>` (resume from breakpoint / single-stage debugging); each agent has internal cache signatures, and completed computations are skipped on cache hit.

### 2.2 Parameter Forwarding Matrix

The pipeline assembles argv per stage (`ARGV_FNS`); key forwarding rules:

| Pipeline argument | biotheme | geneprioritizer | mechanism | traceviz |
|---|---|---|---|---|
| `--input_genes` | ✔ | — (consumes BioTheme outputs) | — (uses RRA top_n / its own list) | — |
| `--background` | — | ✔ | ✔ | — |
| `--species/--species_id/--genome_token` | ✔ | ✔ (species slot forwards `--ppi_species`) | — | — |
| `--ppi_species/--ppi_version` | — | ✔ | — | — |
| `--skip_ppi` | — | ✔ | — (auto-degrades if PPI outputs are missing) | — |
| `--de_table` | — | forwards `--de_table` only when non-empty | forwards `--deg_table` when explicitly given (empty string = disabled; unspecified = Mechanism default table) | — |
| `--top_n` | — | — | ✔ | ✔ (as `--top`, default 20) |
| `--no_literature` | — | — | ✔ (literature expansion is on by default) | — |
| `--no_llm` | — | — | — | ✔ |

Defaults: `--species bnapus --species_id 3708 --genome_token ZS11.v0`; `--ppi_*` defaults inherit `--species/--genome_token`; `--output_name` defaults to `out/<input file name without extension>`. A missing `--input_genes`/`--background` file exits immediately.

### 2.3 Directory Layout: Legacy-Name Read/Write + adopt/publish

Inside the analysis code, BioTheme and GenePrioritizer **still read/write under the legacy directory names** (`enrich_agent/`, `thememiner_agent/`, `geneprofiler_agent/`, `evidence_agent/`, `geneprioritizer_agent/`, `gene_rank_agent/`); the two runners:

1. **Before** running, `_adopt_legacy_layout`: adopts existing results in the new layout (mirroring `main/agents/` as `<Agent>/<step>/`) back into the legacy names so cached runs can resume;
2. **After** running, `_publish_agent_layout`: publishes everything uniformly into the new layout.

Mechanism and Traceviz lack this mechanism and are **read-side adaptive**: when resolving inputs they prefer "new layout first, legacy-numbered/flat legacy names as fallback" (Traceviz's `data_loading.resolve()`, and Mechanism's `_locate()` likewise, both backtracking at most 3 levels of parent directories).

### 2.4 Logging and Two-Level Timing Statistics

- Each runner prints `[timing] <Agent>/<step> <seconds>` marker lines within the stage (TAB-separated);
- The pipeline captures them line-by-line with the regex `^\[timing\] (\S+)\s+([0-9.]+)\s*$`, yielding **stage (runner process) + step (agent analysis step)** two-level timings;
- After everything completes it writes `<output_name>/timing_summary.json` and `timing_summary.md` (including a per-step share table).
- The Mechanism/Traceviz runners wrap stdout with `_StageTimingStdout`, splitting sub-segment timings by stage marker lines (e.g. `Generator phase:`, `loading complete`).

---

## 3. Stage 1 BioTheme_Agent

**Responsibility**: detect and split the input gene table, then turn the gene list into "statistically supported functional themes + a confidence-bearing mapping from every gene to themes".

### 3.1 1_Detect_extract: Input Gene Table Detection and Split Extraction

Code: `agents/BioTheme_Agent/1_Detect_extract/input_profiler.py`.

1. **Format detection (fast path first)**: reads CSV/TSV (`utf-8-sig` / `gbk` fallback), sniffs delimiter and header. Single-column or multi-column tables with no numeric signal resolve directly to `gene_only` with **zero LLM calls**.
2. **Fused code + LLM judgment**: multi-column tables with numeric signal run deterministic column profiling + optional LLM judgment (`GLM_*` from `main/.env`, disabled with `--no_input_llm` / `--no_llm`; failures degrade cleanly to code rules) and fuse under `manual override > validated LLM > code`.
3. **Split & cache**: writes `genes.csv`, optional `de_table.csv` (`gene, logFC, padj?, baseMean?`) or `expression_table.csv` (`gene, expression`), and `input_profile.json` into `<input_dir>/<stem>.parsed/` (keyed by source sha256 + rule version + model + overrides); publishes a manifest copy to `<out>/BioTheme_Agent/1_Detect_extract/input_profile.json` for downstream auto-discovery (`de_table.csv` → GenePrioritizer + Mechanism; `expression_table.csv` → GenePrioritizer only).

### 3.2 2_Enrich: Local GO/KEGG Enrichment Analysis

Code: `agents/BioTheme_Agent/2_Enrich/{enrich_driver.py, enrich.py, rescue.py, gosim/, medcpt.py}`; data: `main/species/gokegg/`, `main/species/obo_cache/`.

Flow (enrich_driver runs in order):

1. **Gene ID resolution**: the input CSV (single column, header allowed) is resolved, via `main/utils/genome_resolver.py`, against the species reference genome (`main/species/species_reference_genomes.csv`, NCBI aggregate record token=`NCBI`) into an annotatable gene set.
2. **Annotation mapping**: local gene membership tables for GO terms and KEGG pathways; on the GO side the **true-path rule** is applied — genes of child terms propagate upward to all ancestor terms, so ancestor term intersection counts are not underestimated.
3. **Hypergeometric over-representation test**: for each term compute

   ```
   p = 1 - HypergeomCDF(k-1; N, K, n)
   ```

   where N = total background genes, K = term gene count, n = input gene count, k = input ∩ term. KEGG pathway names are normalized via `go_enrich/kegg_names.py`.
4. **Multiple-testing correction** (`go_enrich/enrich_core.py`, method configurable via `--significance_threshold_method`):
   - **Default `fdr` (BH)**: `p_adjusted` is the BH-adjusted p-value;
   - Optional `g_scs` (g:Profiler-style set count correction): first solve for the significance threshold α_scs by bisection (or a 2000-permutation simulation, seed 0), then scale-bridge with `p_adjusted = min(1, p_value/α_scs × pval_threshold)` so the decision semantics align with g:SCS;
   - Significance is uniformly defined as `significant = p_adjusted < 0.05` (same semantics as g:Profiler): significant terms land in `go_sig_terms.json` / `kegg_sig_terms.json`, the rest in `*_nonsig_terms.json`.
5. **Driver filter** (g:Profiler style): hierarchical reduction for cases where "a parent term is entirely driven by a single more specific child term", preventing the same pathway's parent and child terms from repeatedly occupying theme slots; the filtered strong-signal terms are recorded in `go_highlighted_terms.json`.
6. **rescue v5 two-level rescue** (`rescue.py`, design doc `rescue_design_v5.md`): "recovers" terms that failed the significance threshold but are semantically/gene-wise highly consistent with already-significant terms:
   - **Semantic gate**: GO uses Wang semantic similarity (`gosim/wang.py`, edge-weight-propagation term-DAG graph similarity, IC-independent; formulas in `SUPPLEMENT_FACTS.md` §1, cached in `main/species/wang_sv_cache/`) ≥ **0.70**; KEGG uses MedCPT sentence-vector cosine ≥ **0.844**;
   - **Gene gate**: DAVID-style kappa statistic ≥ **0.35**. Kappa is computed on the **DEG list universe (0/1 gene vectors with N=|G|)**, measuring the overlap strength of the two terms' hit genes;
   - Passing both gates → merged into `rescue_filter/go_sig_merged.json`, but **`significant:false` is retained** — never impersonating statistical significance.
7. **Outputs** (`<out>/BioTheme_Agent/2_Enrich/gokegg/`): `go_sig_terms.json`, `go_nonsig_terms.json`, `go_highlighted_terms.json`, `kegg_sig_terms.json`, `kegg_nonsig_terms.json`, `rescue_filter/go_sig_merged.json`. Each term record carries `{native, name, description, p_value, p_adjusted, term_size, intersection_size, genes, significant, source}`.

### 3.3 3_Themebuild: Theme (Functional Module) Construction

Code: `agents/BioTheme_Agent/3_Themebuild/{thememiner_driver.py, step1_kappa_clustering.py, step2_core_terms.py, step3_llm_theme.py}`.

- **step1 kappa clustering**: all candidate terms from the previous step are nodes; the DAVID kappa between terms (0/1 gene vectors, universe = DEG list) is the edge weight; edges are built at **kappa ≥ 0.30**; Louvain community detection yields initial modules, followed by **recursive subdivision** (re-cluster within each module until stable), producing modules `M01…Mnn`; terms that fit no module go into the "unassigned module" **M00** (M00 is not a theme, only a backfill pool — see 3.5).
- **step2 core term selection**: each term in a module gets a composite dedup score

  ```
  score = -log10(p_adjusted) × log2(1 + relFE)
  ```

  (relFE = relative enrichment fold change); terms are ranked by score to select core terms, **redundant terms with kappa > 0.50 are removed**, and each module keeps at most **5** core terms. Core terms are the theme's "skeleton description".
- **step3 LLM theme naming**: the core term list is handed to the LLM, which produces the English theme name `theme_name` and `theme_description` (calling conventions in §7.1; the cache is keyed by input content hash, so re-runs do not repeat calls). Outputs:

  - `Thememiner.json`: `[{module_id, theme_name, theme_description, term_ids(GO, authoritative), kegg_pathways(anchored pathways)}]`
  - `01_term_table.csv`: details of all terms (module/description/source/category/p_value/p_adjusted/significant/rescued/genes, genes separated by `/`)
  - `03_module_themes.csv`: module-level labels (label_en/label_zh/coherent/n_core/best_p_adjusted/rationale)

### 3.4 4_Gene_annotate: Gene Functional Annotation (GeneProfiler)

Code: `agents/BioTheme_Agent/4_Gene_annotate/geneprofiler_driver.py + gene_annotation.py`.

For every gene resolved from the input gene list, a functional profile is generated by joining tables, with KEGG pathway annotations appended. Output is a **column-oriented JSON** `GeneProfiler.json`: `{Gene ID, Function, Family, Domains, Subcellular_location, Gene Ontology, KEGG pathway}`, with multi-values separated by `" | "` (KEGG entries further separated by `;`). This annotation is the annotation foundation for later semantic scoring (gene_relevance) and mechanism clue mining (§5.3).

### 3.5 5_Evidence_map: Three-Stage Gene→Theme Mapping

Code: `agents/BioTheme_Agent/5_Evidence_map/evidence_map.py`. The goal is to find a theme assignment for **every input gene** with an interpretable confidence. The three stages run in priority order and are naturally non-overlapping:

| Stage | Name | Logic |
|---|---|---|
| 1a | `Stage1_core_term` | **Deterministic direct mapping**: genes of terms in non-M00 modules from `01_term_table.csv` map directly to the term's theme (semantic_score=null, confidence uses the core-term formula, see below) |
| 1b | `Stage1_unassigned_semantic` | **M00 backfill**: DE genes appearing only in M00 terms are matched via MedCPT cosine between the gene annotation and each theme's "core term anchor text", backfilled into the most similar theme; genes without annotation text are left to Stage2 |
| 2 | `Stage2_semantic_best` | **Semantic mapping for remaining input genes**: MedCPT cosine between annotations and theme text (`weighted_sim`), taking the best theme; if the max similarity across all themes is **< 0.60 (SIM_THRESHOLD) the gene is dropped** (quality over quantity) |

**Confidence system** (mapping quality, not model scores):

- Annotation quality coefficient (multiplicative coefficient of gene_relevance, see §4.2):

  | Annotation situation | coefficient |
  |---|---|
  | Both Function+GO present (func_go) | 1.0 |
  | Function only (func_only) / GO only (go_only) | 0.9 |
  | Planteome phenotype annotation (planteome) | 0.85 |
  | Other (other) | 0.8 |
  | No annotation (empty) | 0 |

- Confidence of core-term mappings (half-saturation curve; raw is a raw count such as the number of core terms hit by that gene):

  ```
  confidence = clip(0.75 + 0.25 · raw/(raw+10) + bonus, 0.75, 1.00)
  ```

  i.e. core-term mappings have a **floor of 0.75**, asymptotically approaching 1.0 as evidence accumulates.
- **Planteome injection**: plant phenotype ontology annotations from `main/species/planteome/` participate in mapping; genes with Planteome evidence are recorded with the 0.85 coefficient.

**Outputs** (`5_Evidence_map/`):

- `final_mapping.json`: `{genes: [{Gene ID, matches: [{theme_id, confidence, rationale, mapping_source, evidence_terms, semantic_score}]}]}`
- `theme_gene_pairs.json`: per-theme `{theme_id, Gene ID(space-separated), theme_confidence, theme_confidence_mode, mean_gene_confidence, core_term_similarity, llm_relevance_score}`
- Intermediate products `stage1_core_mappings.json / stage1_mappings.json / stage2_mappings.json`

---

## 4. Stage 2 GenePrioritizer_Agent

**Responsibility**: on top of BioTheme outputs, produce **interpretable gene priorities** — first PPI network evidence (external API), then theme-evidence two-factor scoring, finally three-leg RRA aggregation.

### 4.1 1_Gene_PPI: External PPI Prediction and Feature Construction

#### 4.1.1 run_theme_ppi.py — Per-Theme All-Pair PPI Prediction

- **API**: `https://yanglab.hzau.edu.cn/test_ppi` (protein interaction prediction service; the client `client_example.py` is loaded by path as module `plant_ppi_client` via importlib). The auth key prefers environment variable `PPI_API_KEY`, then the first non-empty non-comment line of the `.api_keys` file. Supported species/versions can be queried via `GET /species` (`--ppi_species/--ppi_version`).
- **Organization**: reads theme members from `evidence_agent/theme_mappings_result.json`, takes the unique gene ID set per theme, and predicts **per theme** in all pairs (the same gene pair is computed once per theme and retained per theme in the outputs).
- **Two execution modes** (server caps proteins per request at 30):
  - Theme genes **≤ 30**: split into blocks of ≤30 genes, with `all_vs_all` within blocks + `cross` between blocks (`score_sync` synchronous scoring);
  - Theme genes **> 30**: by default submit a **single async task** (submit → poll every 3s, up to 7200s → fetch results).
- **Resumability**: `batch_checkpoint.json` is keyed by `"left block:right block"` with a sha256 **request signature** as the value (covering theme_id/genes/species/version/api_url/block_size) — stale checkpoints with mismatched signatures are invalidated automatically; each successful request is persisted immediately, so re-runs only fill gaps.
- **Retry**: at most 3 attempts per request, exponential backoff starting at 5s.
- **Theme completeness criterion**: complete only when `status=="success" ∧ n_failed_requests==0 ∧ n_requested_pairs==n_returned_pairs`.
- **Outputs**: per theme `request_metadata.json / ppi_edges.tsv / summary.json / ppi_batched_responses.json`; `--all-themes` aggregates into `evidence_agent/ppi_api/all_themes/{all_themes_summary.json, all_themes_ppi_edges.json, all_themes_ppi_edges.tsv}`. Any theme failure → exit code 2.
- The pipeline's `--skip_ppi` skips this step entirely (with many themes the API can take hours); the downstream network leg auto-degrades.

#### 4.1.2 build_ppi_features.py — Per-Gene PPI Features

- Degrees are initialized for **all genes** in the theme (including zero-degree genes); `weighted_degree = Σ partner scores`;
- `ppi_core_score = the within-theme mean-rank percentile of weighted_degree` (ties get the average rank);
- Theme-level `theme_ppi_support` is computed only for **complete** themes; global `ppi_support = max` (the complete theme with the best (ppi_core_score, theme_id));
- Unavailable genes are marked `ppi_status="unavailable"`, `ppi_support=None`; `mapping_confidence` is diagnostic only.
- Outputs: `1_Gene_PPI/ppi_gene_features.json` (schema `ppi-gene-features-v1`) + `ppi_gene_features_summary.json`. Fields: `ppi_support, ppi_best_theme_id, ppi_best_theme_name, ppi_core_score_in_best_theme, ppi_weighted_degree_in_best_theme, …` (Traceviz uses this file to backfill display fields).

### 4.2 2_Gene_evidence: Two-Factor Deterministic Scoring (deterministic-medcpt-twofactor-v3)

Code: `agents/GenePrioritizer_Agent/2_Gene_evidence/evidence_score.py` (SCORE_VERSION=`deterministic-medcpt-twofactor-v3`). **Zero LLM throughout except for optional `--reason`**, so scoring is fully reproducible.

**Deterministic MedCPT encoder** (same conventions as `2_Enrich/medcpt.py`): random seed 0 + `torch.use_deterministic_algorithms(True)`; masked-mean pooling + L2 normalization; batch 64, max_len 256; text hash → npz embedding cache (reused across runs).

**Theme anchors**: a theme's anchor text = the **standard names of its GO/KEGG terms themselves** (a `term_name_map` is built from the enrichment term files, priority highlighted>sig>nosig, first-name-wins) — **deterministic, not using LLM theme names**. If a term exists but its name cannot be found, an error is raised immediately (to prevent anchors silently disappearing).

**Three formula groups**:

```
Theme side:
  semantic            = clamp01(mean cos(theme anchor, background phenotype text))  # MedCPT cosine
  theme_relevance     = 0.70 × semantic + 0.30 × mean_mapping_confidence
  (theme_relevance is the theme weight theme_weight, written back to theme_weights in gene_rank.json)

Gene side (gene_relevance, "how relevant this gene's annotations are to the research context"):
  Each annotation view (Function/GO/…) is cosined against the background text → view_similarities
  relevance = mean(view_similarities) × annotation_coefficient    # coefficient table in §3.5

Gene × theme (theme_evidence, "how much evidence the theme mapping gives this gene"):
  theme_evidence = 0.70 × max_i(confidence_i × theme_weight_i)
                 + 0.30 × mean_i(confidence_i × theme_weight_i)

Fusion:
  final_score = 0.50 × gene_relevance + 0.50 × theme_evidence     # FUSION_WEIGHTS
  Without background text, degrades to final = theme_evidence (FUSION_WEIGHTS_NO_BG)
Sort key: (-final_score, -gene_relevance, -theme_evidence, gene_id)
```

**Optional LLM rationale** (`--reason`): generates recommendation rationale only for the Top-50 (REASON_TOP_K) genes, 10 per batch; **never participates in ranking**.

**Outputs** (`2_Gene_evidence/`):

- `gene_rank.json`: `{ranking: [{gene_id, final_score, relevance_score, theme_evidence_score, evidence_coefficient, evidence_category, view_similarities, themes:[{theme_id, theme_name, confidence, mapping_source}], top_conf_theme_id/name/confidence, …}], score_version, theme_weights, params}`
- `deterministic/{theme_scores, gene_relevance, run_manifest}.json` (deterministic audit copies)

### 4.3 3_Gene_Rank: Two-Stage RRA Ranking (scheme 3)

Code: `agents/GenePrioritizer_Agent/3_Gene_Rank/{gene_rank.py, utils.py}`.

**Stage 1 connectivity pre-ranking**: for the PPI network (`load_network` tolerantly recognizes source/target column names), degree ranking is computed on the **symmetrized adjacency**, with ties broken by **k-coreness** and then gene_id; without network data all rows are zeros (everyone tied).

**Stage 2 Robust Rank Aggregation** (Kolde RRA):

- **Three legs**: `evidence` (final_score, always participating), `network` (requires a network file ∧ at least one gene in_network), `expression` (requires at least one gene has_de in the DE table). Missing legs are **removed from aggregation directly, no imputation**.
- Each leg is converted to **average ranks** (ties get the average) giving `r_(1) ≤ … ≤ r_(m)` (m = number of participating legs);
- RRA statistic and p-value:

  ```
  ρ   = min_k BetaCDF(k, m, r_(k))        # CDF of the Beta(k, m−k+1) order statistic,
                                          # regularized incomplete Beta via Lentz continued fractions
  p   = min(ρ × m, 1)
  ```

- Sort key `(rra_p, mean_leg_rank, gene_id)`;
- `rra_best_k` records the number of order statistics driving the p-value (Traceviz hover uses it to show "which legs are really pushing this gene").

**Input resolution** (utils.py, "v2f_io"): `_locate` searches up 3 directory levels for files; display ids get friendly names via the `zs11_display_id` module (BnaC09G0239100ZS → BnaWRKY8.C09), with `gene_id_mapping.csv` as fallback.

**Outputs**: `3_Gene_Rank/stage2_final_ranking.csv` with columns including `rank, gene_id, display_id, rra_p, rra_rho, mean_leg_rank, rra_best_k, rank_evidence/network/expression, evidence_raw, network_degree, expression_raw, in_network, has_de` + `run_summary.txt`. **This is the pipeline-wide unified gene priority table.**

---

## 5. Stage 3 Mechanism_Agent

**Responsibility**: build a **directed, per-edge evidence-annotated** gene regulatory network over the top-N priority genes, and generate mechanism text strictly grounded in the network.
Code: `agents/Mechanism_Agent/mechanism_generator_rank_aware.py` (~4500 lines, `gene-regulatory-network-v2`). Design principle: **network first, zero external TF databases** — all direction judgments must come only from auditable evidence inside the pipeline; literature may only support "undirected associations" and must never establish direction.

### 5.1 Analysis Scope and Inputs

- Scope priority: `--gene_ids` > `--input_genes` CSV > **RRA top-N** (default 20); plus `--top_families` (top N families by summed family final_score, all genes of those families).
- Inputs (read-side adaptive layout): Thememiner.json, 5_Evidence_map annotations/mappings, PPI edges (optional), gene_rank.json, stage2_final_ranking.csv, background YAML, DE table (optional).
- `max_genes=300` cap; `--dry_run` only emits the batching plan (0 LLM calls).

### 5.2 Evidence Graph (Citable Evidence IDs)

For every gene / gene pair, **evidence nodes** are created, all with stable IDs, for Generator/Reviewer/Narrator and the final TSV to reference:

| ID form | Content |
|---|---|
| `EV-G-<gene>-<FIELD>` | Gene annotation field evidence (GO/Family/Domains/Subcellular/Planteome/KEGG…) |
| `EV-PPI` | PPI predicted edge (score ≥ `ppi_edge_min=0.5`) |
| `EV-THEME` | Shared-theme association (mapping confidence ≥ `shared_theme_conf_min=0.75`) |
| `EV-LIT-<gene>` | Literature summary evidence (§5.5) |
| `CLUE-nnnn` | Directional clue (§5.3) |

### 5.3 Directional Clue Mining (clue mining)

**Local regex mining** over annotation text yields four **mutually independent** directional clue classes + one non-independent class:

1. `phosphorylate` (phosphorylation modification relations)
2. `ubiquitinate` (ubiquitination degradation relations)
3. `signal` (signal transduction descriptions)
4. `regex_tf` (transcription-factor regulation: annotation hits TF family/regulatory-verb patterns)
5. `expression_sign` (**non-independent**: the target gene's expression direction in the DE table; can only consistency-check edges that already have direction, cannot independently establish direction)

Plus **regulator flags**: 6 regex flag classes (TF/kinase/ubiquitin ligase etc.), detected from Family/Domains and similar fields (the Function field is excluded to avoid false positives from narrative text). These flags enter the Generator/Reviewer prompts but **do not constitute directional evidence**.

### 5.4 Expression Direction Expansion (DE Tables)

`load_expression` supports multiple tables (repeatable `--deg_table`, labels rep1/rep2/...):

- `padj ≤ 0.05` (significance filtering is skipped automatically if the column is missing); `logfc_min=1.0` — `expr_status` degrades to weak below this |log2FC|;
- `baseMean` quartile bins give an expression level; low expression → **not usable** (excluded from direction judgment);
- Multi-table conflicts take the **conservative logFC** (sign mismatch is flagged as conflict); statuses are aggregated, not averaged.
- The Mechanism runner's default table is `input-clean-new/merged_DE_results_final_DEG.csv` (gene/combined_logFC/padj/baseMean columns); `--deg_table ""` explicitly disables it (the pipeline's `--de_table ""` forwards exactly here).

### 5.5 Literature Expansion (on by default, disabled with `--no_literature`)

`00_literature/` cache directory + LLM filtering/summarization, executed per gene:

1. **Four-source retrieval ladder**: Europe PMC → PubMed (decisive source); OpenAlex + Crossref as supplements. Merged with a dedup key; candidate pool hard cap **50** (LIT_POOL_HARD_CAP).
2. **LLM relevance filtering**: 4 boolean judgments (relevant to annotation / GO+KEGG, relevant to phenotype condition, …), 6 papers per batch (LIT_FILTER_CHUNK); **selection is recomputed locally from the boolean results**, never trusting the LLM's own chosen list; hits proceed to summarization.
3. **LLM summary**: structured `{phenotype_relevance, regulatory_findings[], summary}` → enters the graph as `EV-LIT-<gene>` evidence. **Literature may only ever support undirected associations and rationale.**
4. Cache schema `LIT_CACHE_SCHEMA=6`; when the output directory is cleared the **literature cache is retained** (avoids re-retrieval).
5. Concurrency `--lit_workers 4`; `--ncbi_api_key` raises the E-utilities rate limit from 3/s to 10/s.

### 5.6 Batching (build_batches)

- universe ≤ `batch_size(15)`: single batch;
- Large connected components: **sliding window** `step = batch_size − overlap(3)`;
- Per-payload gene-pair evidence cap `DEFAULT_PAIR_EVIDENCE_MAX=15` (`cap_pair_evidence`: **PPI-first, RRA-rank-weighted** selection, guaranteeing the top-5 RRA genes see at least 2 evidence items per pair `MIN_TOP_VISIBLE=2`).

### 5.7 Generator (LLM Generates Candidate Edges)

Schema v2 **edges-first** output: each edge `{source, target, relation(activate/repress/…enum), evidence_ids[], clue references}`.

Hard constraints (enforced twice — prompt + validator):

- **Direction may only come from independent clues** (one of phosphorylate/ubiquitinate/signal/regex_tf); no clue → only undirected associations allowed;
- activate/repress must be **direction-consistent** with `expression_sign` (inconsistency is struck down by Reviewer/enforce);
- `rra_rank` anchoring: the prompt gives each gene's RRA position, biasing high-ranked genes as regulators;
- Evidence IDs must actually exist in the payload (the validator rejects phantom IDs).

Concurrency `--generator_workers 8`.

### 5.8 Reviewer (Independent Audit)

- **Evidence-disjoint**: the Reviewer sees annotations/GO/Family/Domains/Subcellular/Planteome/KEGG, regulator flags, and full reproduction materials, but **does not reuse the Generator's reasoning**, judging each edge independently;
- Rule set R1–R5 + **R8** (enabled when DEG data exists);
- **Downgrade-only**: may downgrade directed to undirected or mark edges invalid, never strengthens in the reverse direction;
- `--no_review` can skip it (not recommended); concurrency `--reviewer_workers 8`.

### 5.9 Local Enforce (Five Hard Rules + Expression Usability)

`enforce_edges` filters programmatically; whatever the LLM says does not matter:

1. `foreign_gene`: edge endpoint not in the gene list;
2. `phantom_evidence`: cites a nonexistent evidence ID;
3. `sign_inconsistent`: activate/repress contradicts the expression sign;
4. `no_directional_clue`: claims direction without one of the four independent clue classes;
5. `R4_source_flag_missing`: source gene lacks the corresponding regulator flag;
6. `expression_unusable`: expression data unusable yet used as directional basis.

### 5.10 Assemble: Network Merging and S0–S3 Tiering

`assemble_network`:

- Multi-batch edges are **deduplicated and merged**; same-pair conflicts are arbitrated by `(n_sources, pass, n_evidence)` strength;
- Each edge's `evidence_sources` = the hit set of {clue, association, expression} (expression counts only when level=high or None); **tier = "S"+min(3, len(sources)), S0 if no source** — i.e. an S3 edge simultaneously has clue, association, and expression as three independent sources, the most trustworthy.

### 5.11 Top-N Centrality Maintenance (rank_boost)

`_ensure_top_rank_centrality`: makes the **top-3 RRA genes network hubs** (degrees strictly decreasing). If evidence edges do not suffice, programmatic **rank_boost bootstrap edges** are added: target degree = `max non-anchor degree + (k−1) + (k−i)` (double-capped by floor/prev_actual). These edges are **zero-evidence**, singled out in all downstream consumption (TSV evidence_types marked rank_boost, Traceviz draws dashed lines with prov=derived, and the display layer forbids using them for mechanistic attribution).

### 5.12 Modules and Narrator (Mechanism Text)

- **modules** = connected components of the final network (module_id + members + summary stats; the summary is **deterministically program-generated**);
- **Narrator**: hands the network (edge table + evidence) to the LLM to generate a mechanistic narrative, with **≤3 rounds of corrections_required feedback loops**: triples are extracted locally from the text (verb regexes, alias table, 120-character window alignment; passive voice / explicit hedges exempt), and **every triple in the text must be ⊆ the edge set**, otherwise it is sent back for revision;
- **Optional Pass 2 global synthesis** (`--global_synthesis`, when ≥2 modules): cross-module global narrative, with input drawn only from deterministic module summaries.

### 5.13 Output Directory

```
Mechanism_Agent/
├── 00_literature/   Per-gene literature JSON + literature_summary.json (retained across runs)
├── 00_evidence/     Evidence graph and directional clues (incl. EV-LIT-*; queryable offline)
├── 01_generator/    Generator intermediate products
├── 02_review/       Reviewer audit intermediate products
├── 03_final/        directed_network.tsv + network_summary.json + mechanism_text.md (+README)
├── 04_global/       Global narrative when --global_synthesis
├── batches/         Batching plan (also produced in dry-run)
├── errors/          Failure records
└── run_manifest.json  Run configuration + phenotype_terms (source of Traceviz phenotype anchoring)
```

`directed_network.tsv` columns: `source, target, relation, tier, evidence_types(; separated, may contain rank_boost), evidence_ids, logfc_consistency, verdict, hedged`.

---

## 6. Stage 4 Traceviz_Agent

**Responsibility**: organize all outputs of the previous three stages into a **single-file offline interactive HTML** (Gene Provenance Network), and overlay on every LLM judgment an **auditable statistical annotation layer (Plan A)**.
Code: `agents/Traceviz_Agent/{build_trace_network.py, data_loading.py, graph_builder.py, llm_explain.py, provenance.py, html_renderer.py, templates/, vendor/}`.

### 6.1 Data Loading (data_loading.py)

- **Multi-generation layout fallback**: `resolve()` walks the `_DIRS` table "new layout (mirrors main/agents) → legacy numbering → flat legacy name" and takes the first existing path (e.g. enrich: `BioTheme_Agent/2_Enrich` → `BioTheme_Agent/1_Enrich` → `enrich_agent`).
- **GO/KEGG dual indexes**: `load_term_stats` (priority version: go_sig_merged → go_nonsig → go_highlighted; kegg_sig → kegg_nonsig) for display; `load_term_stats_all` (**union version**: genes take the union, p takes the minimum, rescued takes OR, with `01_term_table`'s rescued field taking precedence) **exclusively for auditing** — priority-based overrides would drop genes from overridden files, creating false "unsupported" labels.
- **PPI partners**: `all_themes_ppi_edges.json` → top-8 partners per gene (same partner across themes takes the highest score + theme list ≤6) + a `pair_best` per-pair best-score index (max of the pair's scores across themes).
- **RRA ranking**: `stage2_final_ranking.csv` loaded with all fields (three-leg ranks/raw values/rra_best_k…); when missing, falls back to genes_order at the bottom.
- **Literature**: `00_literature/*.json` → per gene `{papers[all papers, abstract truncated to 900 chars], summary_text}`; at build time **PubMed esummary** batch-fills authors (first 3 + et al.)/journal/title (50 papers per batch, cached in `Traceviz_Agent/pubmed_cache.json`, graceful degradation on network failure); **HTML must be all-English**: CJK titles/journals are replaced with PubMed English records, or dropped entirely if no English record exists.
- **Phenotype anchoring**: Mechanism `run_manifest.json`'s `phenotype_terms`.
- **Display-name mapping** (optional): dataset-root `top20_gene_symbols.csv` / `gene_symbol_map.csv` → `{display_id, symbol, chromosome}`.
- **Mechanism network**: `03_final/directed_network.tsv` + `network_summary.json`; `rank_boost` edges are singled out by the evidence_types keyword.
- **PPI leg backfill**: when gene_rank.json was produced by a run without the PPI leg (fusion_weights without ppi_support), fields such as `ppi_support` are authoritatively backfilled from `1_Gene_PPI/ppi_gene_features.json`.
- **M→T renaming**: display-layer theme ids `M01→T01` (unified in a single pass after all joins complete).

### 6.2 Graph Construction (graph_builder.py)

**Node/edge forms** (7 node classes, uniform size `NODE_SIZE=22`):

| Node class | id form | Meaning |
|---|---|---|
| Gene | `gene:<gid>` | Gene (labeled with display_id; payload carries the RRA three-leg block / top-4 partners / literature / formula snapshot / llm_dependency) |
| Evidence score | `comp:<gid>:score` | **Merged node**: gene_relevance and theme_evidence displayed side by side (formulas/values/per-theme records/dominant-term analysis) |
| PPI degree | `comp:<gid>:ppi` | RRA network-leg connectivity + mini PPI network top-8 |
| Theme | `theme:<Txx>` | Theme (payload carries membership table / audit results) |
| GO/KEGG terms | `gokegg:<Txx>` | **Single merged node** for GO entries (Thememiner term_ids are the GO authority) + KEGG (anchored pathways + enrichment overlap) |
| Literature / Mechanism | `lit:<gid>` / `mech:<gid>` | LLM explanation card nodes (§6.4) |

**Edges**: `score_component` (gene → the two component nodes), `gene_theme` (**Score→Theme**, value = mapping confidence, line width `1.0+3.0×conf`, carrying `sup` support + `flag`), `theme_terms` (theme→gokegg), `mechanism` (**top-N gene interactions drawn on canvas**: evidence edges are red solid lines carrying relation/tier/evidence_types; rank_boost is a gray dashed line with prov=derived), `card_link` (card connectors).

**Rank-aware**: `genes_order` sorts ascending by rra_rank (consistent with Mechanism's top-N anchor set); `rank_of` gives a unified position (RRA-uncovered genes fall to the bottom of genes_order); **RRA is the sole source of ranks; final_score is display-only**.

**Partner panel** (hover PPI row top-4): partners from real mechanism-network evidence edges sorted descending by `pair_best` per-pair best score; **only the strongest kept per chromosome** (AACC polyploid dedup); falls back to genome-wide PPI top-4; scores come only from all_themes_ppi_edges, never fabricated.

**Formula snapshots embedded**: the five formulas REL/TW/EVI/FINAL/PPI are copied verbatim from the scoring code into the Score node payload and meta.formulas (forcing visualization and scoring formulas to stay identical).

### 6.3 LLM Explanations (llm_explain.py, v6 cache schema)

- **Calling conventions**: temperature 0.3, max_tokens 8192, `response_format=json_object`, GLM thinking disabled by default (Kimi/DeepSeek special cases, see §7.1); ≥1s throttling between consecutive calls; 429 honors Retry-After with exponential backoff, 6 attempts total.
- **Cache**: `llm_cache.json`, key=sha256(version+model+kind+inputs), version=6; switching models or inputs invalidates automatically; `--llm_cache_only` replays the cache without issuing calls.
- **Theme explanation**: input GO entries (≤24) + KEGG anchors + statistics → output one ≤45-word English theme gloss + ≤5 core term_ids (**hallucinated IDs filtered against the known term_id set**).
- **Gene explanation** (the first `--llm_genes` genes of genes_order, matching the default Top-N view): input = RRA three legs (p/best_k/used_for_pvalue) + annotations + best GO/KEGG + top themes + PPI partners + **all retrieved literature (with abstracts) + studied_phenotype**. Strict two-step workflow:
  1. `reported_evidence`: a collective report of what the literature reports (focused on associations with the studied phenotype, per-paper `[n]` citations; with no relevant literature, output the prescribed sentence "No directly relevant published evidence was retrieved…");
  2. `mechanism_inference`: **may only use** (a) annotation information (b) literature already summarized in the previous step — no citing other papers, no fabrication.
- **The literature list is taken verbatim from retrieval data** (the model never transcribes bibliographic entries, eliminating hallucinated entries at the root); `[n]` citations beyond the numbering domain 1..N in either text are removed;
- **References filtering** (2026-10 display rule): the HTML keeps only literature **actually cited** in the two explanations — composite markers `[12,14]`/ranges `[1-3]` are both parsed and expanded, the union of the two segments is renumbered 1..K with in-text markers remapped accordingly; **the cache stores the full list** (reusable), while the payload uses the filtered display copy.

### 6.4 Card Nodes (attach_card_nodes)

For genes with LLM explanations (non-empty payload.llm), two cards are attached: `lit:<gid>` (gray square; hover shows Reported evidence + citations) and `mech:<gid>` (red triangle; shows the content below "Top-confidence theme" on the gene card), with link directions `mech→gene`, `mech→lit`, `lit→gene` (card_link, prov=llm). Card payloads carry only gene_id/display_id and look up the gene node at render time (keeping HTML size down). With `--no-llm` or a cache miss there are no cards.

### 6.5 Plan A: Auditable LLM Annotation Layer (provenance.py)

Every node/edge carries a `prov` category (`llm / hybrid / statistical / derived`); core mechanisms:

- **COMPONENT_TAINT** (the "LLM content" coefficient of each final_score component): `gene_relevance 0.5` (the annotation portion goes through LLM semantic mapping), `theme_evidence 1.0` (the theme naming/mapping chain is fully LLM), `ppi_support 0.0` (pure API prediction);

  ```
  llm_dependency = Σ(w_i · s_i · taint_i) / Σ(w_i · s_i)    # w=fusion weights, s=component scores
  ```

  Written into gene nodes (top-level `dep` field for front-end visual encoding) and meta.audit (mean/median/p90/top30). Warning threshold `DEPENDENCY_WARN=0.60`.
- **gene→theme support audit** (`evaluate_support`): for each (gene, theme) mapping assertion, checks whether the gene appears in the **enrichment statistics gene list** of that theme's terms (alias normalization: uppercase + stripping `.\d+` isoform suffixes + alias table):

  | level | Verdict |
  |---|---|
  | corroborated | hits ≥1 **significant** term (p_adj < SIG_ALPHA=0.05) |
  | weak | only hits non-significant/rescued terms |
  | unsupported | terms have statistics but the gene is in no gene list |
  | unknown | term lacks statistics (cannot be checked) |

  **Flag condition = unsupported ∧ confidence ≥ FLAG_CONFIDENCE(0.70)** — flags only mappings the LLM is highly confident about yet with no evidence found.
- **Theme-level audit** (`audit_theme` + five `theme_flags` classes): `rescue-heavy` (rescued share >50%), `no-significant-term`, `confidence-similarity-gap` (conf≥0.7 while sim<0.3), `incoherent-but-confident`, `terms-missing-from-enrichment`. Audit results backfill theme node payload.audit, with summaries in meta.audit (diffable / CI-ready without a browser).
- Aggregate warning ratios: `UNSUPPORTED_WARN_RATIO=0.30`, `RESCUED_WARN_RATIO=0.50`.

### 6.6 Self-Checks (verify_bundle, ①–⑯)

Structural validation before rendering; any failure raises and aborts: ① gene node count == ranking row count; ② component nodes == 2× gene count; ③ theme count; ④ gene_theme edge count == final_mapping pair count; ⑤ per-theme GO entry count == term_ids; ⑥ GO term statistics fields complete; ⑦ KEGG anchors == kegg_pathways; ⑧ gokegg node count == theme count; ⑨ required fields of each payload type; ⑩ M→T renaming consistency; ⑪ mechanism-edge/rank_boost count checks + **RRA genes_order consistency**; ⑫–⑯ provenance audit sections (support distribution / flag counts / dependency stats / theme flags / threshold snapshot). Build metadata and audit summaries are written to `build_meta.json`.

### 6.7 Self-Contained HTML Rendering (html_renderer.py + templates/trace_network.html.j2)

- Before rendering, `_strip_lit_payloads`: strips literature abstracts/raw payloads from the data islands (abstracts are LLM input only and never enter the HTML to prevent size bloat);
- `esc_json` escapes `< > &` and U+2028/2029, preventing `</script` escapes;
- **ECharts 5.5.1 fully inlined**: vendor cache preferred (`--refresh_echarts` forces an update); on missing, downloads via a 3-CDN fallback chain, validating `ECHARTS_MIN_BYTES=100000` against truncated files; **it would rather fail than produce HTML referencing a CDN** — the artifact opens offline by double-clicking via `file://` (typically 1~10 MB).

**Outputs**: `Traceviz_Agent/{trace_network.html, llm_cache.json, build_meta.json}`.

---

## 7. Shared Infrastructure

### 7.1 LLM Configuration and Calling Conventions

- **Single configuration source** `main/.env`: `GLM_BASE_URL / GLM_API_KEY / GLM_MODEL_NAME` (legacy keys `BASE_URL / API_KEY / MODEL` as fallback), `GLM_THINKING` controls chain-of-thought; priority CLI args > real environment variables > .env.
- Unified calling pattern (same conventions in Mechanism `call_json_llm` / Thememiner step3 / Traceviz `call_glm`):
  - `response_format=json_object`, JSON fences/prose wrappers stripped automatically (brace-depth balancing parser as fallback);
  - temperature: 0 for structured JSON generation (Mechanism), 0.3 for explanatory text (Traceviz);
  - **thinking disabled by default** (so JSON lands directly in content; GLM/Kimi/DeepSeek each have special cases: Kimi needs temperature=0.6 to disable reasoning, DeepSeek's thinking is a top-level parameter);
  - Retry with 429 awareness (honoring Retry-After) + validator-driven retries (Mechanism 8, Traceviz 6);
  - Call-interval throttling (Traceviz ≥1s).
- **Per-stage LLM boundaries**: LLMs only do "non-computable things" (naming, summarizing, explaining, audit judgments) and **never enter the scoring or ranking path**; GenePrioritizer is zero-LLM by default.

### 7.2 MedCPT Sentence Vector Encoder

`BioTheme_Agent/2_Enrich/medcpt.py`: a **deterministic wrapper** around the BioTerm library's MedCPT model (seed 0, deterministic algorithms, masked-mean + L2, batch 64, max_len 256), with text-hash npz caching. Shared by 2_Enrich (KEGG semantic gate), 5_Evidence_map (semantic mapping), and 2_Gene_evidence (background/anchor/annotation encoding); embedding caches are also centralized in `main/species/{evidence_embedding_cache, gene_rank_embedding_cache}`.

### 7.3 GO Semantic Similarity (gosim)

`BioTheme_Agent/2_Enrich/gosim/{wang.py, ic.py}`: **Wang graph semantic similarity** (edge-weight propagation over the term-DAG, S-value aggregation; actually used by the pipeline), cached in `main/species/wang_sv_cache/`. Used by the rescue v5 semantic gate (≥0.70). `ic.py` additionally implements four IC-type similarities (Resnik/Lin/Rel/Jiang), **exported but unused by the pipeline**. Full formulas in `SUPPLEMENT_FACTS.md` §1.

### 7.4 Species and Reference Data (main/species/)

| Directory/File | Contents |
|---|---|
| `species_reference_genomes.csv` | Species ↔ reference genome token (used by `genome_resolver.py` to resolve input genes; NCBI aggregate record token=`NCBI`) |
| `gokegg/` | Local GO/KEGG membership tables |
| `obo_cache/` | GO ontology OBO cache (for true-path) |
| `planteome/` | Planteome plant phenotype ontology annotations (injected into evidence mapping) |
| `gene-info/`, `id_xref/` | Gene information and ID cross-references |
| `evidence_embedding_cache/`, `gene_rank_embedding_cache/`, `wang_sv_cache/` | Semantic computation caches (reused across datasets) |
| `crop_species_mapping.tsv`, `species_genome_tokens.csv`, etc. | Species mapping auxiliary tables |

### 7.5 utils

`main/utils/utils.py` (generic IO/logging) and `main/utils/genome_resolver.py` (resolves/normalizes input gene IDs against species reference genomes).

---

## 8. Output Directory Overview

Structure of `<output_name>/` after one fully successful run:

```
<output_name>/
├── pipeline.log                      # Real-time per-stage log (tee)
├── timing_summary.json / .md         # stage + step two-level timings
├── BioTheme_Agent/
│   ├── 1_Detect_extract/input_profile.json
│   ├── 2_Enrich/gokegg/*.json + rescue_filter/go_sig_merged.json
│   ├── 3_Themebuild/{Thememiner.json, 01_term_table.csv, 03_module_themes.csv, …}
│   ├── 4_Gene_annotate/GeneProfiler.json
│   └── 5_Evidence_map/{final_mapping.json, theme_gene_pairs.json, stage*.json}
├── GenePrioritizer_Agent/
│   ├── 1_Gene_PPI/…(per theme) + all_themes/ + ppi_gene_features{,_summary}.json
│   ├── 2_Gene_evidence/{gene_rank.json, deterministic/*.json}
│   └── 3_Gene_Rank/{stage2_final_ranking.csv, run_summary.txt}
├── Mechanism_Agent/
│   ├── 00_literature/ 00_evidence/ 01_generator/ 02_review/ batches/ errors/
│   ├── 03_final/{directed_network.tsv, network_summary.json, mechanism_text.md}
│   ├── 04_global/ (optional)
│   └── run_manifest.json (incl. phenotype_terms)
└── Traceviz_Agent/
    ├── trace_network.html            # Self-contained offline provenance network
    ├── llm_cache.json                # LLM explanation cache (content-hashed, incremental)
    ├── build_meta.json               # Build metadata + provenance audit sections
    └── pubmed_cache.json             # Literature author/journal backfill cache
```

Key "hand-off files" (upstream→downstream contracts):

| File | Producer → Consumer |
|---|---|
| `1_Detect_extract/input_profile.json` (+ `<stem>.parsed/{genes,de_table,expression_table}.csv`) | BioTheme(1) → BioTheme(2–5) / GenePrioritizer(3) / Mechanism |
| `Thememiner.json` / `01_term_table.csv` | BioTheme → GenePrioritizer/Mechanism/Traceviz |
| `final_mapping.json` / `theme_gene_pairs.json` | BioTheme → GenePrioritizer (anchors/confidences) / Traceviz (provenance) |
| `all_themes_ppi_edges.json` / `ppi_gene_features.json` | GenePrioritizer(1) → Mechanism (EV-PPI) / Traceviz |
| `gene_rank.json` | GenePrioritizer(2) → Mechanism/Traceviz (score decomposition) |
| `stage2_final_ranking.csv` | GenePrioritizer(3) → Mechanism (top-N anchors) / Traceviz (ranks) |
| `directed_network.tsv` + `network_summary.json` | Mechanism → Traceviz (mechanism edges on canvas) |
| `00_literature/*.json` + `run_manifest.json(phenotype_terms)` | Mechanism → Traceviz (explanation grounding / phenotype anchoring) |

---

## 9. Summary of Design Points

1. **Determinism first**: the ranking chain (enrichment statistics → mapping confidence → two-factor scoring → RRA) is fully reproducible with zero LLM; MedCPT uses a fixed seed + embedding caches. LLMs appear only in "non-computable" steps such as naming, explanation, and audit, all with content-hashed caches.
2. **Evidence tiering and honest labeling**: rescued terms keep `significant:false`; mechanism edges are tiered S0–S3 by source count; rank_boost bootstrap edges are singled out throughout, explicitly labeled "zero evidence, topology maintenance only"; literature may prove association but never direction.
3. **Multi-layer defenses against LLM hallucination**: Generator's ID validator → evidence-disjoint Reviewer (downgrade-only) → local enforce hard rules → Narrator triple ⊆ edge-set check → Traceviz's citation-number-domain cleanup + term_id whitelist + Plan A support audit.
4. **Auditability**: every LLM judgment is traceable to statistics (`sup`/`flag`/`llm_dependency`/`theme_flags`); audit summaries are standalone JSON, diffable and CI-ready.
5. **Engineering usability**: resumable runs (checkpoint signatures, adopt/publish, versioned cache schemas), fail-fast (non-zero exit codes), two-level timing statistics, offline self-contained artifacts.
