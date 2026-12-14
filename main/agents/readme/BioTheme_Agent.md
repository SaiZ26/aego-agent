# BioTheme_Agent — Input Parsing, Enrichment Analysis, Theme Construction, Gene Annotation, and Evidence Mapping

> Source location: `main/agents/BioTheme_Agent/`, with five step subdirectories:
> `1_Detect_extract/` (input table detection & split extraction),
> `2_Enrich/` (GO/KEGG enrichment + rescue), `3_Themebuild/` (kappa clustering → core terms → LLM naming),
> `4_Gene_annotate/` (gene functional annotation), `5_Evidence_map/` (three-stage gene-theme evidence mapping)
> Entry script: `run_BioTheme_Agent.py`

## 1. Overall Responsibility

**A five-stage automated analysis agent: "raw input gene table → clean gene list & derived tables → biological functional themes → gene-theme evidence mapping"**:

- **`1_Detect_extract/`**: sits at the front of BioTheme and solves the "input CSVs come in many formats" problem — detects `gene_only` / `de` (with logFC) / `expression` (no logFC, with expression columns), splits out `genes.csv` (+ `de_table.csv` or `expression_table.csv`) and caches them in `<stem>.parsed/` next to the input file, publishing `input_profile.json` under `<output_name>/BioTheme_Agent/1_Detect_extract/`. Fast path makes zero LLM calls; multi-column numeric tables use fused code-detection + optional LLM judgment.
- **`2_Enrich/`**: runs GO and KEGG over-representation analysis (ORA; local hypergeometric or the g:Profiler online backend) on the extracted gene
  list, unifies result formats, and splits them into significant/non-significant sets; then the **v5 two-step cascade rescue**
  (semantic gating + kappa gene gating) recovers terms that are "statistically non-significant but semantically close to significant terms
  and supported by gene overlap". All computation is deterministic; no LLM calls.
- **`3_Themebuild/`**: runs the three-step pipeline of **kappa clustering → in-module core term deduplication → LLM theme naming**
  over the merged significant+rescued GO/KEGG term table from step 2, ultimately producing
  `Thememiner.json` (the theme list, with `module_id/theme_name/term_ids/kegg_pathways`) for downstream agents to consume.
- **`4_Gene_annotate/`**: purely local table operations; after ID resolution via `ReferenceGenomeResolver`, input genes are left-joined
  with the species gene-info annotation table, producing the unified functional annotation table `GeneProfiler.json` (+ an ID conversion map).
- **`5_Evidence_map/`**: in three stages (deterministic term direct mapping → M00 semantic backfill → full semantic mapping), input genes are
  mapped onto the themes from step 3, producing `final_mapping.json` / `theme_mappings_result.json` /
  `theme_gene_pairs.json` for GenePrioritizer scoring and Mechanism network building.

Design goal: **all terms are retained, none discarded** (terms not participating in clustering go into `M00_unassigned`); when clustering yields
no valid modules, the `_NO_THEMES` sentinel is written, and `run_thememiner` skips step2/3 after detecting it (note: the scheduling layer
run_pipeline/runners **does not detect** the sentinel — the code comment claiming "run_pipeline detects it and skips subsequent stages" is
an unimplemented aspiration; the actual effect is no `Thememiner.json` output, and downstream theme-dependent stages then fail or skip
for lack of input).

## 2. Inputs and Invocation

### 2.1 Entry Script Mechanics (`run_BioTheme_Agent.py`)

- Loads the five step modules by absolute dotted path with `importlib.import_module`
  (`agents.BioTheme_Agent.1_Detect_extract.input_profiler`, `...2_Enrich.enrich_driver`, `...3_Themebuild.thememiner_driver`,
  `...4_Gene_annotate.geneprofiler_driver`, `...5_Evidence_map.evidence_map` — directories starting with digits cannot be imported normally);
  injects `main/` and `main/utils/` into `sys.path` (for `from genome_resolver import ...` compatibility).
- `run_biotheme_agent(config)` executes step 1 (`step1_detect_extract`) to detect/split `--input_genes` and route the extracted `genes.csv` into steps 2–5 (or stops early when `--parse_only` is passed), printing
  `[timing] BioTheme_Agent/<step> <seconds>` per stage for pipeline aggregation, and returns a merged dict of the five stage results;
  `1_Detect_extract` calls `input_profiler.run_input_parse` (and copies `input_profile.json` to `<output_name>/BioTheme_Agent/1_Detect_extract/input_profile.json`),
  `2_Enrich`/`3_Themebuild` call the drivers' `run_enrich`/`run_thememiner`,
  `4_Gene_annotate` calls `run_geneprofiler`,
  and `5_Evidence_map` drives `evidence_map.main()` via `sys.argv` (its argparse rewrites module-level globals).
- **Legacy/new directory layout compatibility**: the analysis code in steps 2–5 hard-codes the legacy directory names; at runtime `_adopt_legacy_layout`
  (ascending by path depth) moves new-layout results (and pre-migration `BioTheme_Agent/{1_Enrich..4_Evidence_map}` aliases) back to legacy names (`enrich_agent/`, `thememiner_agent/`, `geneprofiler_agent/`,
  `evidence_agent/`) for cache resumption and step chaining; at the end, `_publish_agent_layout` (descending by path depth, with the nested
  `ppi_api` moved out first) publishes everything back to the new layout (`2_Enrich`..`5_Evidence_map`); `evidence_agent/ppi_api` maps to `GenePrioritizer_Agent/1_Gene_PPI`
  (for relocation only).
- LLM credentials are read from `main/.env` (preferring `GLM_BASE_URL/GLM_API_KEY/GLM_MODEL_NAME`; the driver layer additionally falls back to the
  unprefixed legacy names `BASE_URL/API_KEY/MODEL`), overridable with `--api_url/--api_key/--model` (and `--llm_model` for step 1); there are three
  call sites — step 1 multi-column numeric table judgment (fast path makes zero LLM calls; disabled with `--no_input_llm`/`--no_llm`; degrades to code rules on failure), step 3 theme naming (without a key, only the prompt is written and naming is skipped), and step 5 evidence mapping's `context`
  theme confidence mode (without a key, degrades to core-term similarity only; see step 5).

Standalone Step-1 examples:

```bash
python run_BioTheme_Agent.py --input_genes case/data/erfVII_vs_WT_Hypo/erfVII_vs_WT_Hypo.csv --parse_only
python run_BioTheme_Agent.py --input_genes a.csv --parse_only --no_llm --force
python run_BioTheme_Agent.py --input_genes a.csv --parse_only --logfc_col 'xxx_FC'
python run_BioTheme_Agent.py --input_genes a.csv --parse_only --input_type expression --expr_cols 'TPM,FPKM'
```

### 2.2 Key Default Parameters

| Parameter | Default |
|---|---|
| `--input_genes` | `input-clean-new/DEG__M_N_intersection_genes.csv` (single-column gene list, DE table with logFC, or expression table. Step 1 `1_Detect_extract` detects the schema and writes a clean single-column `genes.csv` for steps 2–5) |
| `1_Detect_extract` options | `--out_dir` (default `<input dir>/<stem>.parsed/`), `--input_type` (`auto`/`gene_only`/`de`/`expression`), `--gene_col`/`--logfc_col`/`--padj_col`/`--expr_cols` (manual column overrides), `--no_input_llm` / `--no_llm` (disable step-1 LLM judgment), `--llm_model` (override step-1 model), `--force_inputparse` / `--force` (ignore parse cache), `--parse_only` (stop after step 1) |
| `--species / --species_id / --genome_token` | `bnapus` / `3708` / `ZS11.v0` |
| `--medcpt` | `main/embedding_model/medcpt` |
| `--use_local_go_db / --use_local_kegg_db` | `true` / None (follows the GO switch when None) |
| `--significance_threshold_method / --pval_threshold` | `fdr` / `0.05` |
| rescue family | `rescue_min_positive/negative=8`, `null_permutations=200`, `rescue_random_seed=0`, `rescue_q_threshold=0.05`, `go_rescue_p_adjusted_min/max=0.05/0.25`, `go_rescue_mica_ic_percentile=0.75`, `go_rescue_min_lin_similarity=0.70`, `go_rescue_min_shared_deg=3`, `go_rescue_overlap_q_threshold=0.05`, `go_rescue_min_candidate_coverage=0.50`. **v4 legacy note**: only `go_rescue_min_lin_similarity` (semantic gating threshold 0.70; the parameter name is a v4 Lin-method leftover — the gosim package fully ports the IC-based Resnik/Lin/Rel/Jiang methods, but v5 actually uses Wang) and `go_rescue_min_shared_deg`(3) participate in the v5 computation; the remaining parameters (including coverage) have no effect and only enter the cache signature |
| `3_Themebuild` step1 clustering | `resolution=1.0`, `kappa_edge=0.30`, `q_split_threshold=0.35`, `min_intersection=3`, `max_term_size=2000` |
| `3_Themebuild` step2 core terms | `kappa_redundant=0.50`, `n_core_max=5` |
| `3_Themebuild` step3 batching | `--llm_batch_min_modules/--llm_batch_size/--llm_batch_workers/--llm_dedup_max_rounds` default to None (agent built-ins: batching only when modules > 20, batch size 16, 3 workers, up to 3 dedup rounds) |
| `4_Gene_annotate` annotation directories | `--gokegg_dir/--gene_info_dir/--id_xref_dir/--species_ref_csv` default to the corresponding subdirectories under `main/species/` |
| `5_Evidence_map` | `--sim_threshold`/`--theme_text_mode`/`--theme_conf_mode`/`--context_weight`/`--encoder` default to None (agent built-ins: `0.60`/`anchors`/`mean`/`0.7`/`auto`); when `--experiment_context` is given and the mode is not explicitly specified, `theme_conf_mode` automatically switches to `context`; `--skip_planteome` is off. Note that `--context_weight` is only written into output metadata and does not participate in computation (see step 5) |

## 3. Step-by-Step Analysis

### Step 1: Input Table Detection and Split Extraction (`1_Detect_extract/input_profiler.py`)

**Detection flow (fast path first)**:

```
Read file (utf-8-sig / gbk fallback, sniff comma/tab, header detection)
│
├─ Single column ─────────────► gene_only (resolution=single_column, zero LLM)
│
├─ Multi-column but no logFC / expression ─► gene_only (resolution=no_signal, zero LLM)
│                            gene column identified by header gene/gene_id/id/locus, first column if no match
│
└─ Multi-column with numeric signal ───────► detect_by_code (column profiling + role identification)
                            → judge_by_llm (header + profile + first 5 rows → strict JSON)
                            → fuse (manual override > LLM[must pass code validation] > code)
                            → extract
```

- **Fusion rules**: every column name proposed by the LLM must pass code validation (column exists + numeric parse rate ≥ 0.8); invalid fields fall back to the code result; the final `input_type` is derived from the fused column roles (has logFC → `de`; no logFC but expression columns → `expression`; otherwise `gene_only`). `resolution` records one of: `manual / single_column / no_signal / agree / llm_override / code_only` (the last applies when the LLM fails/times out/is disabled, without blocking the pipeline).
- **LLM & privacy**: credentials from `GLM_BASE_URL / GLM_API_KEY / GLM_MODEL_NAME` (`main/.env`, env vars, or CLI overrides); `temperature=0`, `response_format=json_object`, thinking disabled; sends file name, row count, header, per-column profiles (cells truncated to 40 chars), first 5 sample rows, and code candidate result. Timeout 120s × 2 attempts; failures degrade to code rules.
- **Outputs** (cached in `<input dir>/<stem>.parsed/`; cache key = source sha256 + rule version + LLM model + manual overrides; `--force`/`--force_inputparse` forces recomputation):
  - `genes.csv` (always): single `gene` column, deduplicated preserving order → fed into BioTheme steps 2–5;
  - `de_table.csv` (`de`): `gene, logFC, padj?, baseMean?` + remaining statistical columns → GenePrioritizer expression leg & Mechanism direction calls;
  - `expression_table.csv` (`expression`): `gene, expression, <remaining columns>` → **only** GenePrioritizer expression leg (`3_Gene_Rank/utils.py` and `v2f_io.py::_fallback_logfc` fall back to `expression`; Mechanism does not consume it);
  - `input_profile.json` (always): source sha256/size/mtime, rule version, LLM model, three-way results, counts, output paths. A copy is published to `<output_name>/BioTheme_Agent/1_Detect_extract/input_profile.json` for downstream runner auto-discovery.

### Shared Helper: Gene Resolution (`main/utils/genome_resolver.py`)

- `read_genes`: reads the CSV (`utf-8-sig`) taking the first non-empty value of each row.
- `resolve_genes`: matches `main/species/species_reference_genomes.csv` exactly by `(species_id, genome_token)` to
  select the reference genome and locate the corresponding gokegg annotation wide table. Non-NCBI tokens use the per-subgenome file directly
  with isoform normalization; when token=`NCBI`, `GeneIdResolver` converts gene IDs from any namespace to NCBI gene_id via the
  cross-reference tables in `main/species/id_xref/`.

### Step 2a: Primary Enrichment (`2_Enrich/enrich_driver.py` → `enrich.py::Enrich`)

**Two-level cache**: the primary enrichment signature (sorted gene list + species + annotation file fingerprints + method sha256) reads the cached JSON directly on a hit;
the rescue signature additionally includes the GO obo / gene_go / medcpt resource fingerprints and all rescue thresholds.

**Annotation preparation**: `gokegg_adapter.py` explodes the gokegg wide table (dual-schema auto-detection) into two long tables, gene_go and kegg,
cached in `main/species/gokegg/cache/` (the cache_key includes both species_id and genome_token to prevent cross-species/cross-version conflicts).

**GO enrichment core algorithm** (`main/go_enrich/local_go_enrich.py` → `enrich_core.py`):

1. The GO DAG comes from `main/go_graph/go_graph.pkl` (or rebuilt from `go-basic.obo`, using only is_a+part_of edges);
2. **True-path-rule propagation**: each gene's annotations are propagated up the ontology to all ancestor terms;
3. **Cumulative hypergeometric test** `hypergeom.sf(k-1, N, n, K)` (k=0 not emitted), with
   `enrichment_ratio = k/(K·n/N)` computed alongside;
4. **Multiple-testing correction**: `fdr`(BH) / `bonferroni` / `g_SCS` (g:Profiler 2023 algorithm: analytic binary-search threshold, or
   the empirical method with 2000 random simulations);
5. **Two-stage driver term filtering (highlight)** (g:Profiler 2023 algorithm): stage 1 groups significant terms into connected components by
   ontology parent-child relations; stage 2 greedily searches within each component in ascending p order — recomputing the hypergeometric p after
   excluding already-seen genes; if still ≤ α the term is marked a driver
   (the first term in each component is unconditionally marked a driver, guaranteeing at least one driver per component).

**KEGG enrichment** (`main/go_enrich/local_kegg_enrich.py`): no ontology → no propagation, no highlight, same engine; the KEGG backend is decided
explicitly by `use_local_kegg_db` (in online mode both GO and KEGG go through g:Profiler online); before output, `kegg_names.py`
calls KEGG REST (`rest.kegg.jp/get/`, batches of ≤10 ids, persistent cache) to resolve ko ids into pathway names (controlled by the
`fetch_kegg_names` switch, falling back to ids on failure).

**Local backend `source` labeling convention**: local GO results are labeled `BP/MF/CC` per term namespace
(consistent with g:Profiler's convention, rather than a uniform "GO"; empty namespaces fall back to "GO"), so downstream kappa clustering/theme
building behaves identically in local and online modes. Online fallback: `gproflier.py` POSTs the g:Profiler API (enabled when `use_local_*=false`).

**Result unification**: `Enrich.get_enrich_res()` unifies results into a gProfiler-style dictionary, split into five groups:
`go_high` (highlighted), `go_sig`, `go_nosig`, `kegg_sig`, `kegg_nosig`, and computes the enrichment coverage rate
(genes covered by significant terms / input gene count). **The MedCPT encoder** is a shared lazy instance (`_encoder()`, batch 64,
no max_length truncation, reused across the whole agent; rescue reuses the loaded model; it has its own GO/KEGG name precomputed caches
`go_term_names.npz / kegg_pathway_names.npz / go_term_name_def.npz`, sharing the
`main/species/evidence_embedding_cache/` directory with step 5).

**Outputs** (`<output_name>/BioTheme_Agent/2_Enrich/gokegg/`): `enrich_rate.csv`,
`go_highlighted_terms.json`, `go_sig_terms.json`, `go_nonsig_terms.json`, `kegg_sig_terms.json`,
`kegg_nonsig_terms.json`, `enrichment_cache_manifest.json`.

### Step 2b: Quantitative Rescue (`filter_and_merge_terms` → `rescue.py`, v5 two-step cascade)

Locked design thresholds (module constants): `GO_SIM_CUT=0.70` (clusterProfiler simplify() redundancy threshold),
`KEGG_COS_CUT=0.844` (p95 of a random background over 162 plant pathways), `KAPPA_CUT=0.35` (DAVID default), `MIN_HITS=3`,
`MIN_SHARED=3`.

- **Candidate pool**: non-significant terms with `intersection_size ≥ 3`; **anchor set** = significant terms.
- **GO semantic gating**: grouped by BP/MF/CC namespace, the **Wang semantic similarity** matrix between candidate × significant terms
  (`gosim/wang.py`, a Python port of GOSemSim's Wang method: edge weights `is_a=0.8, part_of=0.6, other=0.7`
  (for other edges such as regulates), SV propagated with decay along the DAG; SV has in-process + disk caches in
  `main/species/wang_sv_cache/`). Significant terms with similarity ≥ 0.70 enter that candidate's AnchorSet.
- **KEGG semantic gating**: MedCPT text encoding (`"{name}. {description}"`, lexicon default
  `main/go_graph/kegg-filter/kegg_ath.csv` — **the Arabidopsis lexicon is reused for all species**; watch coverage when switching species)
  → cosine similarity ≥ 0.844.
- **Gene gating**: the DAVID kappa statistic is computed on the **DEG list** (not the whole genome) from 2×2 contingency tables `κ=(Po-Pe)/(1-Pe)`;
  only pairs sharing ≥3 genes are counted, taking the anchor with the largest κ, requiring `κ > 0.35`.
- **Rescue does not flip significance**: passing terms keep `significant: False`, gaining `rescued: True` and nested rescue evidence
  (anchor/semantic_similarity/kappa/n_shared_with_anchor/n_new_genes/overlap_ratio etc.; ties on the kappa-max
  anchor are broken by higher semantic similarity); tiered rejection reasons go into `candidate_statistics`, and the funnel
  `{pool, semantic, kappa}` goes into `summary`.
- **OBO parsing disk cache (`gosim/obo_cache.py`)**: the three parse products of `go-basic.obo` (networkx DAG /
  GOMetadata maps / gosim Ontology) are OBO-only and dataset-independent; keyed by OBO sha256, they are pickled to
  `main/species/obo_cache/<name>_<sha16>.pkl`; on a hit they are loaded without re-parsing; the cache directory is located by walking up
  parent directories looking for `main/` (a directory containing both species/ and go_graph/); when corrupted (placeholder/poisoned entries, EOFError)
  or when old pickles reference module paths moved after a directory reorganization (ImportError/AttributeError), they are automatically rebuilt and
  overwritten with the current module paths (self-healing); a failed write does not affect the run. The default OBO/KEGG lexicon paths inside rescue are
  also resolved relative to `main/`.

**Outputs** (`2_Enrich/rescue_filter/`): `go_rescue_analysis.json`, `kegg_rescue_analysis.json`,
`go_sig_nonsig.json`, `kegg_sig_nonsig.json`, and the **key hand-off files `go_sig_merged.json` /
`kegg_sig_merged.json`** (= all significant + rescued merged and deduplicated by `native`).

### Step 3 Orchestration (`3_Themebuild/thememiner_driver.py::run_thememiner`)

By default reads `rescue_filter/{go,kegg}_sig_merged.json` directly (overridable with `--go_terms/--kegg_terms`); when both are empty →
returns `skipped_reason="no_terms"`. When the run signature (full go/kegg terms + input gene fingerprint + effective_config) matches an
existing `Thememiner.json`, the cache hits and it returns immediately. It calls step1 in sequence → checks the `_NO_THEMES` sentinel
(written by step1 when terms < 2 or no valid module after clustering; subsequent steps are skipped) → step2 → step3, finally writing the manifest atomically.

### Step 1 — kappa clustering (`step1_kappa_clustering.py`)

- **Inputs**: `go_sig_merged.json` + `kegg_sig_merged.json` (all significant and rescued terms participate).
- **`load_terms`**: flattens rescue fields into a unified table (term_id/description/source [BP/MF/CC/KEGG]/category/
  term_size/n_gene/p_value/p_adjusted/significant/rescued/genes); **deterministic tie-breaking** — sorted by
  `(p_adjusted, term_id)` with mergesort before deduplication (the row order of upstream enrich output is affected by set/dict iteration order;
  unstable sorting would carry arbitrary order into the kappa matrix column order, and Louvain(fixed seed) is sensitive to node order, which would make
  the module partition non-reproducible).
- **QC filtering** (exempted, not discarded): terms with `n_gene < 3` or `term_size > 2000` do not participate in clustering and are uniformly
  assigned to `M00_unassigned` after clustering (with `exclusion_reason`).
- **kappa matrix** (fully vectorized): the background N = the **gene union** of all retained terms (the "studied gene pool" — note this is
  **intentionally different** from the rescue domain in stage 1b where `N=|DEG input list|`: rescue tests "whether two terms are co-enriched in this
  differential gene set", while clustering measures "terms' co-membership patterns in the studied gene pool"; the two conventions are not interchangeable);
  the term×gene 0/1 matrix multiplication yields contingency tables → κ;
  diagonal set to 1, symmetrized to remove floating-point error.
- **Graph building**: edges at `kappa ≥ 0.30` (Metascape convention); isolated terms whose max κ < 0.30 go to M00.
- **Community detection**: `networkx` (≥2.8 has built-in `nx.community.louvain_communities`, no python-louvain package needed)
  Louvain (`resolution=1.0`, seed=0); a stability scan over `RESOLUTION_SCAN=[0.6,0.8,1.0,1.2,1.5,2.0]` is also performed.
- **Recursive splitting**: attempted only for modules with term count ≥ `MIN_SPLIT_SIZE(6)`; Louvain is re-run on each community subgraph, and the split
  is accepted and recursed if the subgraph modularity `Q_sub ≥ 0.35` with ≥2 sub-clusters of size ≥3 (depth ≤3); split fragments (<3 terms) are not
  discarded but merged into the nearest cluster by average kappa.
- **Small-cluster rule**: after Louvain/splitting, clusters with size < `MIN_MODULE_SIZE(3)` are relabeled `M00_unassigned` as a whole
  (this determines the final module count and the size of M00).
- **Defense**: if clustering yields no valid module (all pairwise kappas below the edge threshold) → the `_NO_THEMES` sentinel is written,
  and `run_thememiner` skips step2/3 after detecting it (returning `skipped_reason="no_themes"`; the scheduling layer does not detect the sentinel;
  subsequent stages depending on `Thememiner.json` fail or skip for lack of input).
- **Module naming**: modules are numbered `M01, M02, ...` in ascending order of each module's most significant `p_adjusted`.
- **Outputs** (`3_Themebuild/`): `01_term_table.csv` (all terms + module assignment + exemption reason),
  `01_module_summary.csv`, `01_kappa_matrix.csv.gz` (**reused by step2**), `01_not_clustered_terms.csv`,
  `01_resolution_scan.csv`, `01_split_log.csv`, `01_kappa_heatmap.png`.

### Step 2 — In-Module Core Term Deduplication (`step2_core_terms.py`, scheme 2A greedy maximum independent set)

- **Inputs**: step1's `01_term_table.csv` + `01_kappa_matrix.csv.gz` (matrix reused; similarities not recomputed).
- **Composite score** `score = -log10(padj) × log2(1 + rel_fold_enrichment)`, where
  `rel_fold_enrichment = (n_gene/term_size) / median(n_gene/term_size)` (`SCORE_MODE=composite`,
  switchable to `padj` / `fe`). Ranking by padj alone biases toward broad terms; ranking by fold enrichment alone biases toward small terms.
- **Greedy maximum independent set**: candidates within each module are traversed in descending score; any candidate with kappa
  `> KAPPA_REDUNDANT(0.50)` against an already-selected core term is dropped (the representative term and kappa are recorded), otherwise it is admitted;
  at most `N_CORE_MAX(5)` terms. Unlike clusterProfiler `simplify()`'s local-neighbor criterion, this guarantees **all pairwise kappas within the
  core set are below the threshold** (a chain A-B-C will not leave both A and C).
- **Four rules**: ① `CORE_MUST_BE_SIG=True` — core terms must in principle be significant; rescued terms only support the clustering structure and
  cannot represent the module's named theme; only when a module has no significant term at all does it degrade to enabling rescued terms, which are flagged
  (`degraded_to_rescued`). ② Composite scoring as above. ③ The two-level thresholds are intentionally different: `kappa≥0.30` puts terms in the same
  module (step1), while `kappa>0.50` counts as "the same thing" (this step). ④ `ENSURE_KEGG=True` — when a module contains significant KEGG terms but
  none was selected into the core set, a non-redundant KEGG term is added (`core_via_kegg_rule`; this addition is **not bound by `N_CORE_MAX`**,
  so a module can have a 6th core term).
- **Outputs** (`3_Themebuild/`): `02_core_terms.csv` (core terms, with scores/fold enrichment/genes),
  `02_module_core_summary.csv` (module → one-line summary, including `compression` such as `9->3`),
  `02_redundancy_dropped.csv` (dropped terms + representative term + kappa + `drop_reason`: `redundant` /
  `not_significant` / `over_n_core_max` / `not_clustered*`, fully traceable).

### Step 3 — LLM Theme Naming (`step3_llm_theme.py`, scheme 3A)

- **Input**: `02_core_terms.csv` (core term descriptions + ontology sources; **no genes and no p-values are sent** —
  feeding p-values induces the model to write empty phrases like "significantly enriched in…", and feeding non-model-species gene IDs has no semantic value).
- **Calling convention**: GLM OpenAI-compatible interface (`GLM_BASE_URL/GLM_API_KEY/GLM_MODEL_NAME` from `main/.env`,
  overridable with `--api_url/--api_key/--model`); `response_format=json_object`, with GLM endpoints additionally getting
  `thinking={"type":"disabled"}` (reasoning models under heavy load can exhaust tokens and truncate the JSON). The environment variable
  `GLM_THINKING` switches between `disabled` (default)/`enabled`/`max` (enabled/max use budget_tokens=65536 and
  max_tokens=98304; Kimi mode forces temperature 1.0; DeepSeek mode uses max_tokens=16384).
- **All modules submitted in one call** (rather than one call each — with per-module calls the model cannot see the other modules and very
  easily produces near-synonymous labels); JSON output is forced, including a `coherent` exit; only modules with ≥2 core terms go to the LLM;
  single-core modules reuse the term description directly (`label_en=description`, `rationale="single core term, used verbatim"`).
- **Batched concurrency**: when the module count exceeds the built-in threshold (default 20), batching kicks in (built-ins: batch size 16, 3 workers, up to 3
  rounds of cross-batch theme-name deduplication), overridable with
  `--llm_batch_min_modules/--llm_batch_size/--llm_batch_workers/--llm_dedup_max_rounds`.
- **No-key degradation**: only `03_llm_prompt.txt` and the payload are written and naming is skipped; save the model-returned JSON as
  `03_module_themes_manual.json` and rerun to proceed.
- **The experiment context is a hard-coded constant**: the `EXPERIMENT_CONTEXT` in the USER prompt (currently a rapeseed ORA analysis description) is hard-coded in
  `step3_llm_theme.py` and must be edited in the source when switching species/experimental designs — it is the **single biggest influence** on label quality.
- **Label post-processing**: `_sentence_case` normalizes `label_en` to sentence case (first word capitalized), with a built-in whitelist of roughly a hundred
  abbreviations/proper nouns (DNA, NAD+, P450, bZIP, ABA, Calvin, pH, etc.) protecting their true casing.
- **Endpoint adaptation**: besides GLM, it auto-detects Kimi (k3/moonshot, temperature constrained to 0.6/1.0) and DeepSeek (thinking as a top-level
  parameter) endpoints; 4 retries with exponential backoff.
- **Outputs** (`3_Themebuild/`): `03_llm_payload.json` / `03_llm_prompt.txt` (the input and full prompt sent to the LLM),
  `03_module_themes.csv` (module themes: Chinese/English labels `label_zh/label_en`, rationale, `coherent`),
  `03_final_annotated.csv` (the final merged table of core terms + themes).

### Step 3 Summary Outputs (written by `thememiner_driver.py::run_thememiner`)

- `Thememiner.json` (**the single authoritative theme list**): per theme `module_id / theme_name / theme_description /
  term_ids / kegg_pathways` (`theme_description` is currently **always an empty string**; `M00_unassigned` and placeholder theme names
  are not written), consumed jointly by BioTheme step 5, GenePrioritizer, Mechanism, and Traceviz.
- `thememiner_manifest.json`: run signature, per-step output paths, and a configuration snapshot.

### Step 4: Gene Functional Annotation (`4_Gene_annotate/geneprofiler_driver.py` → `gene_annotation.py::GeneProfiler`)

- `read_genes` → `resolve_genes`: `ReferenceGenomeResolver` (`main/utils/genome_resolver.py`) selects the reference genome by
  `(species_id, genome_token)`, returning `gene_info_path`, `gokegg_csv`, and
  `gene_id_mapping` (`input_gene / converted_gene / converted / namespace`).
- `GeneProfiler.get_uniprot_info()`: performs a **left join** between the input gene table and the gene-info annotation table using the converted IDs
  (genes without annotations are retained with empty fields); after output/dedup, `Gene ID` is **restored to the user's original input ID** (to avoid
  downstream results changing the gene namespace); only the predefined display columns `Function / Family / Domains / Subcellular_location /
  Gene Ontology / KEGG pathway` are kept (columns absent from the source table are not created).
- `_attach_kegg_pathways()`: reads the gene→pathway_id mapping from local `species/gokegg/cache/*_kegg_from_gokegg.csv`; pathway names are
  resolved via `fetch_kegg_pathway_names` (local JSON cache first, KEGG REST when missing), filling the "KEGG pathway" column (pathway names only,
  joined by `; `); if any step fails the column is left empty, without affecting the main output.
- Caching policy: the driver does **not** do the naive "file exists → skip" cache (which would silently reuse old annotations after inputs change); code
  comments attribute idempotency to "the tool layer (geneagent.tools, judged by argument hash)", which is not in this repository; this project actually
  recomputes every time.
- **Outputs** (`4_Gene_annotate/`): `GeneProfiler.json` (columnar DataFrame serialization),
  `gene_id_conversion_map.csv` (written only when ID conversion occurred: `original_gene_id / converted_gene_id /
  namespace`).

### Step 5: Three-Stage Gene-Theme Evidence Mapping (`5_Evidence_map/evidence_map.py`, deterministic mapping + semantic similarity; LLM only optional in the context confidence mode)

| Stage | Method | Output |
|---|---|---|
| **Stage1_core_term** (deterministic) | Reads `01_term_table.csv`; genes of the GO/KEGG terms of each module except `M00_unassigned` are mapped directly to that module's theme. Gene confidence = `clip[0.75, 1.00]( 0.75 + 0.25·raw/(raw+10.0) + min((hits−1)×0.02, 0.10) )`, where `raw = −log10 p_adjusted` (**half-saturation form** rather than logistic, `CONF_HALF_SAT=10.0`) | `stage1_core_mappings.json` |
| **Stage1_unassigned_semantic** (semantic backfill) | Union of M00_unassigned term genes − union of the other modules' term genes − genes already mapped in Stage1_core = the remaining genes; semantic similarity is computed against each theme (using **core term anchors**) and they are assigned to the highest-scoring theme (no threshold). By construction, non-overlapping with Stage1_core | `stage1_mappings.json` |
| **Stage2_semantic_best** (semantic mapping) | Remaining input genes get MedCPT semantic similarity against each theme (`weighted_sim`, using **full term anchors**); those whose maximum similarity across all themes is `≥ SIM_THRESHOLD` (default 0.60) are assigned to the highest-scoring theme, those below are discarded (**gray-zone genes are rejected outright, never sent to the LLM**) | `stage2_mappings.json` |

- **Two sets of theme anchors** (do not mix): `Stage1_unassigned` uses **core term anchors** (a term_id→term name index from
  `02_core_terms.csv`, falling back to all term names when missing, then to theme_name; the summary records
  `"anchor":"core_terms"`); `Stage2` uses **full anchors** (the functional names of all GO/KEGG terms of the theme when
  `THEME_TEXT_MODE="anchors"`, encoded by `build_theme_embeddings`). Both sets of term names come from the ontology and are invariant across runs,
  unaffected by LLM-rewritten theme names (a key robustness property).
- **`weighted_sim` computation** (`score_gene_vs_themes`): the gene's Function and Gene Ontology annotation views are each averaged-cosined
  against **all anchors** of the theme, then averaged over the views; empty views are skipped.
- **Two theme-confidence algorithms** (`compute_theme_confidence`, `THEME_CONF_MODE`):
  - `mean` (default): mean gene confidence within the theme (multi-match genes are deduplicated taking the highest confidence first);
  - `context` (auto-enabled when `--experiment_context` is provided and the mode is not explicitly specified):
    **`conf = 0.1 × core_sim + 0.9 × llm_score`** —
    `core_sim` = MedCPT mean cosine between the theme's **core term descriptions** (the description column of `02_core_terms.csv`) and the
    experiment background string (raw value); `llm_score` = the LLM's relevance score 0–1 for "core terms vs experiment background"
    (`compute_theme_llm_relevance`: plant molecular biologist persona, scoring 1.0=directly core / 0.5=partially relevant /
    0.0=unrelated housekeeping, returning `{"score","reason"}`; temperature=0, 6 retries with exponential backoff).
    Without LLM credentials it degrades to `core_sim` only (mode recorded as `coreterm(no_llm)`); without `core_sim` it falls back to `mean`;
  - `--context_weight` (default 0.7) is a **legacy parameter**: it is only written into the output's `theme_confidence_config` metadata and
    **does not participate in computation** (the old formula `CONTEXT_WEIGHT·cos+(1−W)·mean` is deprecated; do not reference it).
- **Annotation completeness coefficients** (`get_gene_info_fast`, determining the `confidence` values of stage1_unassigned/stage2 outputs):
  graded by gene annotation completeness: `func_go=1.0` (both Function+GO present) / `func_only=go_only=0.9` /
  `planteome=0.85` (Planteome only) / `other_fields=0.8` (Family/Domains/Subcellular only) /
  `empty=0`; `confidence = weighted_sim × coeff` (i.e. final_score).
- **MedCPT text-hash cache**: `MedCPTEncoder.encode` computes `sha256(clean_text)[:16]` per text; on a hit in
  `main/species/evidence_embedding_cache/*.npz` (containing per-species gene Function/GO texts + GO term names +
  KEGG pathway name embeddings) it is reused directly, skipping model encoding; only misses go to MedCPT, and both paths can be mixed. **Note**: the
  `build_evidence_embeddings.py` script that originally pre-generated these caches is no longer in the repository — there is currently no entry point to
  regenerate caches for new species; missed entries are encoded on the fly (same results, more time). `--encoder` switches between `auto/medcpt/lexical`
  (`lexical` is a HashingVectorizer lexical fallback whose similarities are **not comparable** to MedCPT; a stopgap only when no GPU is available).
- **Encoding parameters**: step 5 uses `EMBED_BATCH=32` with `max_length=512` truncation (different from the 2_Enrich side's batch 64 without
  truncation — the two encoders' behavior intentionally differs).
- **Planteome annotation backfill** (runs at the very front of the flow): skipped when `genes_with_planteome_annotations.json` already exists (under
  evidence_agent/ or geneprofiler_agent/; the legacy file name `gene_profiles.json` is also accepted) or with `--skip_planteome`;
  otherwise it reads `GeneProfiler.json` and, for genes where
  **both Function and Gene Ontology are empty**, queries the Planteome API (`browser.planteome.org/api/search/annotation`,
  rows=3, thread pool concurrency 50, AT gene IDs automatically trying suffix-adding/stripping `.1` variants); `annotation_class_label` entries are
  deduplicated and joined by `;`; results and the cache are written atomically. The gene annotation texts of Stage1_unassigned/Stage2 come from this
  file (a missing file raises `FileNotFoundError`).
- **Outputs** (`5_Evidence_map/`): `stage1_core_mappings.json`, `stage1_mappings.json`,
  `stage2_mappings.json`, `final_mapping.json` (unified gene→theme mapping, with `confidence`/`mapping_source`),
  `theme_mappings_result.json` (**member genes per theme**, the direct input to GenePrioritizer step1 PPI),
  `theme_gene_pairs.json` (each theme's `theme_confidence` and member pairs), `genes_with_planteome_annotations.json`,
  `planteome_cache.json`.

### Removed Legacy Flow (no longer supported)

- The legacy Evidence Agent went through "Stage1 + Stage2 semantic + **LLM gray-zone validation**" in four steps; gray-zone LLM mapping was
  **removed entirely** because even with `temperature=0` it still jittered run-to-run (two runs accepted 0 vs 3 genes, completely inconsistent);
  Stage2 gray-zone genes are now rejected outright, never sent to the LLM. The legacy parameters `--only_llm`, `--batch_size`, `--max_workers` have
  been deleted; do not pass them.
- The legacy entry points `run_stage2_evidence_agent(config, stage1_result)` and `_ensure_enrich_inputs`
  (the go_highlighted bridge) have also been deleted — the new flow reads `01_term_table.csv` directly.
- **Correction**: an earlier version of this document claimed "`--model/--api_url/--api_key` were removed and the evidence stage no longer uses an LLM" —
  that claim is **outdated**: `main()` has re-exposed these three parameters (run_BioTheme_Agent.py's step 5 forwards them),
  used for LLM theme relevance scoring in the `context` confidence mode (see above); the three-stage mapping and threshold judgments themselves remain deterministic.

---

## 4. Data Flow Overview

```
Raw input CSV / TSV (gene list, DE table, or expression table)
   │
   ↓
Step 1 1_Detect_extract (input_profiler.py)                        [sha256 + rule/model cache]
   Detect gene_only / de / expression → split to <stem>.parsed/ + publish 1_Detect_extract/input_profile.json
   ├── de_table.csv ─────────► GenePrioritizer (3_Gene_Rank) + Mechanism (direction calls)
   ├── expression_table.csv ─► GenePrioritizer (3_Gene_Rank expression leg only)
   └── genes.csv ──read_genes──> gene list
         │
         ├─ resolve_genes (ReferenceGenomeResolver, species_reference_genomes.csv)
         │     └─ non-NCBI token: per-subgenome gokegg wide table
         │         token=NCBI:   id_xref cross-reference tables → NCBI gene_id
         ↓
Step 2a primary enrichment (2_Enrich/enrich.py::Enrich)            [signature cache v2]
   GO DAG propagation + hypergeometric + multiple-testing correction + highlight + KEGG REST pathway names
   → 2_Enrich/gokegg/{go_sig,go_highlighted,go_nonsig,kegg_sig,kegg_nonsig}_terms.json
   ↓
Step 2b v5 two-step cascade rescue (2_Enrich/rescue.py)            [signature cache v4]
   GO: Wang semantic≥0.70 + kappa>0.35,≥3 shared;  KEGG: MedCPT cos≥0.844 + same kappa gate
   → 2_Enrich/rescue_filter/{go,kegg}_sig_merged.json   ← the key input to step 3
   ↓
Step 3 3_Themebuild (thememiner_driver: step1→step2→step3)         [run signature thememiner-run-v3]
   step1 kappa clustering → step2 core terms → step3 LLM naming
   → 3_Themebuild/Thememiner.json  ← the single authoritative theme list
   ↓
Step 4 4_Gene_annotate (geneprofiler_driver) —— depends only on input genes + species annotation tables
   → 4_Gene_annotate/GeneProfiler.json (+ gene_id_conversion_map.csv)
   ↓
Step 5 5_Evidence_map (three-stage deterministic mapping + semantic similarity; optional LLM in the context confidence mode)
   Inputs: 3_Themebuild/01_term_table.csv + 02_core_terms.csv + Thememiner.json
         + 2_Enrich/gokegg/*.json + 4_Gene_annotate/genes_with_planteome_annotations.json
   → 5_Evidence_map/final_mapping.json + theme_mappings_result.json + theme_gene_pairs.json
```

**Downstream consumers**:

- `1_Detect_extract/input_profile.json` (+ `<stem>.parsed/{de_table,expression_table}.csv`) → GenePrioritizer step3 (expression leg auto-discovery), Mechanism (DE table direction calls);
- `Thememiner.json` → GenePrioritizer step1 (PPI grouping units), step2 (theme_weight anchors),
  Mechanism (payload theme names/definitions), Traceviz (theme nodes + GO aggregation authority);
- `theme_mappings_result.json` → GenePrioritizer step1 (all-vs-all per-theme PPI);
- `final_mapping.json` → GenePrioritizer step2 (evidence mapping), Mechanism (mapped_themes), Traceviz (gene↔theme pairs);
- `2_Enrich/gokegg/*.json` + `rescue_filter/go_sig_merged.json` → GenePrioritizer step2 (term files),
  Traceviz (GO/KEGG term statistics index), Mechanism (evidence graph GO/annotation clues);
- `4_Gene_annotate/GeneProfiler.json` → Mechanism (node annotations + regulator flags), Traceviz (gene evidence tooltips);
- `theme_gene_pairs.json` → GenePrioritizer step2 (top-conf theme annotations), Mechanism (theme confidence edge threshold),
  Traceviz (theme_confidence).

**Degradation chain**: no valid GO/KEGG terms → `run_thememiner` returns `skipped_reason="no_terms"`;
step1 clustering yields no valid module → the `_NO_THEMES` sentinel is written and step2/3 are skipped (no `Thememiner.json`; downstream
theme-dependent stages fail/skip for lack of input); no Planteome → the annotation table lacks those fields (no error); no LLM key → step1 degrades to code detection, step3 writes
only the prompt (theme names degrade), step5 degrades to core-term similarity only.

## 5. External Dependencies

| Dependency | Purpose |
|---|---|
| **g:Profiler API** (when `use_local_*=false`) | Online GO/KEGG enrichment backend |
| **KEGG REST** (`rest.kegg.jp/get/`) | Resolves ko ids into pathway names (persistent cache, id fallback on failure) |
| **Planteome API** | `5_Evidence_map` phenotype annotation backfill (skipped when a local JSON exists) |
| **GLM LLM API** (`GLM_*` from `main/.env`) | step1 multi-column numeric detection (fast path skips; degrades to code rules on failure) + step3 theme naming (degrades to prompt-only without a key) + step5 relevance scoring in the `context` confidence mode (degrades to core-term similarity only without a key) |
| **Local MedCPT model** (`main/embedding_model/medcpt`) | KEGG rescue semantic gating, step2b/5 semantic similarity and encoding |
| **Local species database** `main/species/` | gokegg, gene-info, id_xref, reference genome table, `obo_cache/`, `evidence_embedding_cache/` |
| **GO ontology** `main/go_graph/` | `go-basic.obo` / `go_graph.pkl` (GO DAG and Wang similarity) |
| **Python libraries** | `numpy`/`scipy` (hypergeometric), `networkx` ≥2.8 (built-in Louvain clustering, no python-louvain needed), `pandas`, `torch`+`transformers` (MedCPT), `requests`, `python-dotenv` |

## 6. Tests

```bash
python -m pytest main/agents/BioTheme_Agent/tests -q   # 17 test cases for 1_Detect_extract, LLM mocked, no network
```
