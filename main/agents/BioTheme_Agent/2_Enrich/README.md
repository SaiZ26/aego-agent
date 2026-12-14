# Baseenricher Module Documentation

## Module Positioning

Baseenricher performs GO and KEGG over-representation analysis on input genes, unifies the result format of the local database and the g:Profiler backend, and partitions terms into significant and non-significant sets. The module also provides exploratory rescue for GO and KEGG, identifying non-significant terms that have an ontological or membership relationship with significant functional signals and are supported by differential gene overlap. All quantitative steps are deterministic computations; no large language model is invoked.

The public interface is the `Enrich` class. Its main methods are `get_enrich_res()` and `rescue_nonsignificant_terms()`.

## Input Data

### Enrichment Analysis Inputs

- `genes`: normalized input gene list;
- `species` and `species_id`: species information required by g:Profiler or local species resources;
- `type`: default analysis type, either `GO` or `KEGG`;
- `gene_go_csv`: local gene-to-GO-term mapping table;
- `kegg_pathway_csv`: local KEGG pathway membership table;
- `use_local_go_db`, `use_local_kegg_db`: choose the local annotation backend or g:Profiler;
- `significance_threshold_method`: multiple-testing method, e.g. FDR, Bonferroni, or g:SCS;
- `pval_threshold`: significance threshold, default 0.05;
- `medcpt_path`: local MedCPT model directory, used by the KEGG rescue semantic gate (MedCPT cosine similarity) and term-similarity auxiliary analysis.

Local GO enrichment depends on the gene-to-GO annotation table; local KEGG enrichment depends on the pathway membership table. The online backend fetches results via g:Profiler. Both backends are converted into a unified term dictionary.

### Rescue Inputs

`rescue_nonsignificant_terms()` receives five groups of terms: GO highlighted, GO significant, GO non-significant, KEGG significant, and KEGG non-significant. Each term must carry fields such as `native`, `name`, `source` (BP/MF/CC or KEGG), `genes` (differential gene hits), and `intersection_size`.

GO rescue additionally requires the GO OBO graph (for Wang semantic similarity, namespace determination, and GO id normalization). KEGG rescue requires the pathway text table (`ko_id → "{name}. {description}"`, for MedCPT encoding). The size of the input gene list `G`, `N = |G|`, is the universe for the kappa gene gate.

## Run Logic

### 1. GO and KEGG Enrichment

The module selects the local database or g:Profiler according to configuration. Results are unified into dictionaries containing fields such as `native`, `name`, `source`, `term_size`, `intersection_size`, `p_value`, `p_adjusted`, `genes`, and `significant`.

GO results also identify highlighted terms. The local backend applies a two-stage filtering corresponding to g:Profiler driver-term filtering: significant terms are first organized by direct GO parent-child relationships, then a greedy conditional hypergeometric test within each connected component retains non-redundant driver terms. KEGG has no corresponding ontology hierarchy, so no highlighted flags are computed.

`get_enrich_res()` partitions results into the five groups — GO highlighted, GO significant, GO non-significant, KEGG significant, KEGG non-significant — and computes the fraction of input genes covered by these terms.

### 2. GO Rescue

GO rescue uses the **v5 two-step cascade**: semantic gate + gene gate, performed only **within** each BP/MF/CC namespace (Wang similarity across namespaces is undefined). Significant terms (including highlighted) serve as anchors; among non-significant terms, those with `≥ min_hits` (default 3) differential gene hits enter the candidate pool.

1. **Semantic gate**: if a candidate's Wang semantic similarity to some significant anchor is `≥ go_sim_cut` (default 0.70, the clusterProfiler `simplify()` redundancy threshold), that anchor is recorded in the candidate's `AnchorSet`.
2. **Gene gate**: among `AnchorSet`, the anchor with the largest kappa is selected as the driving anchor (ties broken by higher semantic similarity), requiring `kappa > kappa_cut` (default 0.35, the DAVID Similarity Threshold), counting only pairs with `≥ min_shared` (default 3) shared genes. Kappa is computed over the DEG list `N = |G|` (not the whole genome), correcting for chance agreement and preventing broad terms from being recalled purely by size.

A candidate passing both steps is rescued. Rescue **does not change significance**: the term keeps `significant: False` and only gains `rescued: True` plus evidence. If the GO graph is unavailable, the GO id is invalid, or there is no significant anchor in the namespace, the reason is recorded in `summary.skipped_reason` / `candidate_statistics.rejection_reasons` and no corresponding rescue entry is produced.

### 3. KEGG Rescue

KEGG rescue is likewise a **v5 two-step cascade**, except the semantic gate uses pathway text embeddings (KEGG has no ontology). Among non-significant pathways, those with `≥ min_hits` (default 3) differential gene hits enter the candidate pool.

1. **Semantic gate**: MedCPT encodes the `"{name}. {description}"` text (mean-pool + L2 normalization); if a candidate's cosine similarity to a significant anchor is `≥ kegg_cos_cut` (default 0.844, the random-background p95 over 162 plant pathways), the anchor is recorded in `AnchorSet`.
2. **Gene gate**: identical to GO — the largest-kappa anchor within `AnchorSet`, `kappa > 0.35` and `≥ 3` shared genes.

The MedCPT model reuses the copy already loaded on the `enrich` instance (injected via `encode_fn`); if no model path is provided, the result records `summary.skipped_reason = "medcpt_unavailable"`. Rescue likewise does not change significance.

## Output Results

`get_enrich_res()` returns six objects:

1. `df_rate`: coverage table for GO, KEGG, and combined;
2. `high_terms`: GO highlighted terms;
3. `go_sig_terms`: significant GO terms;
4. `go_nonsig_terms`: non-significant GO terms;
5. `kegg_sig_terms`: significant KEGG pathways;
6. `kegg_nonsig_terms`: non-significant KEGG pathways.

`rescue_nonsignificant_terms()` returns a dictionary with `go` and `kegg` entries. Both parts mainly include:

- `pipeline_version`: the v5 output schema version;
- `rescued_terms`: candidate terms that passed the two-step cascade (each term carries, in addition to the original fields, `rescued: True` and a nested `rescue` evidence object: `anchor_native`/`anchor_name`, `semantic_method` (`wang` or `medcpt`), `semantic_similarity`, `kappa`, `n_shared_with_anchor`, `n_new_genes`, `new_genes`, `overlap_ratio`);
- `candidate_statistics`: per-candidate `passed` status and layered rejection reasons (`no_semantic_anchor` / `kappa_below_threshold` / `invalid_go_id` / `no_significant_term_in_namespace`, etc.);
- `thresholds`: this run's `go_sim_cut`/`kegg_cos_cut`, `kappa_cut`, `min_hits`, `min_shared`, and the kappa universe `kappa_universe_N`;
- `summary`: `pool_candidate_count`, `semantic_survivor_count`, `rescued_count`, the funnel `{pool, semantic, kappa}`, `rejection_breakdown`, `e0_size`, and `skipped_reason`;
- `exploratory_notice`: the exploratory interpretation boundary of rescue results.

The Baseenricher class itself returns in-memory objects and is not responsible for file organization of the full pipeline. `main/run_enrich.py` writes the main enrichment results to `enrich_agent/gokegg/` and the rescue analyses, relationships, and merged results to `enrich_agent/rescue_filter/`.

## Upstream and Downstream Relationships

Upstream, the genome resolver provides normalized genes and species annotation resources. GO highlighted terms, significant KEGG pathways, and rescued terms feed Thememiner_agent for functional theme construction; membership relationships between significant terms and genes also support subsequent theme gene mapping.
