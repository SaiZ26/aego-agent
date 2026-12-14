# GO + KEGG enrichment term modularization and theme naming pipeline

Input: `go_sig_merged.json` + `kegg_sig_merged.json` (g:Profiler output, containing both
significant and rescued terms)
Species: *Brassica napus*

```
322 terms ──annotated──> 272 enter clustering ──kappa+Louvain──> 30 clusters ──recursive refinement──> 33 modules
                                                        ──dedup──> 72 core terms ──LLM──> 33 themes
          └─────> 50 do not enter clustering ──────────────────────────────> merged into M00_unassigned
```

**All 322 terms are retained**, none discarded.

Run order (must be sequential; each step reads the previous step's output). Three entry
options, pick one.

### Option A · Run the three steps standalone (default workspace `Evidencemap/res/thememiner_agent`)

```bash
python3 step1_kappa_clustering.py
python3 step2_core_terms.py
python3 step3_llm_theme.py          # LLM naming; GLM config below
```

### Option B · `run_thememiner.py` (pipeline-integrated entry, workspace = `<output_name>/thememiner_agent`)

```bash
python3 main/run_thememiner.py \
  --output_name out/canola/SSR/DEG__MNU_vs_CK_intersection_genes \
  --input_genes  input/.../genes.csv \
  [--api_url ... --api_key ... --model glm-5.2]   # overrides main/.env
```

### Option C · Full pipeline (runs automatically in order, passes through thememiner parameters)

```bash
python3 main/run_pipeline.py --tag canola_SSR ... --tm_resolution 1.5 --tm_kappa_redundant 0.6
```

### Tunable parameters (defaults)

| Parameter | step | Module constant | Default | Description |
|---|---|---|---|---|
| `resolution` | 1 | `RESOLUTION` | 1.0 | Louvain resolution; higher gives more modules |
| `kappa_edge` | 1 | `KAPPA_EDGE` | 0.30 | kappa edge-building threshold |
| `q_split_threshold` | 1 | `Q_SPLIT_THRESHOLD` | 0.35 | recursive-refinement subgraph modularity threshold; split only above it |
| `min_intersection` | 1 | `MIN_INTERSECTION` | 3 | minimum genes hit per term |
| `max_term_size` | 1 | `MAX_TERM_SIZE` | 2000 | cap on term background size (excludes ultra-broad terms) |
| `kappa_redundant` | 2 | `KAPPA_REDUNDANT` | 0.50 | kappa threshold for redundancy within a module |
| `n_core_max` | 2 | `N_CORE_MAX` | 5 | cap on core terms per module |

How each entry passes parameters:
- **Option A**: edit the CONFIG constants at the top of the scripts directly; or call
  `step1.run(outdir=..., resolution=..., kappa_edge=...)` / `step2.run(outdir=..., kappa_redundant=..., n_core_max=...)`
  in code (these `run()` functions are the parameterized entries for the pipeline).
- **Option B**: `run_thememiner.py --resolution 1.5 --kappa_edge 0.35 ...` (full list in `--help`).
- **Option C**: add the `--tm_` prefix, e.g. `--tm_resolution 1.5`, `--tm_kappa_redundant 0.6`, `--tm_n_core_max 4`.

> Changing any parameter changes `run_thememiner.py`'s input signature → thememiner cache
> invalidated → step1→2→3 recomputed; downstream (evidence/geneprioritizer/mechanism)
> automatically uses the new results.

### LLM config (step3 theme naming)

step3 reads `GLM_BASE_URL` / `GLM_API_KEY` / `GLM_MODEL_NAME` from `main/.env`
(default model `glm-5.2`); real environment variables can override; the
`--api_url/--api_key/--model` passed by `run_thememiner.py`/pipeline take highest priority.
Without a key, step3 only writes `03_llm_prompt.txt` and exits; save the model's returned
JSON as `03_module_themes_manual.json` and rerun.

---

## Step 1 — kappa clustering (scheme 1A)

Both significant and rescued terms **participate in clustering**: non-significant terms
provide bridging structure that connects scattered significant terms into modules; but they
cannot serve as core terms in step2.

| Stage | Approach | Result |
|---|---|---|
| Annotation | terms with `n_gene>=3` and `term_size<=2000` enter clustering | 272 clustered / 50 not |
| Similarity | Cohen's kappa, background N = gene union | 2.5% of term pairs have kappa≥0.30 |
| Graph | edge when kappa≥0.30 | 262 nodes / 921 edges, 10 isolated terms into M00 |
| Community detection | Louvain, resolution=1.0 | 30 clusters, **Q=0.870** |
| Recursive refinement | communities with Q_sub≥0.35 are re-split | 5 splits → **33 modules** |

**Why kappa instead of semantic similarity**: kappa only looks at gene overlap and does not
depend on the GO DAG, so GO and KEGG can go into the same matrix and be clustered directly.
Semantic similarity cannot cross ontologies.

**Why Louvain instead of silhouette to pick k**: on the sparse kappa graph silhouette
increases monotonically with k (measured: still rising at k=80), giving no elbow. Louvain
lets the graph structure decide the granularity, and stays stable at 21–25 modules for
resolutions 0.6–2.0 (see `01_resolution_scan.csv`).

**Ultra-broad terms do not enter clustering, but are not discarded**: terms like
`binding` (33289), `cellular anatomical structure` (44186), `Metabolic pathways` (9381)
overlap heavily with almost all terms and would glue the whole graph into one blob; kappa
is extremely unstable for terms with `n_gene<3`. These two categories, 50 terms total,
are **uniformly assigned to `M00_unassigned` after clustering**, keeping all enrichment
statistics, just not participating in module partitioning or theme naming. Among them 17
are significant (`response to stimulus` p=1.8e-24, `Metabolic pathways` p=1.2e-17) — real
results that should not vanish from the table.

### Recursive refinement (fixing large sparse modules that bundle multiple signals)

Louvain treats all communities with the same resolution, which is unfair to modules of
different density: when compact small modules get shattered, large sparse ones still won't
split. Instead a **local criterion** is used — re-run Louvain per community; if the subgraph
modularity `Q_sub` is still high, several independent signals were bundled together.

`Q_sub` separates modules cleanly into two classes with a clear gap at the 0.35 threshold:

| Should split | Q_sub | | Already cohesive | Q_sub |
|---|---|---|---|---|
| M11(old) | 0.534 | | M12 | 0.156 |
| M01(old) | 0.433 | | M03 | 0.110 |
| M14(old) | 0.428 | | M09 | 0.089 |
| M16(old) | 0.394 | | M17(old) | 0.000 |

Fragments (<3 terms) are not discarded; they are merged into the nearest subcluster by mean
kappa.

**Effect**: median mean intra-module kappa 0.489, only 3/33 modules below 0.30.

```
Old M14 (n=36, kappa=0.153)  ->  M14 phenylpropanoid/UV response     n=10  kappa=0.400
                                M19 fatty acid alpha-oxidation       n=10  kappa=0.780
                                M25 jasmonate biosynthesis           n= 9  kappa=0.326
                                M28 glutamate receptor               n= 3  kappa=0.482
                                M29 ER protein folding               n= 4  kappa=0.725

Old M11 (n=20, kappa=0.148)  ->  M11 glutamate/nitrogen assimilation n= 4  kappa=0.518
                                M17 nucleotide sugars                n= 6  kappa=0.503
                                M22 shikimate pathway                n= 6  kappa=0.474
                                M26 glutamate decarboxylation        n= 4  kappa=0.687
```

M03 (n=25, Q_sub=0.110) was not split — large but cohesive; refinement only moves the
modules that need it.

## Step 2 — intra-module deduplication (scheme 2A)

Traverse in descending score order; skip a term if kappa>0.50 with any already-selected core
term. This guarantees **all pairwise kappa within the core set are below the threshold** —
which `clusterProfiler::simplify()`'s local-neighbor criterion cannot do (a chain A–B–C keeps
both A and C).

- **Core terms must be significant.** Rescued terms support the clustering structure but
  cannot represent the module when naming themes, otherwise statistically unjustified terms
  would be written into conclusions. Only M23 has no significant term; it was downgraded and
  flagged.
- **Composite score** `-log10(padj) × log2(1+relative fold enrichment)`. Sorting by padj alone
  favors broad terms with many genes; sorting by fold enrichment alone favors small terms
  with 3 genes.
- **Two-tier thresholds**: kappa≥0.30 puts terms in the same module; kappa>0.50 means "the
  same thing". Same module ≠ synonyms.
- Cap of 5 per module; if a module contains a significant KEGG term not selected, add one
  non-redundant KEGG term (`ENSURE_KEGG`).

Result: 272 → 66 core terms (24.3%). 52 removed as redundant, 135 dropped as not
significant, 19 over the cap — all recorded in `02_redundancy_dropped.csv`, traceable to
their representative terms and kappa values.

## Step 3 — LLM theme naming (scheme 3A)

**Only the terms' descriptions + ontology source are sent** — no genes, no p-values: feeding
p-values induces the model to write filler like "significantly enriched in..."; feeding Bna
gene IDs has no semantic value for non-model species and only crowds out attention.

- All 14 modules are submitted in one call rather than one by one — with per-module calls the
  model cannot see the other modules and easily produces near-synonymous labels.
- Forced JSON output with a `coherent` escape hatch.
- Only modules with ≥2 core terms are sent to the LLM; 9 single-core modules reuse the term
  description directly.

---

## Results overview

33 modules, all `coherent=true` (M14 was false before refinement). Italic rows are
single-core-term modules that reuse the term description directly.

| Module | Compression | Theme |
|---|---|---|
| M01 | 4->2 | Glutathione S-transferase conjugation |
| M02 | 9->3 | Phenylpropanoid and glycoside catabolism |
| M03 | 25->5 | Tryptophan-derived auxin and glucosinolate biosynthesis |
| M04 | 7->4 | Cytochrome P450 secondary metabolism |
| M05 | 10->3 | Carbohydrate-active and chitin-binding proteins |
| M06 | 3->2 | Sulfate activation to PAPS |
| M07 | 15->1 | *positive regulation of cellular defense response* |
| M08 | 9->4 | Jasmonate signaling and systemic acquired resistance |
| M09 | 14->3 | PAPS and organophosphate transport |
| M10 | 8->1 | *gamma-glutamyl-peptidase activity* |
| M11 | 4->2 | Glutamate metabolism and nitrogen assimilation |
| M12 | 11->3 | Leaf senescence and chlorophyll degradation |
| M13 | 3->1 | *proline dehydrogenase activity* |
| M14 | 10->3 | UV-B response and phenylalanine ammonia-lyase induction |
| M15 | 5->1 | *phosphocholine phosphatase activity* |
| M16 | 5->2 | Protein S-glutathionylation |
| M17 | 6->2 | Nucleotide sugar interconversion metabolism |
| M18 | 12->1 | *telomeric 3' overhang formation* |
| M19 | 10->1 | *fatty acid alpha-oxidation* |
| M20 | 6->2 | Xenobiotic and heavy-metal efflux |
| M21 | 3->1 | *negative regulation of response to water deprivation* |
| M22 | 6->3 | Shikimate pathway aromatic biosynthesis |
| M23 | 7->1 | *monoatomic anion transport* |
| M24 | 4->1 | *S-methyltransferase activity* |
| M25 | 9->3 | Linolenate-derived jasmonate biosynthesis |
| M26 | 4->1 | *glutamate decarboxylase activity* |
| M27 | 9->2 | Copper and phosphate ion homeostasis |
| M28 | 3->1 | *glutamate receptor activity* |
| M29 | 4->1 | *protein folding in endoplasmic reticulum* |
| M30 | 13->1 | *myosin filament disassembly* |
| M31 | 3->1 | *plant organ senescence* |
| M32 | 3->1 | *pectin catabolic process* |
| M33 | 4->3 | Pectin-mediated cell wall remodeling |

## Review notes

1. **M00 has 74 terms in total** (24 gene-overlap isolated + 50 not clustered), of which 31
   are significant. The non-clustered part is mostly broad terms near the root, usually only
   mentioned in passing in the text as an "overall functional tendency"; among the 24
   isolated terms, if any functions are of interest, judge manually whether to list them
   separately.
2. **M33 has no significant terms**; its theme is supported only by rescued terms and should
   not be written into the main conclusions.
3. **In M09, photoprotection is the outlier**; the other two terms describe the same
   transporter family; the LLM flagged this in its rationale.
4. **M01/M16 and M08/M25 are intentionally separated near-synonymous modules**: the former
   pair is glutathione conjugation vs protein S-glutathionylation, the latter pair jasmonate
   signaling vs jasmonate biosynthesis. Merge manually if the text does not need this
   distinction.
5. The module partition varies with parameters; when writing a paper, report `KAPPA_EDGE`,
   `RESOLUTION`, `Q_SPLIT_THRESHOLD`, `KAPPA_REDUNDANT`, and include `01_term_table.csv` as
   supplementary material.
6. Final conclusions should rest on core terms and genes; theme names are only for grouping
   headers and narration.

## Output files

| File | Content |
|---|---|
| `01_term_table.csv` | metadata for **all 322 terms** + module assignment + `clustering_eligible` flag |
| `01_module_summary.csv` | module summary (term counts, significant counts, source composition, mean intra-module kappa) |
| `01_kappa_matrix.csv.gz` | 272×272 kappa matrix |
| `01_not_clustered_terms.csv` | the 50 non-clustered terms and their reasons (assigned to M00) |
| `01_resolution_scan.csv` | Louvain resolution stability |
| `01_split_log.csv` | each refinement decision: Q_sub, number of subclusters, accepted or not |
| `01_kappa_heatmap.png` | kappa heatmap ordered by module |
| `02_core_terms.csv` | 66 core terms (with scores, fold enrichment, genes) |
| `02_module_core_summary.csv` | module -> core terms one-line summary |
| `02_redundancy_dropped.csv` | dropped terms, representative terms, kappa, reason |
| `03_llm_payload.json` / `03_llm_prompt.txt` | input sent to the LLM and the full prompt |
| `03_module_themes.csv` | module themes (EN/ZH labels, rationale, coherent) |
| `03_final_annotated.csv` | final merged table of core terms + themes |
