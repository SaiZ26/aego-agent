# GenePrioritizer_Agent — PPI Prediction, Evidence Scoring, and Priority Ranking

> Source location: `main/agents/GenePrioritizer_Agent/`, with three step subdirectories:
> `1_Gene_PPI/` (external PPI prediction), `2_Gene_evidence/` (deterministic two-factor scoring), `3_Gene_Rank/` (RRA multi-signal ranking)
> Entry script: `run_GenePrioritizer_Agent.py`
> (Gene annotation and three-stage evidence mapping have been merged into BioTheme_Agent's `4_Gene_annotate/` and `5_Evidence_map/`;
> see [BioTheme_Agent.md](BioTheme_Agent.md) for details)

## 1. Overall Responsibility

**The gene prioritization agent**: within the "functional themes (Theme) + gene-theme evidence mapping" framework produced
by BioTheme_Agent, it completes a 3-step pipeline.

Design principles: **the ranking path is fully local and deterministic** (`SCORE_VERSION="deterministic-medcpt-twofactor-v3"`) —
no LLM participates in ranking, and theme relevance scoring is also deterministic (term anchors + MedCPT cosine); the LLM is
used only for optional recommendation rationales; semantic matching uses MedCPT sentence embeddings; PPI has been decoupled
from Step 2 scoring and serves only as network evidence for Step 3 and Mechanism_Agent.

## 2. Inputs and Invocation

### 2.1 Entry Script Mechanics

- Loads each step module by path via `importlib` (directory names starting with digits cannot be imported normally);
  step2 uses its own `parse_args(argv)+run(args)`; step3 registers `utils.py` under the name `v2f_io` and then drives
  `gene_rank.main()` via `sys.argv` (`--data-root` pointing to `<output_name>` and `--output-dir` to
  `<output_name>/gene_rank_agent/`); step1 uses subprocess to call `run_theme_ppi.py` +
  `build_ppi_features.py` (**`check=True`: when any theme's PPI failure makes run_theme_ppi return exit code 2,
  the whole agent aborts and step2/step3 are not executed**).
- Each step prints `[timing] GenePrioritizer_Agent/<step> <seconds>` for pipeline aggregation.
- **Precondition checks**: `Thememiner.json` (from BioTheme `3_Themebuild/` or the legacy `2_Themebuild/` / `thememiner_agent/`) and
  `theme_mappings_result.json` (from BioTheme `5_Evidence_map/` or the legacy `4_Evidence_map/` / `evidence_agent/`) must exist,
  otherwise the user is prompted to run `run_BioTheme_Agent.py` first. Step 3 also has one auto-repair: when the
  legacy name `gene_rank.json` is missing but the new layout `GenePrioritizer_Agent/2_Gene_evidence/gene_rank.json`
  exists, it is automatically renamed back to the legacy name before continuing.
- **Legacy/new directory layout compatibility** (`_STEP_DIR_MAP`): during execution, everything is always written
  to disk under legacy names to chain steps — **before** each step, `_adopt_legacy_layout` (ascending order) moves
  new-layout results back to legacy names for cache resumption; after the step finishes, `_publish_agent_layout`
  (descending order) publishes them uniformly to the new layout:
  `enrich_agent`→`BioTheme_Agent/2_Enrich`, `thememiner_agent`→`BioTheme_Agent/3_Themebuild`,
  `evidence_agent`→`BioTheme_Agent/5_Evidence_map`, `evidence_agent/ppi_api`→`GenePrioritizer_Agent/1_Gene_PPI`,
  `geneprioritizer_agent`→`GenePrioritizer_Agent/2_Gene_evidence`,
  `gene_rank_agent`→`GenePrioritizer_Agent/3_Gene_Rank`.

### 2.2 Key Parameters

| Parameter | Default | Purpose |
|---|---|---|
| `--background` / `--output_name` | `input-clean-new/background.yaml` / `out/new` | Background phenotype and output root directory (must already contain BioTheme results) |
| `--species / --species_id / --genome_token` | `bnapus / 3708 / ZS11.v0` | Species and reference genome |
| `--medcpt` | `main/embedding_model/medcpt` | Local MedCPT model directory |
| `--skip_ppi` | off | Skip step1 |
| `--ppi_species / --ppi_version / --ppi_large_request_mode / --ppi_max_wait` | inherit `--species/--genome_token`, `async / 7200` | step1 PPI API parameters |
| `--top_k / --reason / --reason_model` | `50 / off / same as --model` | step2 recommendation rationales (optional, disabled by default) |
| `--de_table / --network` | `None` (auto-detected) | step3 expression leg / network leg inputs |
| `--ppi_dry_run` | off | step1 only prints the request plan without actually calling |
| `--gene_rank_directed / --gene_rank_top_n` | off / None | step3 network degree counts only out-edges / cap the number of candidates |
| `--api_url / --api_key / --model` | `GLM_*` from `main/.env` | step2 recommendation-rationale LLM credentials |

## 3. Step-by-Step Analysis

### Step 1: `1_Gene_PPI` External PPI Prediction + Feature Compression

**Files**: `run_theme_ppi.py` + `build_ppi_features.py` + `client_example.py` (API client)

#### 1a. `run_theme_ppi.py` — all-vs-all prediction of mapped genes per theme

- **Input**: BioTheme `5_Evidence_map/theme_mappings_result.json` (member genes per theme); themes with
  fewer than 2 mapped genes are skipped directly.
- **PPI API**: `https://yanglab.hzau.edu.cn/test_ppi` (self-hosted plant PPI inference service, **not STRING/BioGRID**);
  Bearer auth (`PPI_API_KEY` environment variable > the first **non-empty, non-`#` comment** line of the same-directory
  `.api_keys` file). The client embeds a support table of 26 (species,version) pairs (with availability-risk annotations), plus
  a `GET /health` endpoint (auth-free liveness probe) and
  a `GET /species` endpoint (live species list).
- Endpoints: `POST /ppi/sync` (synchronous, hard cap of 30 unique proteins, `mode=all_vs_all` produces C(n,2) pairs / `mode=cross` Cartesian product),
  `POST /ppi/submit` → `GET /ppi/status/<id>` → `GET /ppi/result/<id>` (asynchronous). Returned row fields:
  `gene1, gene2, protein1, protein2, score`.
- Themes with more than 30 genes default to `async` mode, submitting one asynchronous job as a whole (3s polling, up to 7200s wait; **the async path has no retries**,
  failures go straight to error.json); `batched` mode splits genes into chunks of ≤30, all_vs_all within a chunk and cross between chunks. Jobs are submitted
  **serially** (protecting the shared GPU service); batched synchronous request failures are retried 3 times (backoff starting at 5s, doubling each time). HTTP timeout is 180s.
- Checkpoint resume (batched): `batch_checkpoint.json` restores by request key; the key carries a signature check (sha256 of
  theme_id+genes+species+version+api_url+block_size; a mismatch means starting over); `--no-resume` forces a rerun. `--top-n` limits each theme to
  only the first N mapped genes (default 0 = all). When the same gene pair appears in multiple themes, one row is kept per theme.

**Output**: per theme `1_Gene_PPI/theme_<id>/` (`ppi_edges.tsv` with 7 columns:
theme_id/theme_name/gene1/gene2/protein1/protein2/score, `summary.json`, etc.); aggregation under `all_themes/`
(`all_themes_ppi_edges.{json,tsv}` + summary; single-theme `--theme-id` mode also writes the same-named aggregation files).

#### 1b. `build_ppi_features.py` — compression into per-gene ppi_support

Core formulas (no thresholding, no module detection):

```
weighted_degree(g,T) = Σ_h PPIscore(g,h)          # sum over all returned edges within theme T
ppi_core_score(g,T)  = percentile_rank_T(weighted_degree)   # percentile within theme (ties get the average rank)
ppi_support(g)       = max_T ppi_core_score(g,T)  # strongest across themes
```

- Only **fully successful** themes are used (`status==success` and `n_failed_requests==0` and
  `n_requested_pairs == n_returned_pairs`); incomplete themes are recorded as skipped rather than scored 0;
- `mapping_confidence` is explicitly **not** multiplied into ppi_support (theme_evidence already includes it, avoiding double counting);
- When ppi_support ties, max is taken by `(ppi_core_score, theme_id)`; the global feature only enumerates genes in
  `final_mapping.json`; genes without PPI availability get an explicit `ppi_status="unavailable"` row.

**Output**: `1_Gene_PPI/ppi_gene_features.json` (per-gene `ppi_support`/best theme/`ppi_weighted_degree`;
per theme×gene detail including `ppi_mean_score/n_ppi_partners/ppi_rank_in_theme/theme_ppi_support/mapping_confidence`)
+ `ppi_gene_features_summary.json` (including the `n_genes_with_ppi_available` coverage count).

### Step 2: `2_Gene_evidence` Deterministic Two-Factor Scoring

**File**: `evidence_score.py` (self-styled Deterministic Gene Prioritizer, GPA). Inputs: `final_mapping.json`,
`Thememiner.json`, `genes_with_planteome_annotations.json`, the five enrich gokegg term files,
and `theme_gene_pairs.json` (top-conf theme annotations); optional `--background` (degrades if missing). The MedCPT encoder runs
with deterministic algorithms enabled (`torch.use_deterministic_algorithms(True)`, seed 0) for bit-level reproducibility.
Note: the agent's own CLI `--medcpt` default is `PROJECT_ROOT/medcpt`, relative to the script location; after the directory
reorganization this path **does not exist** — direct invocation must explicitly pass `--medcpt main/embedding_model/medcpt`
(the runner already passes it explicitly, so it is unaffected).

**Theme scoring**:

- Anchors = the functional names of the theme's `term_ids` + `kegg_pathways` terms (deterministic anchors, not the LLM-rewritten theme_name);
  **boundary behavior**: empty themes (no term_ids and no kegg_pathways) skip encoding and get `semantic=0` (theme_weight degrades to
  `0.30×mean_confidence`); if terms exist but their names **cannot be found** in the enrich gokegg files → a ValueError is raised
  immediately and the run terminates (upstream data inconsistency requiring manual intervention);
- `semantic[t] = clamp01(mean cos(anchors, background))`;
- `mean_confidence[t]` = mean confidence over all gene-theme pairs of the theme;
- **`theme_relevance = 0.70×semantic + 0.30×mean_confidence`** (degradation without a background: = mean_confidence;
  a background file that **exists but is empty** triggers the same degradation).

**Gene relevance**: multi-view annotation texts (quality coefficients func_go=1.0 / single-item=0.9 / planteome=0.85 / other=0.8)
are each cosined against the background (clamp01) → averaged over views → `relevance_score = mean_similarity × coefficient`. All set to 0 when there is no background.

**Fusion and ranking**:

```
weighted_evidence[match] = confidence × theme_weight(of the theme)
theme_evidence = 0.70 × max(weighted_evidence) + 0.30 × mean(weighted_evidence)
final_score    = 0.50 × gene_relevance + 0.50 × theme_evidence     # standard
degraded (no background)   = 1.00 × theme_evidence
```

Sort key (explicit total-order tie-break): `(-final_score, -gene_relevance, -theme_evidence, gene_id)`.

**LLM recommendation rationales (optional, disabled by default)**: after ranking, the Top-50 (`REASON_TOP_K`) genes each get one
English sentence (in a plant-biologist voice, using only the provided annotations, no fabrication of mechanisms/phenotypes/interactions/references),
batch size 10, up to 10 concurrent threads,
`temperature=0`, `max_tokens=32768`, HTTP timeout 120s, 3 attempts (backoff 1.5s×(attempt+1); deepseek
endpoints additionally get `thinking disabled`); results are cached by sha256 of (model, system, user, temperature) in
`geneprioritizer_agent/reason_cache/`; the returned JSON's gene coverage and fields are strictly validated; **results never feed back into scoring**.
Step2's own CLI also has `--batch_size 64 / --max_length 256` (encoding parameters, written to run_manifest).

**Outputs** (`2_Gene_evidence/`): `gene_rank.json` (`ranking[]` + `theme_weights` + `params`, including
`llm_used_for_ranking: False` / `llm_used_for_reasons` / `degraded_mode`; each gene entry additionally gets
`top_conf_theme_id/top_conf_theme_name/top_conf_theme_confidence` — the highest-theme_confidence owning theme from
theme_gene_pairs.json, falling back to the first theme when missing; this is the top-conf theme annotation consumed by Mechanism/Traceviz),
`deterministic/theme_scores.json`, `deterministic/gene_relevance.json`,
`deterministic/run_manifest.json`.

> Note: `SCORE_VERSION="deterministic-medcpt-twofactor-v3"` currently only writes the single ranking file `gene_rank.json`
> (**no longer produces `gene_rank_top10.csv`**, and there is no core/candidate split). Mechanism_Agent's default analysis
> scope has been changed to read GenePrioritizer step3's `stage2_final_ranking.csv` (RRA ranks) and take the top-20; when that
> CSV is missing, it falls back to the final_score ordering of `gene_rank.json`.

### Step 3: `3_Gene_Rank` scheme 3: network leg + three-way RRA aggregation

**Files**: `gene_rank.py` + `utils.py`

**Signal loading** (`Signals` dataclass): three raw signal channels — `evidence`(final_score) / `network`(degree) / `expression`(|logFC|) —
are not pre-normalized; missing DE table/network → the corresponding signal is zeroed out and stage2 decides whether to drop the leg rather than
erroring out (when the network is missing, stage1 still emits all-zero degree rows to keep the CSV complete). Network candidates prefer the
step1 aggregated edge table `all_themes_ppi_edges.tsv`, then the legacy directed_network. The DE table defaults to
`input-clean-new/merged_DE_results_final_DEG.csv`.

**Stage 1 — network connectivity ranking**: the adjacency table accumulates weights with default **symmetrization**, each edge +1.0
(`--gene_rank_directed` switches to counting only out-edges); `degree = Σ adj[i].values()`. **Note the duplicate-edge semantics**: the aggregated
edge table "keeps one row per gene pair per theme," so the same pair appearing across N themes contributes N times to the degree —
when using `all_themes_ppi_edges.tsv` as the network leg (the runner default), degree is a "theme-weighted degree"; only the legacy
directed_network (no duplicate pairs) yields a pure unique-edge degree.
k-core uses the classic peeling algorithm; sort key `(-degree, -coreness, gene_id)` (deterministic). Output `stage1_network_ranking.csv`
(the `display_id` column depends on the optional `zs11_display_id.py` symbol mapping — that file is not in this repository, and the fallback
gene_id_mapping.csv is usually absent too, so it **is generally always empty**).

**Stage 2 — three-way RRA aggregation**:

- Three ranking tables (descending, ties get the **average rank** — avoiding arbitrarily splitting ties among related genes): evidence / network(degree) / expression(|logFC|);
- **RRA (Kolde et al. 2012)**: normalized rank `r/n`; under the null hypothesis the k-th smallest rank follows `Beta(k, m−k+1)`
  (regularized incomplete beta function via Lentz's continued fraction); `rho = min_k BetaCDF(k, m, r_(k))`;
  `rra_p = min(rho × m, 1)` (Bonferroni). "One leg ranked 1st while the rest are at the bottom" does not become significant;
- **Dynamic combination of available legs**: evidence is always present; the network leg requires a network to exist with ≥1 candidate hit; the expression leg requires DE records.
  Missing legs are excluded from the RRA and their `rank_*` columns are written as empty strings (no fabricated 0-score rankings; but the
  `network_degree`/`expression_raw` raw-value columns are written as 0);
- Final sort `(rra_p, mean_leg_rank, gene_id)`.

**Outputs** (`3_Gene_Rank/`, results land directly in that directory, **no `scheme_3/` subdirectory**): `stage1_network_ranking.csv`
(rank/gene_id/display_id/degree/coreness/in_network/evidence_final_score), `stage2_final_ranking.csv`
(rank/gene_id/display_id/rra_p/rra_rho/rra_best_k/mean_leg_rank/three leg ranks and raw values/in_network/has_de),
`run_summary.txt` (top10 by degree, top15 by RRA, counts at p<0.05 / p<0.01).
Note: `utils.py` is a **byte-identical copy** of `v2f_io.py` (both copies coexist); `gene_rank.py` only `import v2f_io`,
and the runner registers `utils.py` into `sys.modules` under the name `v2f_io` to complete the wiring. `v2f_io` is the
shared data-loading layer for the three re-scoring schemes (locating and reading the candidate/DE table/network signals;
the `Signals` dataclass does not pre-normalize).

## 4. Data Flow Overview

```
BioTheme_Agent (prerequisite, must run first)
  ├─ 5_Evidence_map/theme_mappings_result.json ──→ Step1 all-vs-all per-theme PPI
  │                                                     ↓
  │                                        all_themes_ppi_edges.tsv + ppi_gene_features.json
  ├─ 5_Evidence_map/final_mapping.json ──┐                        │(network leg)
  ├─ 3_Themebuild/Thememiner.json ───────┼─→ Step2 two-factor scoring ────┤
  ├─ 2_Enrich/gokegg/*.json ─────────────┤        ↓               │
  └─ 5_Evidence_map/genes_with_planteome_annotations.json ──┘ gene_rank.json
  └─ 5_Evidence_map/theme_gene_pairs.json → Step2 top-conf theme annotations (see step2 for details)
External DE table ──→ Step3 expression leg ←───────────────┴──────────────┘
                              ↓
                 Step3 RRA (evidence + network + expression)
                              ↓
                 3_Gene_Rank/stage2_final_ranking.csv (RRA ranks, lands directly in that directory, no scheme_3/ subdirectory)
```

Key points:

- **The Theme is the unifying core**: BioTheme's theme definitions determine the targets of evidence mapping, the PPI grouping units of
  step1, the theme_weight anchors of step2, and the source of the step3 evidence leg;
- **Degradation chain**: missing background → step2 uses theme_evidence only (weight 1.0); PPI not run and no network → step3 drops
  the network leg; missing DE table → drop the expression leg; missing `gene_rank.json` → step3 skipped entirely
  (`skipped_reason="no_gene_rank"`);
- **PPI dual paths**: the `ppi_support` feature currently **does not participate** in step2/step3 scoring (decoupled); PPI information enters
  step3's network degree leg through the `all_themes_ppi_edges.tsv` edge table and is read by Mechanism_Agent as interaction evidence.

## 5. External Dependencies

| Dependency | Purpose |
|---|---|
| **PPI prediction API** (yanglab.hzau.edu.cn/test_ppi, self-hosted service) | step1 all-vs-all per-theme interaction scoring; Bearer auth |
| **LLM (optional, OpenAI-compatible)** | step2 recommendation rationales (disabled by default); not involved in ranking |
| **Local MedCPT model** | step2 deterministic semantic encoding |
| **Local species database** `main/species/` | the only path this agent reads directly is `gene_rank_embedding_cache/` (gene annotation embedding npz; a hit skips MedCPT encoding); gene-info/gokegg/id_xref etc. are consumed indirectly via BioTheme upstream outputs |
| **Python libraries** | `numpy`, `torch`+`transformers` (MedCPT), `requests`, `python-dotenv` |

## 6. Notes (Implementation Details Worth Knowing)

- Step1's PPI outputs are written under the legacy layout at `evidence_agent/ppi_api/` (including `all_themes/`); the runner's
  `_publish_agent_layout` publishes them to `GenePrioritizer_Agent/1_Gene_PPI/`; `_resolve_network` checks both locations
  (new layout first) and can reference outputs from either layout generation;
- Numeric values in `theme_gene_pairs.json` are stored as formatted strings; step2 applies tolerant `float()` conversion when reading;
- Step2's `--gene_emb_cache` auto-resolves by default to
  `main/species/gene_rank_embedding_cache/{species_id}[_{genome_token}].npz` — a hit skips MedCPT encoding of gene annotations
  (**does not change scoring results**, only speeds things up);
- Step3 solves `gene_rank.py`'s legacy import name via the `sys.modules["v2f_io"] = utils.py` registration trick;
  the loading order must not be reversed (utils before gene_rank).
