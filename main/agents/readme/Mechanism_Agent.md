# Mechanism_Agent — Rank-Aware Mechanism Regulatory Network Construction and Mechanism Explanation Text

> Source location: `main/agents/Mechanism_Agent/`:
> `mechanism_generator_rank_aware.py` (the sole implementation, a single file of ~5100 lines: evidence graph / clue mining /
> four-source literature retrieval with LLM filtering and summarization / edge validation / network assembly / rank-aware post-processing /
> three-part LLM orchestration)
> Auxiliary files: `mechanism_rank_based_plan.md` (design draft of the rank-aware overhaul; **the implementation differs from it — the code is authoritative**),
> `plot_network_simple.R` (ggplot2 network visualization; the local test driver `run_test.sh` has been moved to
> `main/old-agents/Mechanism_Agent/`)
> Entry script: `run_Mechanism_Agent.py`
> schema: `gene-regulatory-network-v2` (default output directory `Mechanism_Agent/`, mirroring `main/agents/`)

## 1. Overall Responsibility

**"RRA-ranked top-N genes → a directed regulatory network with per-edge evidence (the primary product) → mechanism explanation text built around the network"**:

- **Network-first (inversion of primary and secondary)**: the primary product is the structured edge table `03_final/directed_network.tsv`;
  the mechanism text is a **narrativized** product of the network, and **every directional triple in the text must be ⊆ the network's directed edges**
  (Narrator overreach triggers a feedback rewrite, up to 3 rounds; if still overreaching, that module keeps only the network without a narrative).
- **Zero external TF databases**: no PlantTFDB / PlantRegMap FunTFBS / iGRN / `species/tf_target/`.
  Direction evidence comes **entirely from inside the pipeline** — annotation clues (kinase/substrate, ubiquitin ligase/substrate, hormone signaling,
  weak TF-family clues), logFC sign combinations, and PPI/shared-theme undirected associations. Therefore **any species and any reference genome
  namespace runs directly** (no ID mapping step). Public literature abstracts provided by the literature extension (see below) **support only undirected
  associations and rationale**, never supplying evidence for directional edges.
- **Rank-aware**: the analysis scope takes top-N by GenePrioritizer's **RRA ranking** (`stage2_final_ranking.csv`, default 20); rank further enters
  the **Generator prompt** (per-gene `rra_rank` field + the "Rank priority" hard constraint: low-rank genes must be central hubs),
  **rank-aware evidence truncation** (evidence/clues of high-ranked gene pairs are kept preferentially, with a top-5 per-batch gene quota
  guarantee), and the **centrality-guarantee post-processing** after network assembly (top-3 anchors, see Section 3.4).
- **Information-asymmetric review**: the Generator sees only "Function text + themes + expression qualifiers + evidence graph slices";
  the Reviewer additionally sees the annotation surfaces the Generator cannot see — "GO terms / Family / Domains / Subcellular / Planteome / KEGG
  + regulator flags" — so the review is not self-certification.
- **Literature extension (on by default, disabled with `--no_literature`)**: per-gene retrieval across Europe PMC / PubMed / OpenAlex / Crossref
  (by gene ID, falling back to gene symbol + species), LLM per-paper relevance filtering (annotation/GO+KEGG matching + phenotype condition rules),
  then summarized into English abstracts, becoming **citable `EV-LIT-<gene>` evidence** (visible to Generator/Narrator; the Reviewer keeps evidence
  disjoint and does not see the literature). Literature only supports **undirected edges** or rationale ("reported in the literature"); directional edges
  still require independent pipeline-internal clues (CLUE-*). Failures degrade without blocking the pipeline; the `00_literature/` cache is reused
  across runs.

### Three-Layer Defense

1. **Prompt hard constraints**: the Generator / Reviewer / Narrator system prompts hard-code the rules (directional edges only on gene pairs with
   independent clues; every edge must cite legal evidence IDs, etc.);
2. **Validator retry layer**: `call_json_llm` embeds a validator; schema violations (hallucinated citations, evidence-free edges, foreign genes)
   trigger retries like transport errors (up to 8 times);
3. **Local hard validation**: `enforce_edges`' five rules as a pure-code backstop (no LLM); violating edges are forcibly degraded to `undirected` and logged.

### Five-Stage Flow

```
00_literature run_literature_stage   per-gene Europe PMC / PubMed / OpenAlex / Crossref
             four-source retrieval (--no_literature disables) → LLM per-paper relevance filtering → LLM summary
             → EV-LIT-<gene> evidence merged into the evidence graph (cache 00_literature/, failures degrade without blocking)
00_evidence  build_evidence_graph  normalizes all non-TF information into citable entries
             (EV-G-<gene>-<FIELD> / EV-PPI-<a>|<b> / EV-THEME-<a>|<b> / CLUE-<nnnn>)
             → mine_directional_clues mines directional clues for each undirected edge
             → detect_regulator_flags regex-detects the 6 regulator flag categories
01_generator Generator schema v2 "edges first, prose second": {edges:[{source,target,relation,
             evidence[IDs],hedged,one_line_rationale}], draft_passage}
02_review    Reviewer per-edge pass/revise (only demotion allowed, no upgrades/additions)
             → local hard validation enforce_edges five rules
03_final     assemble_network cross-batch dedup/conflict adjudication/S0-S3 tiering
             → _ensure_top_rank_centrality rank-aware centrality guarantee (RANK_BOOST edges)
             → directed_network.tsv + network_summary.json
             → Narrator narrates per network module (validator checks triples ⊆ edges)
04_global    with --global_synthesis, one Pass 2 global narrative from deterministic module summaries
```

## 2. Inputs and Invocation

### 2.1 Entry Script Mechanics (`run_Mechanism_Agent.py`)

- Loads `mechanism_generator_rank_aware.py` by path with `importlib.util.spec_from_file_location`,
  **registering it in `sys.modules` before exec** (the module's top level reads `main/.env` and builds the `DEFAULT_*` constants);
- Calls `ag.run_mechanism_gene_centric(config)` in the same process; at runtime it **replaces `sys.stdout`** with a wrapper that records
  timestamps per stage marker lines (`Generator phase:` / `Reviewer phase:` / `Narrator phase:`) and outputs
  `[timing] Mechanism_Agent/<segment> <seconds>` (segments `0_prepare` / `1_generator` / `2_reviewer` / `3_narrator_final`;
  missing stages such as `--no_review` are skipped automatically);
- Input path resolution: the agent's internal `resolve_input()` searches with **new layout first, legacy-name fallback** (see the table below);
- LLM credential precedence: explicit CLI arguments > process environment variables > `main/.env` (`GLM_BASE_URL / GLM_API_KEY / GLM_MODEL_NAME`);
  overridable with `--api_url/--api_key/--model` or the finer-grained `--generator_*/--reviewer_*`; missing credentials error out at startup;
- DEG table default `input-clean-new/merged_DE_results_final_DEG.csv` (runner side; no default when calling the agent CLI directly);
  **when the file does not exist, the expression direction extension is disabled with a notice** (no error); passing an empty string `--deg_table ""` disables it explicitly.
- Literature extension parameters (same names in runner and agent, modulo underscore/hyphen): `--no_literature` disables,
  `--lit_workers` (default 4), `--literature_model` (defaults to `--model`), `--ncbi_api_key`
  (optional; E-utilities rate limit 3/s → 10/s). The `00_literature/` literature cache is **automatically moved out and back** when the output is
  cleared, so reruns skip re-retrieval (only schema/model/paper-fingerprint changes redo the corresponding steps).
- By default it **clears** old outputs in `mechanism_dir` (`--no_clear_output` keeps them) to guarantee per-run consistency.

### 2.2 Upstream Inputs (`_INPUT_DIRS`: new layout first → legacy numbered layout → flat legacy directory names, all relative to `--output_name`)

| Purpose | New layout (current) | Legacy numbered layout | Flat legacy name | Files read |
|---|---|---|---|---|
| `evidence` | `BioTheme_Agent/5_Evidence_map` | `BioTheme_Agent/4_Evidence_map` / `GenePrioritizer_Agent/2_Evidence_map` | `evidence_agent` | `final_mapping.json`★, `genes_with_planteome_annotations.json`★, `theme_gene_pairs.json` (theme confidence) |
| `ppi` | `GenePrioritizer_Agent/1_Gene_PPI` | `GenePrioritizer_Agent/3_Gene_PPI` | `evidence_agent/ppi_api` | `theme_*/ppi_edges.tsv` (glob scan) |
| `rank` | `GenePrioritizer_Agent/2_Gene_evidence` | `GenePrioritizer_Agent/4_Gene_evidence` | `geneprioritizer_agent` | `gene_rank.json`★ |
| `rank_csv` | `GenePrioritizer_Agent/3_Gene_Rank` | `GenePrioritizer_Agent/5_Gene_Rank` | `gene_rank_agent` | `stage2_final_ranking.csv` (RRA ranks) |
| `themes` | `BioTheme_Agent/3_Themebuild` | `BioTheme_Agent/2_Themebuild` | `thememiner_agent` | `Thememiner.json`★ |

★ = required (missing ones are listed individually as `FileNotFoundError`); plus `--background` (YAML/plain text, **required and non-empty**;
`parse_background()` extracts six keyword categories: phenotype / trait / treatment / comparison / biological_context /
phenotype_terms).

**Optional**: missing PPI → no PPI edges in the evidence graph and the mechanism network degrades to shared-theme association network building;
missing RRA CSV → falls back to the final_score ordering of `gene_rank.json`.

**Analysis scope (priority high to low, choose one of four)**:

1. `--gene_ids G1,G2`: explicit gene list (highest priority);
2. `--input_genes a.csv`: single-column gene ID CSV (auto-detects whether the first row is a header and skips it);
3. `--top_families N`: **all genes** of the top N gene families (family = `Family` column first, first entry of `Domains` as fallback;
   family rank = sum of `final_score` within the family);
4. `--top_n N`: top N of `stage2_final_ranking.csv` by RRA rank (agent built-in default `DEFAULT_TOP_N=20`).

An explicit scope sets `explicit_scope=True`: **not subject to `--max_genes` truncation**, and switches to **cohort batching** (all genes
share a context sliding window). By default (no scope given) `degraded=True` (recorded in the manifest).

### 2.3 Key Default Parameters (runner's values; some defaults differ when calling the agent CLI directly, see notes)

| Parameter | Default | Purpose |
|---|---|---|
| `--output_name` / `--mechanism_dir` | `out/new` / `Mechanism_Agent` | Output root directory / this agent's output subdirectory |
| `--background` | `input-clean-new/background.yaml` | Experiment background YAML/text (required) |
| `--no_clear_output` | off (default **clears** `mechanism_dir`) | Keep old outputs |
| `--batch_size` / `--batch_overlap` | `15` / `3` | Genes per LLM batch / sliding-window overlap for large connected components |
| `--max_genes` | `300` | Cap on universe gene count (truncation only when the scope is not explicit) |
| `--ppi_edge_min` | `0.5` | PPI edge-building score threshold |
| `--shared_theme_conf_min` | `0.75` | Mapping confidence threshold for shared-theme edge building |
| `--relation_mode` | `both` | `both` / `pairs_only` / `effects_only` |
| `--pair_evidence_max` | `DEFAULT_PAIR_EVIDENCE_MAX = 15` | Cap on evidence per gene pair in the payload (PPI first, token control) |
| `--no_reduce_top_theme` | off (by default only the highest-confidence theme is kept) | Keep all themes per gene |
| `--generator_workers` / `--reviewer_workers` | `8` / `8` | Generator / Reviewer concurrency |
| `--no_review` | off | Skip the independent audit (for debugging the Generator only) |
| `--thinking` | off | Enable model chain-of-thought (off by default to guarantee deterministic JSON; GLM/Kimi `budget_tokens=65536` when on) |
| DEG family | `--gene_id_col=gene`, `--logfc_col=combined_logFC`, `--padj_col=padj`, `--padj_max=0.05`, `--logfc_min=1.0`, `--basemean_col=baseMean` | Expression direction extension |
| `--dry_run` | off | 0 LLM calls; only prepares batches and prints the plan |
| `--global_synthesis` / `--synthesis_model` | off / same as `--model` | Pass 2 cross-module global narrative (requires ≥2 modules) |
| `--no_literature` | off (the literature extension is **on by default**) | Disable literature retrieval/summarization (behavior reverts to pre-extension) |
| `--lit_workers` | `4` | Concurrency threads for literature retrieval + filtering + summarization |
| `--literature_model` | same as `--model` | Model for literature filtering/summarization |
| `--ncbi_api_key` | None | Optional NCBI api_key (E-utilities rate limit 3/s → 10/s) |
| `--api_url/--api_key/--model` | `GLM_*` from `main/.env` | Generator/Reviewer/Narrator/global synthesis default to the same model |
| `--generator_*/--reviewer_*` | None | Override generator/reviewer credentials and model separately |

> Note: the agent's own CLI (`python main/agents/Mechanism_Agent/mechanism_generator_rank_aware.py`) defaults the DEG column
> names to DESeq2 style (`gene_id` / `log2FoldChange`) and uses hyphenated parameter names (`--top-n` etc.);
> when run via `run_Mechanism_Agent.py`, the runner overrides these to this project's column names (`gene` / `combined_logFC`).
> `--evidence_top_k` is deprecated (kept only for compatibility; passed values are ignored).

### 2.4 How to Run

```bash
# Minimal run (default RRA top-20, with Reviewer)
python run_Mechanism_Agent.py --output_name out/new --background input-clean-new/background.yaml

# Explicit scope
python run_Mechanism_Agent.py --output_name out/new --top_n 50
python run_Mechanism_Agent.py --output_name out/new --input_genes my_genes.csv
python run_Mechanism_Agent.py --output_name out/new --gene_ids BnaC04G0050900ZS,BnaC01G0240100ZS

# 0 LLM calls, validating batching only
python run_Mechanism_Agent.py --output_name out/new --dry_run

# Add global synthesis + disable the expression direction extension
python run_Mechanism_Agent.py --output_name out/new --global_synthesis --deg_table ""

# Disable the literature extension (offline environments / no literature support needed)
python run_Mechanism_Agent.py --output_name out/new --no_literature
```

Full pipeline: `run_pipeline.py --top_n 20` (also serving as Traceviz's `--top`).

## 3. Step-by-Step Analysis

### Stage 0: Preparation (`prepare_batches`)

1. **Read in and index**: `annotation_index` (annotations), `mapping_index` (gene→theme), `theme_index` (theme definitions),
   `parse_rank_entries` (`gene_rank.json`), `parse_rank_csv` (RRA ranks → `ranked_order`).
2. **rank_info loading**: from `stage2_final_ranking.csv` read each gene's six fields
   `rank / rank_evidence / rank_network / rank_expression / evidence_raw / network_degree`,
   stored in `config["_rank_info"]` for the centrality guarantee in 3.4.
3. **Theme scope slimming**: by default each gene keeps only its one theme with the highest `theme_confidence`
   (`reduce_mappings_to_top_conf`) — 6–7 full themes per 10 genes once pushed the reviewer payload to ~40KB, triggering empty GLM responses;
   disabled by `--no_reduce_top_theme`.
4. **Gene scope (`build_gene_universe`)**: see 2.2's choose-one-of-four; the universe is sorted by RRA rank when ranks are available,
   otherwise by descending final_score (both with gene_id as the tie-break, deterministic).
5. **Expression index (`load_expr_index_from_config` → `load_expression`)**: multiple DEG tables are aggregated per gene, producing per-gene
   `expr_status` (`consistent_up` / `consistent_down` / `partial` / `conflicting` / `missing`),
   `direction`, `usable_for_direction`, `basemean`, and `expression_level` (baseMean binned `high/mid/low` by quartiles over the
   full DEG table; `low` does not participate in direction calls; the dimension is auto-disabled when columns are absent).
   Genes with `|logFC|` below `--logfc_min` get `usable_for_direction=False` and the strength bin marked weak (the
   `expr_status` itself is unchanged); logFC strength is also binned strong≥2.0 / moderate≥1.0 / weak. Coverage is recorded and warned on when
   insufficient (ID namespace mismatch → `missing`).
6. **Undirected pair graph (`build_pair_graph`)**: PPI edges (≥ `--ppi_edge_min`; when the same gene pair repeats across themes, take the
   **max score**) + shared-theme edges (both genes share a theme and that gene-theme mapping's
   `confidence ≥ --shared_theme_conf_min` — using `final_mapping.json`'s mapping confidence, not theme_gene_pairs' theme_confidence);
   returns the adjacency table and two pair sets.
7. **Evidence graph (`build_evidence_graph`)**: nodes = universe genes + per-gene attribute/annotation evidence entries; edges = PPI ∪ shared-theme.
   - Node evidence IDs: `EV-G-<gene>-<FIELD>` (FIELD ∈ FUNC/GO/FAM/DOM/SUB/KEGG/PLT, defined by `EV_NODE_FIELDS`;
     every gene necessarily has `EV-G-<gene>-FLAGS` (regulator flags), plus `EV-G-<gene>-EXPR` when expression records exist);
   - Edge evidence IDs: `EV-PPI-<a>|<b>` (with score), `EV-THEME-<a>|<b>` (with the shared theme list);
   - `evidence_index` is **the sole legal set for citation validation**; `stats` records
     `n_nodes / n_edges / n_ppi_edges / n_theme_edges / n_evidence_items`.
8. **Directional clue mining (`mine_directional_clues`)**: for each undirected edge, tries four annotation clue categories **in both directions**
   (`independent=true`, the **only legal source** of directional edges):

   | Clue type | Source condition (regulator flag) | Target condition (annotation regex, searched in GO → Function → Domains → KEGG order) | relation hint |
   |---|---|---|---|
   | `annotation_ptm` | `protein_kinase` or `phosphatase` | phosphorylation / dephosphorylation / kinase activity | `phosphorylate` |
   | `annotation_ubiq` | `ubiquitin_ligase` | ubiquitination / proteasome / proteolytic | `ubiquitinate` |
   | `annotation_signal` | `hormone_signaling` | hormone-response GO terms (auxin/ABA/ethylene/JA/SA/GA/BR/CTK/SL) | `activate` |
   | `regex_tf` | `dna_binding_tf` | transcription-regulation GO terms (weak clue) | set by expression sign (same sign activate / opposite repress); `relation_hint=None` when signs unavailable |

   There is also an **expression sign combination clue** (`evidence_type="expression_sign"`, `independent=False`): when both sides are
   `usable_for_direction`, the same-sign/opposite-sign hint is recorded — **on its own this is not a directional source** (enforce rule d only
   accepts independent). Clue IDs are `CLUE-0001...`, also written into `evidence_index`.
9. **Regulator flag detection (`detect_regulator_flags`, six regulator categories)**: keyword regexes over the lowercased merged text of the
   `Family + Domains + GO + Subcellular` four fields (**Function is deliberately excluded**, keeping the Reviewer's evidence surface disjoint from
   the Generator's); any pattern hit sets the flag, and results are returned in alphabetical order. The dataset carries only GO term **names**
   (no GO IDs), so everything is text matching. The six flags and their exact match patterns (verbatim `REGULATOR_PATTERNS` regexes):

   | flag | Match patterns (regex, case-insensitive) |
   |---|---|
   | `dna_binding_tf` | TF family word-boundary matches: MYB / WRKY / NAC / bHLH / AP2 / ERF / bZIP / HSF / TCP / DOF / GZ / GATA; "transcription factor", "DNA-binding", "sequence-specific DNA" |
   | `protein_kinase` | "protein kinase", "kinase domain", Ser/Thr(eonine) kinase, "receptor kinase" |
   | `phosphatase` | "phosphatase" |
   | `ubiquitin_ligase` | F-box, RING (finger/type/domain all accepted), U-box, "ubiquitin-protein ligase", "E3 ligase" |
   | `chromatin_modifier` | "chromatin", histone acetyl/methyl/deacetyl, "chromodomain", "romodomain" (word boundaries) |
   | `hormone_signaling` | auxin / abscisic / ABA / ethylene / jasmonat\* / salicylic / gibberell\* / brassinosteroid / cytokinin / strigolactone / "response to …hormone" |

   The flags are used in four places: ① the **source condition** of `mine_directional_clues` (see the step-8 clue table; `hormone_signaling`
   is additionally the exclusive source condition of the signal clue, `CLUE_SIGNAL_SOURCE_FLAGS`); ② the source-flag requirement of
   **R4 / enforce rule e** (`RELATION_SOURCE_FLAGS`: activate/repress→`dna_binding_tf`; phosphorylate→
   `protein_kinase` or `phosphatase`; ubiquitinate→`ubiquitin_ligase`; `chromatin_modifier` corresponds to
   no relation requirement); ③ the `regulator_flags` field of Reviewer facts (the basis of R4 review); ④ the evidence graph
   node entry `EV-G-<gene>-FLAGS` (every gene necessarily has it).
10. **Literature extension (`run_literature_stage`; disabled by `--no_literature`, skipped by `--dry_run`)**: per-gene concurrent
    (`--lit_workers`, default 4) execution of "cache-first retrieval → LLM filtering → LLM summarization → persist cache", never throwing:
    - **Retrieval (`retrieve_gene_papers`)**: merges Europe PMC / PubMed / OpenAlex / Crossref four sources,
      **ladder hit pool ∪ bare-symbol pool** — the ladder query goes "exact gene ID → symbol+species" (the first level with ≥1 hit wins;
      only the precise sources EPMC/PubMed decide); regardless of ladder hits, **bare-symbol queries (no species constraint, both the
      `BnaXxx` and the `Bna`-stripped `Xxx` forms) are unconditionally merged into the same pool** across all four sources (recorded via
      `via_bare_symbol`), so cross-species same-symbol ortholog literature enters and the filtering layer's `homolog_match` vets it. Pool merging uses
      cross-source dedup keys (PMID → DOI → title word sets) + **preprint→published-version merging** (title word-set containment ≥0.6 and matching
      years keep only the published version), capped at `LIT_CACHE_HARD_CAP=60` (retrieval safety cap `LIT_POOL_HARD_CAP=50`); when all yield 0 hits, a
      fuzzy-source fallback runs (OpenAlex → Crossref, with a local boolean safeguard). **Three-tier symbol resolution chain** (covering the 307 table ∪
      crop table = 317 species):
      L1 local `gene-info/<taxid>.csv` (UniProt export) → L2 the rapeseed ZS11 special-case table (same rules for `display_id`) →
      L3 online chain mygene (with entrezgene uid round-trip validation) → UniProt dual queries → KEGG; symbols pass strict locus echo-back/
      protein-name validation; resolution results are cached in `00_literature/_ladder_hits.json` and per-gene caches. NCBI calls are
      globally rate-limited (3 req/s without a key, 10/s with `--ncbi_api_key`); the HTTP layer retries 429s with exponential backoff
      (`LIT_GET_MAX_TRIES=6`). Retrieval recalls only by the gene itself (ID/symbol), with no phenotype constraints — phenotype relevance is
      left entirely to the filtering layer (ANDing phenotype words into the query would empty the pool prematurely; recall and precision are layered).
    - **LLM filtering (`LIT_FILTER_SYSTEM`)**: judges per paper **seven booleans + one classification field**, `LIT_FILTER_CHUNK=6` papers per call;
      selected is recomputed by a local rule (`_lit_filter_selected`, distrusting the LLM's own selection). The seven boolean criteria (early
      versions judged only the first four booleans — annotation_match / gokegg_match / phenotype_discussed / phenotype_match, i.e. "four Boolean
      relevance criteria"; `homolog_match` is the fifth boolean and `is_review`/`phenotype_other` the sixth/seventh, evolved version by version):

      | Criterion | Meaning |
      |---|---|
      | `annotation_match` | The paper reports specific experimental/functional results for **this gene itself** (same species, same symbol or same gene ID); merely being consistent with Function annotation themes, or appearing only in a family-level survey, does **not** count |
      | `homolog_match` | The paper's **primary subject** is a homolog/ortholog of this gene in another species — same symbol (e.g. Arabidopsis WRKY40 for BnaWRKY40) or an explicit homology statement, and studied in depth (not a passing mention); true only when the homolog's functional/regulatory findings can reasonably transfer to this gene |
      | `gokegg_match` | The functions/processes/pathways mentioned in the abstract match this gene's GO/KEGG annotations; homolog papers are judged by **homologized annotations** (function conserved across homologs); when no GO/KEGG is supplied, judged by Function annotation instead |
      | `phenotype_discussed` | Whether the abstract discusses the experiment's phenotype context (traits/stresses listed in `phenotype_terms`) |
      | `phenotype_match` | The abstract links this gene (or its homolog) to that phenotype context |
      | `phenotype_other` | The paper's **main-line** experimental phenotype is a clearly different, unrelated agronomic trait (e.g. the experiment studies sclerotinia resistance while the paper studies branching angle/plant height/flowering time/fruit quality/nitrogen use…); pure molecular-mechanism papers and papers on other diseases/stresses are false |
      | `is_review` | The paper is a family/field review·survey·meta-analysis (typical signals: title/abstract containing "review", "research progress", "advances in", "genome-wide identification of the … family"), with no new primary experimental data |
      | `phenotype_relation` (classification) | Three-way classification by **phenotype similarity**: `direct` = directly studies/links the target phenotype itself (e.g. sclerotinia/stem rot resistance); `indirect` = the main-line experimental phenotype is of the **same class** as the target (the target class is first determined from phenotype_terms; sclerotinia = fungal disease → only other fungal diseases count: gray mold, Fusarium wilt, powdery mildew, rust, etc.; viral/bacterial diseases, abiotic stresses, and hormone/developmental traits are judged none even if defense-related); `none` = the rest (pure molecular mechanisms — binding/expression regulation/protein complexes/protein stability, hormone-developmental phenotypes, abiotic stress, diseases of different pathogen types) |

      **Selection rule (all must hold to be selected)**:
      (a) gene dimension = `annotation_match` **or** `homolog_match`; **and** (b) `gokegg_match`;
      **and** (c) `is_review` = false (reviews are a one-vote veto); **and** (d) `phenotype_other` = false
      (unrelated traits are a one-vote veto); **and** (e) `phenotype_relation` ∈ {direct, indirect}
      (`none` is a one-vote veto — however deep the mechanism, it is not selected); **and** (f) `phenotype_discussed` = false
      **or** `phenotype_match` = true. The validator (`validate_lit_filter`) requires all seven booleans +
      the classification field per paper (any missing triggers a retry).
    - **LLM summarization (`LITERATURE_SYSTEM`)**: produces only for selected papers a ≤150-word English abstract + regulatory_findings +
      phenotype_relevance + pmids; if the summarizer recognizes not a single PMID (`summary.pmids` empty) → the literature is judged unrelated to the
      gene and does not enter mechanism generation.
    - **Evidence merge (`add_literature_evidence`)**: one `EV-LIT-<gene>` per gene (kind=literature,
      text truncated to 600 characters) written into `evidence_index` and appended to the node's `evidence_ids` — automatically admitted to the citation
      whitelist. **The directional-edge rule is unchanged**: direction still requires independent CLUE-* clues; literature supports only undirected
      edges/rationale.
    - **Cache `00_literature/<gene>.json` (schema=`LIT_CACHE_SCHEMA`=11) + `literature_summary.json`
      + `_ladder_hits.json`**: cache-first (even 0-hit runs write a `zero_hit` marker to avoid re-querying; only a symbol change with 0 hits
      re-queries); retrieval results, filter judgments, and summaries are layered caches — any change to paper fingerprints / the filter model / the
      summary model redoes only that layer (schema 11 introduced the seven booleans + classification and same-class phenotype constraints; old caches are
      re-vetted wholesale). When the output is cleared, this directory is automatically moved out and back.
    - **Degradation**: failure in any of retrieval/filtering/summarization → that gene gets `no_literature` (reason recorded in statistics) and the
      pipeline proceeds; catastrophic top-level failures are logged and return empty.
11. **Batching (`build_batches`)**:
    - **cohort mode** (`force_cohort=explicit_scope`): all genes as one cohort sliding window
      (`step = batch_size - overlap`), guaranteeing pairwise relations can be generated, with no effects-only batches;
    - **component mode** (default): sliding windows over connected components; fragments <3 genes are merged into `effects_only=True` batches
      (only gene→phenotype effects, no inter-gene relations).
    - Batch IDs `B01, B02, ...`; within-batch ordering by `(-final_score, gene_id)`.
12. **Per-batch evidence slicing**: each batch carries `_annotations` (**only Function text and Gene Names short symbols**,
    Function truncated at `GEN_FIELD_CHARS=400`, information-poor principle), `_annotations_full`, `_expr`, `_ev_edges`
    (within-batch undirected associations), `_ev_clues`, `_ev_clue_pairs_independent`, `_ev_ids` (the full set of legal citation IDs for this batch,
    used to strip hallucinated citations), `_rra_rank` (gene→RRA rank mapping, for the payload `rra_rank` field and rank-aware
    evidence truncation). Batch definitions are persisted to `batches/batch_<Bxx>.json`.

`--dry_run` stops here (0 LLM calls); `--deg_table ""` disables DEG explicitly; when the PPI output directory is missing (e.g. the pipeline ran
`--skip_ppi`), edge building automatically degrades to shared-theme associations (note the agent/runner itself has **no** `--skip_ppi` parameter).

### Stage 1: `01_generator` — Generator (schema v2, edges first, prose second)

- **Payload (`build_generator_payload`)**: experiment background (including phenotype) + task_scope (max_relations = 2×batch gene count) +
  per-gene Function text and Gene Names short symbols + **`rra_rank` (RRA rank, 1 = highest priority)** +
  expression qualifiers (direction/level/status/usable) + mapped themes (by default only the highest-confidence theme) +
  evidence graph slices (`cap_pair_evidence` truncates to `--pair_evidence_max`: PPI pairs by descending score, theme pairs by descending shared-theme
  count, **ties broken by ascending sum of the two genes' RRA ranks** — top gene pairs always stay in the LLM's view; plus a **quota guarantee**:
  each of the batch's RRA top-5 genes gets at least `MIN_TOP_VISIBLE=2` slots; when short, the gene's strongest candidate pair is swapped in and the
  weakest pair containing no top-5 gene is swapped out) + clue list (`clue_payload_rows`: independent first, **ties broken by ascending sum of the
  two genes' RRA ranks**, capped at 2×pair_evidence_max).
- **Hard constraints (prompt)**:
  - Both ends of every edge must be genes of this batch; no genes outside the scope may be mentioned;
  - **Directional edges** (activate/repress/phosphorylate/ubiquitinate) **may appear only on gene pairs with `independent=true` clues**,
    and must follow the clue's relation and source→target direction;
  - Every edge **must cite at least one legal evidence ID** (CLUE-* and/or EV-*); edges without citations are illegal;
  - **Rank priority**: each gene entry carries `rra_rank` (1 = highest) — the network must be **anchored on the highest-ranked genes**,
    which must be the most-connected central hubs; edge selection prioritizes better-ranked gene pairs, with worse-ranked genes on the periphery;
  - activate/repress require consistent expression direction (same sign activate / opposite repress); if either gene has
    `usable_for_direction=false` or status `conflicting`/`missing`, that pair may only use `undirected`;
  - PPI is a computational prediction and **must not be described as experimentally validated**; no external pathways, homologous genes, other species'
    genes, or any reference outside the payload may be cited.
  - **Literature citations (when the literature extension is on)**: gene entries may carry `literature_summary` (EV-LIT-<gene>) — that ID may be cited
    to add evidence to **undirected edges** or support rationale (phrased as "reported in the literature"); **literature never supports direction**;
    directional edges still require an independent CLUE-* citation for that gene pair.
- **Validator (`validate_generator_edges`)**: normalizes via `normalize_edge_entry` (relations outside `RELATION_ENUM` fall back to undirected;
  empty genes, `source==target`, and out-of-batch genes are dropped directly);
  evidence-free citations / hallucinated citations / clueless directional edges are removed one by one into `rejected_edges`; "having independent clues
  yet 0 compliant edges" raises and retries the whole batch; missing/non-list `edges` raises (`draft_passage` being an empty string does not raise and
  does not trigger a retry).
  Within-batch same-pair **dedup-keep-strongest does not happen in the validator**; it happens in stage 3's `assemble_network`.
- **Concurrency**: `ThreadPoolExecutor(max_workers=generator_workers)`; failed batches are recorded in
  `errors/generator_batch_<Bxx>.json` with `parsed_response` saved for debugging.
- **Output**: `01_generator/batch_<Bxx>.json` (`batch_id / edges / draft_passage / rejected_edges`).

### Stage 2: `02_review` — Reviewer + Local Hard Validation

**Reviewer (information-asymmetric review)**

- **Facts (`build_reviewer_facts`)**: per gene, the annotation classes the Generator **never saw**: GO terms, Family,
  Domains, Subcellular, Planteome traits (with TO/PO/PATO term regex extraction), KEGG pathways, plus the derived
  regulator flags, full expression detail, and `rank_category` (a category field from gene_rank.json, not the rank); fields truncated at
  `REV_FIELD_CHARS=400`. `directional_clues` are given to both sides (they are pipeline hard constraints, not assumption sources).
- **Review rules (prompt, `REVIEWER_SYSTEM_BASE`, six rules total, numbered R1–R6 consecutively)**: the Reviewer audits edge by edge,
  returning `"pass"` (relation and direction both annotation-supported) or `"revise"` (relation wrong, exaggerated, or unsupported — fix by
  demoting to `undirected`, setting `hedged=true`, or removing illegal evidence citations), and marks the violated rule number in `issues`
  (e.g. `R4`). Details:
  - **R1 (phenotype causality needs annotation support)**: phenotype/causal interpretations must be supported by the gene's GO term, Planteome
    trait term, or KEGG pathway; otherwise the edge's rationale must stay hypothetical ("may contribute to"),
    **not** assertive ("confers resistance").
  - **R2 (annotation explainability of directional edges)**: directional edges must be explainable in annotation evidence — any one of four anchor
    types suffices: shared KEGG pathway, complementary GO molecular functions, consistent subcellular localization, or domain-level support
    (e.g. a kinase domain paired with phosphorylation-related terms); when annotations provide no such support, revise to `undirected`.
  - **R3 (PPI checked for plausibility only, not truth)**: PPI pairs in the draft are computational predictions; the Reviewer **has no** interaction
    data — it must not confirm or deny the prediction itself, only check whether the two genes' annotations make the association plausible; and an edge
    must never be described as "experimentally validated".
  - **R4 (directional-edge sources need matching regulator flags)**: the source gene of a directional edge must carry the regulator flag matching the
    relation: activate/repress → `dna_binding_tf`; phosphorylate → `protein_kinase` or
    `phosphatase`; ubiquitinate → `ubiquitin_ligase`; otherwise revise to `undirected`.
  - **R5 (no external entities)**: no unprovided genes, pathways, phenotypes, or references may be introduced.
  - **R6 (expression direction consistency, `REVIEWER_RULE_R6`, injected only with DEG data)**: asserting "A activates B" requires both
    A and B `usable_for_direction=true` and `A.direction == B.direction`; asserting "A represses B" requires both usable and directions
    **different**. If either gene has `expr_status="conflicting"`, `usable_for_direction=false`, or `expression_level` low (low baseMean),
    revise to `undirected` and mark the issue
    `expression_conflicting`. **R6 only constrains activate/repress (transcriptional) edges, not phosphorylate/ubiquitinate (protein-level)
    edges — mRNA levels do not constrain PTMs.**
  - **Injection mechanism (`reviewer_system()`)**: when `expression_enabled=False` (no DEG data), prompt =
    `REVIEWER_SYSTEM_BASE + REVIEWER_RETURN_SPEC` (no R6); with DEG data, `REVIEWER_RULE_R6` is appended between the two.
- **Authority**: may only modify/delete edges (demote relations, add `hedged`, remove illegal citations), **may not add new gene pairs, may not
  upgrade undirected to directional, may not change an edge's genes** (the validator forcibly demotes upgraded edges and marks `upgraded_direction_rejected`).
- **Validator (`validate_reviewer_edges`)**: new gene pairs dropped, verdict normalized to `pass`/`revise`, empty edges treated as a skipped review
  and raise for retry.

**Local hard validation (`enforce_edges`, five rules, pure code, no LLM, in-place demotion with logging)**

| Rule | Trigger condition | Action |
|---|---|---|
| **a** `foreign_gene` | source/target not in the batch gene set | drop the whole edge (normalization stage) |
| **b** `phantom_evidence` | cited ID not in the evidence graph (`_ev_ids`) | remove the hallucinated citation; if nothing remains → demote to `undirected` |
| **c** `sign_inconsistent` | activate/repress contradicts the logFC signs | demote to `undirected` |
| **d** `no_directional_clue` | directional given without an independent clue for the pair | demote to `undirected` |
| **e** `R4_source_flag_missing` | source lacks the regulator flag required by the relation | demote to `undirected` |
| (extra) `expression_unusable` | both genes have expression records and either is unusable (low expression/sign conflict) | demote to `undirected` |

Violating edges are forced to `relation="undirected"`, `verdict="revise"`, with `issues` (deduplicated) and a revision note appended.
Violation counts and per-rule distributions are written to `02_review/edge_enforcement.json` (`n_violations` / `by_rule` / `per_batch` /
`violations`), plus `02_review/review_issues.md` (the list of revised assertions, human-readable).

**Failure fallback**: batches where the Generator succeeded but the Reviewer failed fall back to the **Generator edges (passed once through
enforce)** and are marked `review_failed; generator edges kept` (no results lost). With `--no_review`, all edges are marked `verdict="pass"`
directly and then pass through enforce, with `review_notes="review_skipped"`.

**Output**: `02_review/batch_<Bxx>_reviewer.json` (revised edge table + `review_notes`).

### Stage 3: `03_final` — Cross-Batch Network Assembly + Rank-Aware Centrality + Internal Evidence Tiering + Narrator

**Cross-batch assembly (`assemble_network`)**

- Inputs = each batch's reviewed edges (batches that fell back to Generator edges after review failure are also accepted, judged by the presence of `edges`);
- Bucketed by `normalize_relation_key(source, target)` (undirected normalization, lexicographic):
  - **Same pair, same relation, same direction** → dedup **keep strongest** (merging `batches` sources and `evidence` citations);
  - **Same pair with multiple distinct directional relations** → treated as a **conflict**; one is kept adjudicated by (evidence source count, review
    `pass`, citation count), the rest recorded in `conflicts` (adjudication records written to `network_summary.json`).
- **S0–S3 internal evidence tiering** (`edge_evidence_sources`, **counting only pipeline-internal evidence sources**, traceable throughout):

  | tier | Meaning |
  |---|---|
  | `S3` | All three sources present: independent clue (`clue`) + PPI/shared-theme association (`association`) + expression sign agreement (`expression`) |
  | `S2` | Any two sources |
  | `S1` | Single source (in practice only "clue alone"; expression alone is not a directional source) |
  | `S0` | `undirected` (association only) |

  When expression-level tiering is available, the `expression` source requires at least one side `high`; without that dimension it falls back to
  "agreement alone grants the source".
- `logfc_consistency` = `consistent` / `inconsistent` / `not_applicable` (PTM-type edges are not constrained by mRNA).

**Rank-aware post-processing (`_ensure_top_rank_centrality`, top-3 anchor version)**

Runs when `rank_info` is non-empty: the goal is upgraded from "the rank-1 gene has the highest degree" to "**the genes ranked in the RRA top
`top_k=3` are the most-connected hubs network-wide, with degrees strictly decreasing by rank (rank-1 highest)**". Three fixes/improvements over the
old version:

- **Covers the top-3 anchors** (no longer only rank-1); anchors = the first 3 of the universe sorted ascending by RRA rank (rank-less genes last,
  gene id as tie-break);
- **Candidate pool = the entire universe** (the old version was limited to the other 9 genes of the top-10 — when the original hub's degree was high
  and the required extra edges > 9, the candidate pool would inevitably run out, breaking the fallback);
- **Target degrees decrease by rank**; each anchor's target is computed under three constraints: floor = `max(pre-boost max non-anchor degree
  snapshot non_anchor_max0, current degree of lower-ranked anchors) + 1` (fixes inversion); formula target =
  `non_anchor_max0 + (k-1) + (k-i)` (k-1 reserves headroom for non-anchors raised by anchor boosts; k-i guarantees decreasing anchors);
  ceiling = strictly below the previous anchor's actual degree. When generation already made the top genes natural hubs (formula target below the
  status quo) **no edges are added**; candidate genes skip already-connected pairs and genes whose degree has reached `max_degree` (the boost should
  not turn non-anchors into hubs too).

Virtual edge fields unchanged: `relation="undirected"`, `tier="S0"`, `evidence_types=["rank_boost"]`,
`evidence=["RANK_BOOST"]`, `verdict="pass"`, `hedged=true`, `batches=["rank_boost"]`. RANK_BOOST edges **count toward degrees**:
hubs top10 and module partitioning are both computed after this post-processing, so the rank-1 gene often tops the hub list. This function is only the
**final backstop** — the generation side already centers high-ranked genes via the payload's `rra_rank` field + rank-aware evidence truncation
(see Section 6).

**Module partitioning (`network_modules`)**: modules are the **undirected connected components** of the final network, renumbered `M01, M02, ...`
after sorting by `(-edge count, module_id)`; each module records `genes` and `edge_indices`.

**Persistence**: `03_final/directed_network.tsv` + `network_summary.json` (stats / conflicts / hubs top10 / modules).

**Narrator (narrativization)**

- For each module with edges it calls the LLM (`build_narrator_payload`, reusing the `generator_workers` thread pool for cross-module concurrency):
  input is the module genes' Function + expression directions + all the module's edges' relation / tier / evidence
  (when the literature extension is on, additionally each gene's `literature_summary` + PMIDs).
- **Hard constraints (prompt)**: every directional statement **must correspond to a provided edge** ("A activates B" may be written only when an
  `A→B relation=activate` edge exists); never invent directions, gene pairs, or relations; S1 edges must be hedged
  ("may activate" / "is predicted to"), S2/S3 may be stated directly, S0 may only be described as an association; edges with
  `edge_class="rank_guidance"` (RANK_BOOST structural boost edges) **have no evidence support and must not be used to attribute any mechanism/shared
  function/shared biology** — mechanistic reasoning may only be built on `edge_class="evidence_backed"` edges, and such connections may only be
  mentioned as topology-maintaining links ("connected to keep the top-ranked gene central"); only this module's genes may be mentioned;
  phenotype causality stays hypothetical; no external pathways/other species' genes may be cited.
- **Literature background (when the literature extension is on)**: literature findings may appear only as **passive/reported background**
  ("X has been reported to be induced under low oxygen", attributed by PMID); active directional statements still map only to network edges, and literature
  findings must not be stated as edges of this network.
- **Overreach feedback rewrite**: the payload may carry `corrections_required` (statements flagged as overreach in the previous round); the model
  **fixes only those statements**. The validator `check_text_against_edges` uses `extract_directional_triples` (supporting alias indexes, passive-voice
  skipping, subject/object window `TRIPLE_MAX_WINDOW=120` characters, and conservatively skipping a pair when other gene mentions flank the verb) to
  extract triples and compare against the edge table; overreach triggers a retry with feedback,
  **up to 3 rounds** (at temperature 0, pure retries would loop forever; feedback is the only route to convergence); after 3 failed rounds the module is
  recorded in `errors/narrator_<Mix>.json` and its narration is skipped (**the network is unaffected**, as are other modules).
- **Final text** = module paragraphs concatenated in module order; **draft text** = each batch's `draft_passage` concatenated
  (written to `mechanism_text.md` for comparison).
- Network edges are converted into claims-view pseudo-assertions (`RELATION_SUMMARY_VERB` verbs) before entering the expression audit.

**Expression direction audit (`run_expression_audit`, local, no LLM)**: for each activate/repress edge it independently recomputes sign
consistency, tallying `n_claims_audited` / `n_inconsistent` / `verdict_counts`, and merges each gene's INCONSISTENT count into
`gene_pass_revise_evidence.csv`; `03_final/expression_audit.json` is written only when DEG data exists.

### Stage 4: `04_global` — Optional Pass 2 Global Synthesis

- When modules are non-empty it writes `04_global/module_summaries.json`: per module a **deterministic** summary generated by
  `build_module_summary` (member genes, edge counts, tier distribution, top-3 hubs, themes, etc., plus `n_rank_guidance` — the module's count of
  rank_guidance structural boost edges). A zero-edge network → no modules → neither the file nor the 04_global directory is written.
- With `--global_synthesis` and ≥2 modules, the module summaries (**not the full texts** — scale ∝ module count, not gene count) +
  the network-wide tier distribution (`tier_totals`) + the background are fed to one Generator call (model from `--synthesis_model`, defaulting to
  `--model`) to produce a 2-4 paragraph cross-module narrative (module/hub upstream-downstream, pathway convergence, feed-forward patterns), which must
  preserve tier wording; rank_guidance edges may only be treated as **topological scaffolding**, never as mechanistic evidence; writes
  `global_narrative.json` / `.md`.
- Failures are only logged to `errors/global_synthesis.json`, **without affecting the primary products**.

## 4. LLM Call Infrastructure (`call_json_llm`)

- **Request**: `POST {api_url}/chat/completions`, `temperature=0`, `max_tokens=16384`, per-attempt timeout 300s,
  `response_format={"type":"json_object"}`; `extract_json()` tolerates ```json fences and brace extraction.
- **Thinking control** (disabled by default to guarantee deterministic JSON): deepseek → `extra_body={"thinking":{"type":"disabled"}}`;
  bigmodel/glm → `request["thinking"]={"type":"disabled"}`; kimi/moonshot → same as GLM plus forced
  `temperature=0.6` (1.0 when `--thinking` is on). With `--thinking` on, GLM/Kimi use `budget_tokens=65536` and
  `max_tokens=98304`.
- **Retries**: up to **8**; HTTP 429 backs off `30 + attempt×20 + jitter(0,15)` seconds (spreading out thundering herds), other errors back off
  exponentially `2^attempt + jitter(0,1.5)` seconds; empty content, JSON parse failures, and validator raises all count as failures and retry.
  **No response caching** (every run makes real calls).
- **Call sites**: Generator (edge proposal + draft), Reviewer (per-edge audit), Narrator (module narration, reusing the generator model
  configuration), GlobalSynthesis (`--synthesis_model` may specify separately); when the literature extension is on, two more —
  LitFilter (per-paper relevance filtering, `LIT_FILTER_CHUNK=6` papers per call) and LitSummary (per-gene summaries, model from
  `--literature_model`, defaulting to `--model`) — both reusing `call_json_llm`'s retries and validator; when retries are exhausted the gene degrades
  to `no_literature` (reason recorded in statistics) without blocking the pipeline.

## 5. Output Artifacts

```
Mechanism_Agent/
├── 00_literature/                       literature extension cache (absent with --no_literature)
│   ├── <gene>.json                      per gene: retrieved paper pool + seven-boolean/classification judgments + summary (layered cache, schema=11)
│   ├── _ladder_hits.json                retrieval provenance: ladder hit queries / bare-symbol merge counts / preprint merge counts
│   └── literature_summary.json          merged summary: model + stats (coverage/retrieved/retained/four-source contributions) + per-gene detail
├── 00_evidence/evidence_graph.json      evidence graph (nodes / edges / clues / literature / stats / clue_stats) + schema_version
├── 01_generator/batch_<Bxx>.json        Generator edge hypotheses + draft_passage + rejected_edges
├── 02_review/
│   ├── batch_<Bxx>_reviewer.json        Reviewer revised edge table + review_notes
│   ├── edge_enforcement.json            edge-level hard validation report (n_violations / by_rule / per_batch / violations)
│   └── review_issues.md                 list of revised assertions
├── 03_final/
│   ├── directed_network.tsv             ★primary product: directed regulatory network with per-edge evidence (including RANK_BOOST edges)
│   ├── network_summary.json             network stats + conflict adjudication + top10 hubs + module membership table
│   ├── mechanism_text.{json,txt,md}     final mechanism text (.md includes the "Generator draft vs Narrator final" comparison)
│   ├── narration_M<nn>.json             each module's raw Narrator output (including feedback rounds)
│   ├── gene_pass_revise.json            per-gene pass/revise statistics + involved assertions
│   ├── gene_pass_revise_evidence.csv    per-gene verdicts + all evidence columns (31 columns, sorted by descending final_score)
│   ├── relations.tsv                    claims-view undirected comparison edge table (importable into Cytoscape)
│   └── expression_audit.json            local direction-consistency audit (present only with DEG data)
├── 04_global/{module_summaries.json, global_narrative.json/.md}
├── batches/batch_<Bxx>.json             batch definitions + local evidence (including expression aggregation detail, not sent to the LLM)
├── errors/                              LLM call failure records (normally empty)
├── run_manifest.json                    run manifest
├── overview.md                          human-readable entry point: mechanism text + pass/revise table + quality diagnostics
└── README.md                            directory description
```

### `03_final/directed_network.tsv` Column Descriptions

| Column | Meaning |
|---|---|
| `source` / `target` | The two gene IDs of the directed edge (`undirected` edges stored lexicographically) |
| `relation` | `activate` / `repress` / `phosphorylate` / `ubiquitinate` / `undirected` |
| `tier` | S0–S3 internal evidence tier (S0=undirected, S1=single source, S2=two sources, S3=three sources) |
| `evidence_types` | Evidence sources hit (`clue` / `association` / `expression` / `rank_boost`, semicolon-separated) |
| `evidence_ids` | All evidence IDs supporting the edge (EV-* / CLUE-* / RANK_BOOST, traceable via `00_evidence`) |
| `logfc_consistency` | `consistent` / `inconsistent` / `not_applicable` (PTM-type edges are not constrained by mRNA) |
| `verdict` | `pass` / `revise` (revise = demoted/revised by the Reviewer or local hard validation) |
| `hedged` | Whether weakened wording is required (`true`/`false`) |

The edge table is written sorted by `(source, target, relation)` (deterministic).

### `run_manifest.json` Key Fields

- **Selection and configuration**: `background_file` / `phenotype_source` / `phenotype_terms` / `analysis_scope` /
  `explicit_scope` / `degraded_input` / `n_universe_genes` / `n_batches` / `batch_size` / `batch_overlap` /
  `ppi_edge_min`; with `--top_families`, additionally the family composition table;
- **Evidence and clues**: `evidence_graph` (`stats`), `directional_clues` (`stats`);
- **Literature**: `literature` (`enabled` / `model` / when enabled: `n_genes_universe` / `n_genes_with_lit` /
  `n_papers_retrieved_total` / `n_papers_kept_total` / `source_counts` / `per_gene`);
- **Network**: `network` (`n_edges` / `n_directional` / `tier_distribution` / `relation_distribution` /
  `n_conflicts` / `n_modules` / `n_narrated_modules` / `n_pass` / `n_revise`);
- **Quality control**: `edge_enforcement` (`n_violations` / `by_rule`), `quality` (`n_edges` / `n_directional` /
  `tier_distribution` / **`n_text_triples` / `n_beyond_network` (target is always 0)**);
- **LLM and concurrency**: `generator_model` / `reviewer_model` / `review_enabled` / workers;
- **Expression** (with DEG data): coverage, `status_counts` / `level_counts` / `audit`;
- `schema_version = "gene-regulatory-network-v2"`.

## 6. The Precise Boundaries of Rank-Awareness

Rank information plays **five roles** in the code:

1. **Determines the analysis scope**: `--top_n` takes the first N of `ranked_order` (ascending RRA rank); the CSV missing falls back to final_score
   ordering; the universe is internally sorted by rank, affecting within-batch gene order;
2. **Loads `rank_info`**: six fields (rank / three leg ranks / evidence_raw / network_degree) stored in config;
   batch preparation also writes ranks into `batch["_rra_rank"]` for the payload and evidence truncation;
3. **Generator prompt injection**: each gene entry carries the `rra_rank` field (1 = highest priority), and the system prompt hard-codes the
   **"Rank priority" constraint** — the network must be anchored on the highest-ranked genes (they must be the most-connected central hubs),
   edge selection prioritizes better-ranked pairs, and worse-ranked genes sit on the periphery;
4. **Rank-aware evidence truncation** (two levels on the payload side): `cap_pair_evidence` adds **RRA rank-sum tie-breaking** on top of the primary
   sort "PPI score descending / shared-theme count descending" (pairs with smaller rank sums kept first), plus a **quota guarantee** — each of the
   batch's RRA top-5 genes gets at least `MIN_TOP_VISIBLE=2` evidence slots (when short, the gene's strongest candidate pair is swapped in and the weakest
   pair containing no top-5 gene is swapped out; pure score truncation once kept the rank-1 gene's 0.984 PPI pairs entirely out of the window, leaving the
   LLM blind to the top gene);
   `clue_payload_rows` likewise sorts clues independent-first + ascending rank sum (previously alphabetical by gene pair, biased toward alphabetically
   smaller genes);
5. **`_ensure_top_rank_centrality` post-processing backstop**: guarantees the RRA top-3 genes are the network's highest-degree hubs, strictly
   decreasing by rank (RANK_BOOST virtual edges; candidate pool is the entire universe, see Section 3.4).

Downstream consistency: RANK_BOOST edges are marked `edge_class="rank_guidance"` in the Narrator payload (mechanistic reasoning may only be built on
`evidence_backed` edges), and module summaries carry the `n_rank_guidance` count. **The rank numbers themselves do not enter** Reviewer facts
(only a `rank_category` category field, the category column of gene_rank.json rather than the rank) or the Narrator's gene entries; nor do they
dynamically adjust PPI/theme thresholds. The `mechanism_rank_based_plan.md` design draft's "rank-tiered dynamic thresholds (rank 1-5 ppi_min=0.3 →
rank 20+ 0.6)" and "`--rank-aware`/`--rank-boost-*` CLI parameters" remain **unimplemented** (prompt injection and evidence truncation are
implemented; the code is authoritative).

## 7. External Dependencies

| Dependency | Purpose |
|---|---|
| **GLM LLM API** (`GLM_BASE_URL` / `GLM_API_KEY` / `GLM_MODEL_NAME` from `main/.env`) | Generator / Reviewer / Narrator / global synthesis / literature filtering and summarization; OpenAI-compatible interface; retries and thinking control in Section 4 |
| **Upstream pipeline local outputs** | BioTheme (Thememiner / annotations / final_mapping / theme_gene_pairs) + GenePrioritizer (gene_rank / PPI edge table / stage2_final_ranking) |
| **Literature APIs (optional, disabled by `--no_literature`)** | Europe PMC REST / PubMed E-utilities (`--ncbi_api_key` raises the rate limit) / OpenAlex / Crossref, requires internet access; per-gene retrieval + cross-source dedup, automatic degradation on failure |
| **DEG differential table** (optional) | Expression direction extension + local direction-consistency audit |
| **Python libraries** | `requests` (agent itself); the runner additionally uses `python-dotenv` |
| **R (optional)** | `plot_network_simple.R` network visualization: dplyr + ggplot2 + jsonlite (officer for PPTX), reads `03_final/directed_network.tsv` + `evidence_graph.json` + `network_summary.json` + `stage2_final_ranking.csv`; node fill color = the gene's top-confidence theme, gene labels supplemented with ZS11 symbol and chromosome; outputs PNG + PPTX |

**Prerequisites**: `<output_name>` must already contain BioTheme_Agent and GenePrioritizer_Agent results
(run `run_BioTheme_Agent.py` + `run_GenePrioritizer_Agent.py` first).

## 8. Key Conventions at a Glance

- **The only legal source of directional edges** is annotation clues (`independent=true`) + expression sign consistency; PPI/shared-theme provide only
  undirected associations and are **never directional evidence**; literature (EV-LIT-*) likewise **supports only undirected edges/rationale**, never
  supplying directional evidence;
  RANK_BOOST edges are also `undirected`/S0, affecting only centrality and carrying no regulatory meaning — in the Narrator/global synthesis they may
  only be mentioned as topological scaffolding (`rank_guidance` edge class), never used to attribute mechanisms;
- **Text ⊆ network**: every directional assertion in the mechanism text must correspond to an edge in the network (hard validation; overreach triggers a
  feedback rewrite; after 3 rounds the module has no narrative but the network is kept);
- **S tiers count only internal evidence sources**, independent of external databases, traceable throughout via `00_evidence/evidence_graph.json`;
- **All PPI are computational predictions**; no output may describe them as experimentally validated (Generator R3 / Reviewer R3 dual constraints);
- **Datasets with empty Planteome**: all phenotype/disease-resistance associations are phrased hypothetically ("may contribute to"), guaranteed by
  Reviewer R1;
- **Determinism**: thinking disabled and temperature=0 by default; within-batch ordering, dedup, conflict adjudication, and module numbering all have
  explicit tie-break keys; but LLM outputs themselves are not cached — reruns call again.
- **`--dry_run`** is a full stage-0 rehearsal: persists `batches/` and prints the batch plan, 0 LLM calls.

## 9. Differences from the Legacy Version (`mechanism_generator_auditor.py`)

The implementation file has been renamed `mechanism_generator_rank_aware.py`; the old file and the
`mechanism_generator_auditor_explained.md` documentation have been deleted. Main changes:

| Item | Legacy (auditor) | Current (rank_aware) |
|---|---|---|
| Use of ranking | only picks top-N genes by rank | `rank_info` loading + Generator prompt injection of `rra_rank`/"Rank priority" constraint + rank-aware evidence truncation (rank tie-breaking + top-5 quota) + `_ensure_top_rank_centrality` (RANK_BOOST edges guarantee top-3 anchors' decreasing degrees) + Narrator `rank_guidance` edge-class isolation |
| Analysis scope | choose one of three (gene_ids / input_genes / top_n) | **choose one of four** (adds `--top_families`) |
| LLM retries | 4 with exponential backoff | **8**; dedicated 429 backoff `30+attempt×20+jitter` |
| LLM vendor adaptation | GLM with thinking disabled | GLM/deepseek/kimi branch adaptation; kimi forced temperature≥0.6; with `--thinking`, budget 65536 |
| Evidence ID naming | `EV-<gene>-<TAG>` / `EV-PPI-<a>-<b>` | `EV-G-<gene>-<FIELD>` (FUNC/GO/FAM/DOM/SUB/KEGG/PLT/FLAGS/EXPR) / `EV-PPI-<a>|<b>` |
| Regulator flag detection | Function+Family+Domains+GO | **Function excluded** (Family+Domains+GO+Subcellular), keeping the evidence surface disjoint from the Generator |
| Reviewer validator | edge-set consistency only | adds `upgraded_direction_rejected` (upgraded edges forcibly demoted), empty edges raise for retry |
| Generator output | edges + draft_passage | additionally saves `rejected_edges` (validator-rejected violating edges, traceable) |
| Visualization | none | `plot_network_simple.R` (ggplot2, node color = top-conf theme) + `run_test.sh` test driver |
| Literature extension | none | per-gene Europe PMC / PubMed / OpenAlex / Crossref four-source retrieval + LLM filtering/summarization → `EV-LIT-<gene>` evidence (supports only undirected edges/rationale; `00_literature/` cache reused across runs; disabled with `--no-literature`) |

The legacy parameter `--evidence_top_k` is kept but ignored (Deprecation); the legacy output directory structure (00_evidence → 04_global) is unchanged.
