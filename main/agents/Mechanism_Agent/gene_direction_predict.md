# gene_direction_predict.py Detailed Documentation

> Gene-to-phenotype direction prediction (direct judgment edition v4.1, rewritten from the v4 rule engine)
> Script path: `main/agents/Mechanism_Agent/gene_direction_predict.py` (~1934 lines)
> Version constants: `SCRIPT_VERSION = 4.1.0`, `PROMPT_VERSION = 1`, `LLM_CACHE_VERSION = 8`
> Dependencies: `requests` (the only third-party dependency beyond the standard library), `ThreadPoolExecutor` for parallel judgment

## 1. Overview and Goals

This script determines the **direction of effect** of each candidate gene on the target phenotype (default: resistance of *Brassica napus* to *Sclerotinia sclerotiorum*, i.e. sclerotinia stem rot resistance, SSR):

| direction | Meaning |
|---|---|
| `positive` | Enhanced gene function or expression → increased resistance (disease-resistant) |
| `negative` | Enhanced gene function or expression → reduced resistance / increased susceptibility |
| `unknown` | Insufficient evidence / conflicting evidence / cross-species uncertainty (a normal outcome; no forced judgment) |

Design principle: **the program performs hard filtering, the LLM performs soft judgment, and three-layer validation guards against hallucination**. The program first uses deterministic rules to discard irrelevant literature; the LLM only reads the surviving papers and outputs verifiable structured conclusions (quotes must be copied verbatim from the source text). Caching and consistency re-checks further guarantee reproducibility.

## 2. End-to-End Flow

```mermaid
flowchart TD
    A[Parse arguments / self-test] --> B[Load 9 input sources]
    B --> C[Build universe and symbols/aliases]
    C --> D[Homology grouping by at_gene_id / symbol base name]
    D --> E[Collect papers: collect_papers + homolog_papers_for]
    E --> F[Four-step filtering]
    F -->|No papers| G1[unknown/no_literature]
    F -->|No subject hit| G2[unknown/subject_filtered]
    F -->|No phenotype context| G3[unknown/phenotype_filtered]
    F -->|Pass| H[build_gene_bundle + prompt budget]
    H --> I[Render prompts, write prompts.jsonl]
    I --> J{LLM available?}
    J -->|No| K[unknown/llm_disabled]
    J -->|Yes| L[ThreadPool parallel judge_gene + cache]
    L --> M[validate_judgement validation / feedback retry]
    M --> N{Consistency re-check?}
    N -->|unstable| O[Rewrite to unknown + flag unstable]
    N -->|stable/disabled| P[Assemble CSV/JSON output + stats]
```

### Four-Step Filtering Details (L1734–1800)

1. **Literature presence filter**: no retrieved papers for the gene itself or its homology group → discard
   (`filter_stage = no_literature`)
2. **Subject filter** (`paper_subject_match`): full-word matching on each paper —
   - Alias of this gene hits → `self`
   - Alias of a homology-group member hits → `homolog`
   - relation = direct fallback → `self`
   - Otherwise → `none` (discarded; if all discarded → `subject_filtered`)
3. **Phenotype filter** (`paper_phenotype_ctx`): detects context using the profile vocabulary,
   priority `unrelated > target > related > general > unknown`;
   only target/related/general are kept; if all discarded → `phenotype_filtered`
4. **Agent judgment**: surviving papers + program pre-annotations + gene auxiliary info go to the LLM,
   no evidence grading; the direction is output directly

### Homology Group Rules (L1702–1711)

- With `at_gene_id` → group key `at:<At gene>`
- Otherwise take the symbol base name (strip numeric suffix) → group key `sym:<base name lowercased>`
- Fallback `gene:<gene_id>`; papers of other group members are borrowed into this gene's profile, numbered `H1, H2, ...`

## 3. Input Data Sources

| Source Agent | Path (relative to `--output_name`) | Purpose | Required |
|---|---|---|---|
| GenePrioritizer | `GenePrioritizer_Agent/3_Gene_Rank/stage2_final_ranking.csv` | RRA ranking | ✅ |
| GenePrioritizer | `GenePrioritizer_Agent/2_Gene_evidence/gene_rank.json` | Composite score/function/aliases/themes | ✅ |
| BioTheme | `BioTheme_Agent/3_Gene_annotate/GeneProfiler.json` | Function/Family/Domains/GO/KEGG/subcellular localization | ✅ |
| BioTheme | `BioTheme_Agent/2_Themebuild/03_module_themes.csv` | Co-expression theme labels | ✅ |
| Mechanism | `Mechanism_Agent/00_literature/literature_summary.json` | Paper titles/conclusion sentences/conclusions | Optional |
| Mechanism | `Mechanism_Agent/lit_phenotype_relation_report.json` | Gene-paper direct/indirect relations | Optional |
| Mechanism | `Mechanism_Agent/03_final/gene_pass_revise_evidence.csv` | regulator flags | Optional |
| Root directory | `top20.csv` | Homology info, citation strings | Optional |
| Root directory | `zs11_gene_info_addSymbol_Did.txt` | ZS11/At homology mapping (TSV) | Optional |
| DE table | `--deg_table` or auto-discovered `Traceviz_Agent/merged_DE_results_final_DEG.csv` | log2FC / baseMean | Optional |

**Symbol resolution priority** (`resolve_symbols`, L324–338):
stage2 `display_id` > top20 `gene_symbol` > gene_rank `gene_names` > zs11 At `Name[0]`.

## 4. Output

Directory: `<output_name>/Mechanism_Agent/04_global/`; filename suffix defaults to `_direct`
(change via `--out_suffix`).

| File | Content |
|---|---|
| `gene_direction_prediction.csv` | Main result table (see §6 field reference) |
| `gene_direction_details.json` | Per gene: filter_stage, paper counts per stage, surviving papers (pmid/relation/pre-annotation/context/donor gene), raw LLM output, validation_status, consistency |
| `gene_direction_prompts.jsonl` | Full rendered user prompt for each submitted gene (with character count) |
| `gene_direction_llm_raw.jsonl` | Raw response, attempts, phase, violations for each LLM call |
| `gene_direction_llm_cache.json` | Result cache, key = sha256(model\|system\|user) |
| `gene_direction_system_prompt.txt` | Full system prompt for this run |

## 5. Module Map (by line number)

### 1. Infrastructure (L58–114)
`log` / `load_json` / `write_json` / `clean_text` / `read_csv_rows` / `read_tsv_rows`
/ `load_env_file` — reads `GLM_BASE_URL`, `GLM_API_KEY`,
`GLM_MODEL_NAME` from `aego-agent/main/.env` (existing environment variables take precedence).

### 2. Input loaders (L120–338)
One dedicated loader per data source; `build_universe` = stage2 ∪ gene_rank ∪ profiler;
see §3 for `resolve_symbols`.

### 3. Phenotype profile (L344–535)
- `DEFAULT_PROFILE`: built-in SSR (sclerotinia stem rot) profile, containing `trait` (English/Chinese names, species,
  positive/negative meaning, context_notes_zh), the `context` vocabulary
  (target/related/unrelated context words), the GO classification vocabulary, and theme positive/negative word lists
- `build_profile`: supports `--phenotype_profile` JSON deep-merge override,
  `--phenotype` / `--species` quick overrides, and `--write_profile_template` to export a template
- `normalize_profile`: verifies each section exists and its regexes compile

### 4. Regex utilities and pre-annotation (L541–700)
- Perturbation word detection: knockout-type / overexpression-type
- Species detection: target / other / unknown
- Context detection: `unrelated > target > related > general > unknown`
- `derive_aliases`: derives aliases and base names from gene_id / symbol / at_symbol / gene_names
- `alias_hits_in` / `other_gene_tokens_in`: **full-word matching** (`\b` word boundaries),
  avoiding false substring hits (e.g. JAZ must not match AZ)

### 5. Literature collection (L706–833)
- `collect_papers`: merges three sources (literature_summary + lit_relations + top20 citation strings),
  deduplicating by PMID/title into individual papers; relation=direct takes priority
- `homolog_papers_for`: papers of other genes in the homology group (deduplicated by paper key, numbered H1, H2, ...)
- Each paper gets a `preann` pre-annotation: alias hits, other-gene tokens, species, context word hits, perturbation words

### 6. Filtering and profile assembly (L839–987)
- `paper_subject_match` / `paper_phenotype_ctx`: see §2
- `classify_go_term`: GO auxiliary classification — A explicit regulation (with direction tendency) / B phenotype-relevant participation /
  C no direction / D other / EXCLUDED symbiosis-related; display only, does not directly determine direction
- `build_gene_bundle`: assembles the submitted profile (gene identity + surviving papers + auxiliary info + DE + ranking)

### 7. Prompt rendering (L993–1185)
- **System prompt**, six sections: ① phenotype and direction definitions (unknown is a normal outcome) ② information boundaries
  (use only profile content; pre-annotations may be wrong — the source text prevails; auxiliary info alone cannot determine direction) ③ paper-by-paper
  reading method (subject/species/phenotype context/genetic perturbation logic: direction = perturbation × phenotype change; expression induction
  counts only as correlation; negated statements do not count as evidence) ④ judgment rules (evidence priority: this gene in the target species >
  same-species homologous copies > cross-species homologs; cross-species requires multi-species consistency + a clear mechanism; conflict → unknown)
  ⑤ phenotype background knowledge ⑥ output JSON schema and constraints
- **User prompt**, four sections: §0 task / §1 gene identity (ID, aliases, At homolog, homology group,
  family/domains, regulator flags) / §2 surviving papers (each with number, PMID, relation, title,
  conclusion sentences, inclusion rationale, program pre-annotation line) / §3 auxiliary info (Function, GO A/B, KEGG,
  themes, DE, RRA ranking) / §4 output requirements; supports `shuffle_seed` to shuffle paper order
- `apply_prompt_budget`: direct papers first, up to 12 papers; up to 6 conclusion sentences per paper;
  Function truncated to 400 characters; GO/KEGG/themes each truncated to a few entries

### 8. Output validation and LLM transport (L1191–1286)
`validate_judgement` three-level validation:
- **V1 structure/enums**: direction must be valid; when unknown, `unknown_reason` must be an enum value and
  `decision_basis` an empty list; when not unknown, `unknown_reason` must be an empty string, `decision_basis`
  non-empty with each entry an `{id, quote}` object; `reasoning_zh` non-empty
- **V2 citation ids**: ids (P1/H1, ...) must exist in profile §2
- **V3 source-text check**: after whitespace folding (`\s+ → space`, lowercase), the quote must be a
  normalized substring of the paper's full text; length limit ≤30 English words or 60 Chinese characters
  (errors are reported with actual caps of 40 words/80 Chinese characters)

`_post_chat`: OpenAI-compatible `POST {api_url}/chat/completions`,
`temperature=0`, `response_format=json_object`, `max_tokens=4000`, timeout 300s;
DeepSeek hosts → `extra_body.thinking.disabled`; bigmodel/GLM hosts →
`thinking.disabled`. Raises on empty responses.

`extract_json`: strips ``` code fences; if full-text parsing fails, retries with the substring from the first `{` to the last `}`.

### 9. LLM judgment `judge_gene` (L1289–1367)
- **Cache first**: key = sha256(model|system|user); on hit, returns a deep copy (counted as cache_hit)
- **Retries**: up to 6 attempts; exponential backoff on network errors; longer backoff on 429 rate limits; 401/403 raise immediately
- **Feedback retry**: on validation failure, the violations list is appended to the end of the prompt and retried;
  3 consecutive content validation failures → `validation_status = failed`
- `_load_cache` (L1370–1385): on cache version/model/prompt version mismatch, the old cache is backed up
  as `.bak` and a fresh cache starts empty

### 10. Output assembly (L1391–1539)
`build_row` assembles rows by filter_stage / validation_status; LLM disabled → `llm_disabled`;
validation failed → `validation_failed`. `compute_stats` / `print_stats` report
direction / unknown_reason / filter_stage / validation / consistency / review_flags —
six dimensions of statistics.

### 11. Self-tests `run_self_tests` (L1545–1645)
Covers: subject filtering, phenotype filtering, `validate_judgement` (valid output / fabricated quote /
missing reasoning / unknown citation id / unknown constraints), GO classification. `--run_self_tests` runs
then exits (0 = pass).

### 12. CLI and main (L1651–1934)
Argument parsing → input checks → loaders → profile → universe/aliases/homology groups →
`collect_papers` full set → four-step filtering per gene → prompt rendering and writing prompts.jsonl →
sort by RRA rank (truncated by `--llm_max_genes`) → ThreadPoolExecutor (default 6 threads)
parallel `judge_gene`, progress log every 20 genes (calls/cache_hits/failures/retries) →
optional consistency re-check (for positive/negative genes, re-judge with paper order shuffled via `shuffle_seed=gene_id`;
on mismatch → direction rewritten to unknown, reason=insufficient_evidence,
flag=unstable; if re-check fails → not_checked) → write 5 output files → print stats.

## 6. CSV Field Reference

```
gene_id, symbol, at_gene_id, at_symbol, phenotype_id, direction, unknown_reason,
reasoning_zh, decision_basis, filter_stage, n_papers_raw, n_papers_subject_ok,
n_papers_pheno_ok, n_homolog_papers, review_flags, validation_status,
consistency, rra_rank, final_score, de_log2fc, de_basemean, regulator_flags,
prompt_chars
```

| Field group | Fields | Description |
|---|---|---|
| Identity | `gene_id/symbol/at_gene_id/at_symbol/phenotype_id` | Gene and phenotype identifiers |
| Conclusion | `direction/unknown_reason/reasoning_zh/decision_basis` | decision_basis is serialized `{id, quote}` text |
| Filtering | `filter_stage` | `passed / no_literature / subject_filtered / phenotype_filtered` |
| Counts | `n_papers_raw / n_papers_subject_ok / n_papers_pheno_ok / n_homolog_papers` | Surviving paper counts per stage |
| Quality | `review_flags / validation_status / consistency` | See enums below |
| Auxiliary | `rra_rank / final_score / de_log2fc / de_basemean / regulator_flags / prompt_chars` | Ranking/expression/regulatory flags/prompt size |

- `unknown_reason`: `insufficient_evidence / evidence_conflict /
  cross_species_uncertain / no_literature / subject_filtered /
  phenotype_filtered / llm_disabled / validation_failed`
- `validation_status`: `valid / valid_after_retry / failed / skipped`
- `consistency`: `not_checked / stable / unstable`
- Common `review_flags`: `retried`, `unstable`, `via_homolog`

## 7. Usage

```bash
# Standard run (credentials read from aego-agent/main/.env)
python main/agents/Mechanism_Agent/gene_direction_predict.py --output_name out/bnapus

# Common arguments
--deg_table PATH            Differential expression CSV (auto-discovered by default)
--phenotype_profile PATH    Phenotype profile JSON deep-merge override
--phenotype NAME / --species NAME   Quick override of target phenotype/species
--write_profile_template    Export a profile template then exit
--llm_max_genes N           Max genes submitted to LLM (0 = unlimited; truncated by RRA rank)
--llm_workers N             Number of parallel LLM threads (default 6)
--prompt_max_chars N        Prompt character budget (default 12000)
--consistency_check         Re-judge with shuffled paper order; mismatch -> unknown(unstable)
--no_llm                    Do not call the LLM (all genes go through program filtering -> llm_disabled)
--out_suffix STR            Output filename suffix (default _direct)
--api_url / --api_key / --model  LLM connection settings (default from .env)
--run_self_tests            Run built-in self-tests then exit
```

## 8. Caveats and Operations Notes

- **Credentials**: when `GLM_BASE_URL / GLM_API_KEY / GLM_MODEL_NAME` are incomplete, the LLM is
  automatically disabled (WARNING logged) and genes that pass filtering are marked `llm_disabled`; never hardcode credentials
- **Cache**: keys include the model plus the full text of both prompts, so any prompt logic change automatically invalidates the old cache;
  when `LLM_CACHE_VERSION` changes, the old cache is backed up as `.bak`; reruns with the same configuration only pay for cache misses
- **DE interpretation**: when the input set consists entirely of significantly upregulated genes, a positive log2FC only means infection-induced
  upregulation and carries no direction information (`de_note` is written into prompt §3)
- **Consistency re-check cost**: one extra LLM call per gene that already has a direction (with its own cache)
- **Cross-species inference**: the system prompt explicitly requires cross-species conclusions to be declared in reasoning_zh;
  when evidence comes from a single species or the mechanism is unclear, judge `cross_species_uncertain`
