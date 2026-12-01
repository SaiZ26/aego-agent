# AEGO-Agent Sub-Agent Analysis Workflow Guide

This directory contains detailed documentation for the five sub-agents under `main/agents/`, organized in pipeline order.

## Overall Architecture

The entire workflow is orchestrated by [run_pipeline.py](../run_pipeline.py) at the repository root
(`--input_genes` is required; the pipeline exits immediately if `--input_genes/--background` files do not exist).
It chains the upstream input parsing plus four stages in the following order; any stage failure aborts the run
immediately. Stage hand-off comes in two flavors: the runners of BioTheme and GenePrioritizer have a built-in
adopt/publish directory mechanism (see each sub-document); Mechanism and Traceviz have no such mechanism and read
upstream outputs directly inside the agent using "new layout first, legacy-name fallback":

```
InputParse_Agent → BioTheme_Agent → GenePrioritizer_Agent → Mechanism_Agent → Traceviz_Agent
(detect+split+cache)   (enrichment+themes+annotation+evidence mapping)  (PPI/scoring/ranking)    (mechanism network + explanation text)  (provenance visualization HTML)
```

| Stage | Runner entry point | Responsibility | Key outputs |
|---|---|---|---|
| InputParse | `run_InputParse_Agent.py` | Upstream: detect input type (gene_only/de/expression) with fused code+LLM judgment, split out the pure gene table and the DE/expression table, and cache them | `<input dir>/<stem>.parsed/{genes.csv, de_table.csv\|expression_table.csv, input_profile.json}` |
| BioTheme | `run_BioTheme_Agent.py` | GO/KEGG enrichment analysis + theme cluster construction (LLM naming) + gene functional annotation + three-stage gene-theme evidence mapping | `BioTheme_Agent/2_Themebuild/Thememiner.json` + `4_Evidence_map/` |
| GenePrioritizer | `run_GenePrioritizer_Agent.py` | PPI prediction → evidence scoring → RRA ranking | `GenePrioritizer_Agent/3_Gene_Rank/stage2_final_ranking.csv` |
| Mechanism | `run_Mechanism_Agent.py` | Mechanism regulatory network construction (directed + per-edge evidence) + mechanism explanation text (LLM Generator/Reviewer/Narrator; default literature extension: four-source retrieval + LLM filtering/summarization → EV-LIT evidence, disable with `--no_literature`) | `Mechanism_Agent/03_final/directed_network.tsv` + `mechanism_text.md` |
| Traceviz | `run_Traceviz_Agent.py` | Gene provenance explainable network HTML (ECharts + LLM explanations + Plan A auditable annotation) | `Traceviz_Agent/trace_network.html` |

Each runner is a thin CLI entry point; the orchestration drivers and analysis functions live under
`main/agents/<Agent>/<step>/`, e.g. `BioTheme_Agent/1_Enrich/enrich_driver.py + enrich.py`.

**Directory layout**: internally, the agent code of BioTheme and GenePrioritizer reads and writes using the
**legacy directory names** (`enrich_agent/`, `thememiner_agent/`, `geneprofiler_agent/`, `evidence_agent/`,
`geneprioritizer_agent/`, `gene_rank_agent/`) and chains through them; these two runners use `_adopt_legacy_layout`
**before** running to adopt new-layout results back into the legacy names (for cache resumption), and use
`_publish_agent_layout` **after** running to publish everything uniformly to the **`<Agent>/<step>/` new layout**
mirroring `main/agents/`. Mechanism/Traceviz do not move directories; the read side adapts automatically
(new layout first).

## Documentation Index

- [InputParse_Agent.md](InputParse_Agent.md) — Input CSV type detection (fast path + fused code/LLM judgment), split extraction and caching, downstream data flow
- [BioTheme_Agent.md](BioTheme_Agent.md) — Enrichment analysis (1_Enrich, with the v5 two-level rescue), theme construction (2_Themebuild,
  kappa clustering → core terms → LLM naming), gene annotation (3_Gene_annotate), and evidence mapping (4_Evidence_map)
- [GenePrioritizer_Agent.md](GenePrioritizer_Agent.md) — PPI prediction, deterministic two-factor scoring, and RRA multi-signal ranking
- [Mechanism_Agent.md](Mechanism_Agent.md) — Mechanism regulatory network (network-first, zero external TF databases, S0–S3 internal evidence tiers)
  and mechanism text (Generator/Reviewer/Narrator three-layer defense)
- [Traceviz_Agent.md](Traceviz_Agent.md) — Provenance network visualization (self-contained ECharts HTML + Plan A auditable LLM decision layer)

## How to Run

```bash
python run_pipeline.py \
    --input_genes "input-clean-new/arabidopsis/CB-ER stress/DEG__cb-12-28-60.csv" \
    --background  "input-clean-new/arabidopsis/CB-ER stress/background.yaml" \
    --species athaliana --species_id 3702 --genome_token NCBI \
    --ppi_species athaliana --ppi_version TAIR10.1.NCBI \
    --output_name out/DEG__cb-12-28-60
```

Common controls (defaults for parameters not listed: `--background input-clean-new/background.yaml`,
`--output_name out/<input file name without extension>`, `--species/--species_id/--genome_token
bnapus/3708/ZS11.v0`, `--ppi_species/--ppi_version` inherit from `--species/--genome_token` when omitted):

- `--no_input_llm` / `--force_inputparse`: disable LLM judgment in InputParse / ignore cache and force recomputation; `--input_type/--gene_col/--logfc_col/--padj_col/--expr_cols` also allow manual overrides of column roles
- `--from_stage mechanism` / `--only traceviz`: resume from a checkpoint or debug a single stage (`--only` takes precedence over
  `--from_stage`; each agent has an internal cache signature, so completed computations are hit and skipped)
- `--skip_ppi`: skip the external PPI API stage (can take hours with many themes); GenePrioritizer's network leg
  and Mechanism's PPI edge building automatically degrade when PPI outputs are missing (this flag is forwarded only to GenePrioritizer)
- `--de_table`: if unspecified → automatically use the InputParse-derived DE table (with differential expression results) or the expression table (no logFC; GenePrioritizer ranks by expression values; **Mechanism does not consume the expression table**); if given explicitly → forwarded to both GenePrioritizer and Mechanism; if passed as an empty string `""` → Mechanism explicitly disables DEG, while on the GenePrioritizer side it is **not forwarded**, and its expression leg degrades automatically based on whether genes match the project's default DE table
- `--top_n`: Mechanism takes the top N ranked genes (agent built-in default 20); also serves as Traceviz's `--top`
- `--no_literature`: forwarded to Mechanism to disable the literature extension (on by default: Europe PMC / PubMed / OpenAlex /
  Crossref four-source per-gene retrieval + LLM filtering/summarization → EV-LIT evidence; requires internet; the `00_literature/` cache is reused across runs)
- `--no_llm`: Traceviz skips the LLM explanation stage (LLMs in the other stages still follow their own defaults)

> Note: the pipeline does not forward BioTheme's `--experiment_context` (context theme confidence mode) and other
> 4_Evidence_map parameters — run `run_BioTheme_Agent.py` separately if needed.

Key parameter notes:

- `--species / --species_id / --genome_token` must match the input genes (used for species reference genome resolution,
  see `main/species/species_reference_genomes.csv`; NCBI aggregate records use token=`NCBI`)
- `--ppi_species / --ppi_version` are the species name/version for the external PPI API; the supported list can be queried at
  `GET https://yanglab.hzau.edu.cn/test_ppi/species` (the auth key is taken first from the `PPI_API_KEY` environment variable,
  then from the first non-empty non-comment line of `main/agents/GenePrioritizer_Agent/1_Gene_PPI/.api_keys`)

## Runtime Outputs

After all stages complete successfully, the following are generated under `<output_name>/` (on any stage failure, only `pipeline.log` exists and the run aborts):

- `pipeline.log` — live logs of each stage's subprocess (tee'd to the terminal as well)
- `timing_summary.{json,md}` — two-level timing statistics for stages (runner processes) and steps (agent analysis steps);
  step timings come from the `[timing] <Agent>/<step> <seconds>` marker lines printed by each runner (actually TAB-separated)
- Mirror output subdirectories of each agent (e.g. `BioTheme_Agent/1_Enrich/`, layout identical to `main/agents/`)

```
<output_name>/
├── pipeline.log / timing_summary.{json,md}
├── InputParse_Agent/input_profile.json        (copy of the manifest; the actual outputs live in the input directory <stem>.parsed/)
├── BioTheme_Agent/{1_Enrich, 2_Themebuild, 3_Gene_annotate, 4_Evidence_map}/
├── GenePrioritizer_Agent/{1_Gene_PPI, 2_Gene_evidence, 3_Gene_Rank}/
├── Mechanism_Agent/{00_literature(default), 00_evidence, 01_generator, 02_review, 03_final, 04_global, batches, errors}/
│   + run_manifest.json + overview.md + README.md
└── Traceviz_Agent/{trace_network.html, llm_cache.json, build_meta.json}
```

## LLM Credentials

Each agent's LLM configuration is read uniformly from `main/.env` (`GLM_BASE_URL / GLM_API_KEY / GLM_MODEL_NAME`);
real environment variables and CLI arguments take precedence. Stages involving an LLM: BioTheme's `2_Themebuild` (theme naming) and
`4_Evidence_map` (relevance scoring in the `context` theme confidence mode, enabled when `--experiment_context` is provided),
Mechanism (Generator/Reviewer/Narrator/global synthesis, plus literature filtering/summarization when the literature extension is on), Traceviz (node explanations),
and GenePrioritizer (only recommendation rationales with `--reason`, disabled by default).
