# AEGO — a four-stage LLM agent pipeline for gene-list mechanism mining

AEGO (new-aego-agent) is a multi-agent analysis pipeline that turns a list of
differentially expressed genes (or any gene list) into literature-grounded
mechanistic hypotheses. Four sequential agents share one output tree:

| Stage | Agent | What it does |
|---|---|---|
| 1 | **BioTheme_Agent** | Input CSV detection & split extraction (`1_Detect_extract`) → GO/KEGG enrichment → LLM-curated biological themes → per-gene annotation → gene–theme evidence map |
| 2 | **GenePrioritizer_Agent** | protein–protein interaction scoring via an external PPI inference API + multi-source evidence fusion → Robust Rank Aggregation (RRA) gene ranking |
| 3 | **Mechanism_Agent** | directed, per-edge-evidenced regulatory network + mechanistic narrative text (LLM generator/reviewer with a literature-expansion module: Europe PMC / PubMed / OpenAlex / Crossref retrieval, LLM screening and summarisation) |
| 4 | **Traceviz_Agent** | interactive gene-traceability network HTML (ECharts) with LLM explanations |

Outputs of every stage land under `<output_name>/<Agent>_Agent/<step>/`
(mirroring `main/agents/`), so each stage is resumable and independently
re-runnable. A Chinese, step-by-step algorithm description (formulas,
thresholds) is in [`main/ANALYSIS_PIPELINE.md`](main/ANALYSIS_PIPELINE.md);
per-agent developer notes are in [`main/agents/readme/`](main/agents/readme/)
(Chinese).

## Installation

Requirements: **Python ≥ 3.10** (tested on 3.10.19) and **R ≥ 4.3 with
ggplot2/dplyr/jsonlite** (only for the optional network figure script
`main/agents/Mechanism_Agent/plot_network_simple.R`).

```bash
cd new-aego-agent-release
python -m venv .venv && source .venv/bin/activate   # or use conda
pip install -r requirements.txt
```

`torch` is only used for MedCPT text embeddings; a CPU build is sufficient —
swap the wheel from [pytorch.org](https://pytorch.org/get-started/locally/)
if you do not need CUDA.

## Configuration (API keys)

All LLM credentials are read from `main/.env` at start-up; the PPI API key
from `main/agents/GenePrioritizer_Agent/1_Gene_PPI/.api_keys`. Templates are
provided — copy and fill them in, never commit the filled files:

```bash
cp main/.env.example main/.env
#   → set GLM_BASE_URL / GLM_API_KEY / GLM_MODEL_NAME (primary LLM)
cp main/agents/GenePrioritizer_Agent/1_Gene_PPI/.api_keys.example \
   main/agents/GenePrioritizer_Agent/1_Gene_PPI/.api_keys
#   → one "<base_url> <api_key>" pair per line
```

Every runner also accepts `--api_url / --api_key / --model` overrides, and the
environment variables `PPI_API_URL` / `PPI_API_KEY` override the PPI endpoint.

## Data assets (not bundled — fetch before running stages 1–2)

The release ships code plus small reference tables only. Three runtime data
assets are too large for the supplement and are distributed separately
(Zenodo data deposit; see *Data availability* below):

| Asset | Location | Size | Needed by | How to obtain |
|---|---|---|---|---|
| MedCPT article encoder | `main/embedding_model/medcpt/` | ~420 MB | BioTheme (semantic similarity) | `huggingface.co/ncbi/MedCPT-Article-Encoder` — download into that folder |
| Species gene databases | `main/species/gene-info/`, `main/species/gokegg/`, `main/species/id_xref/` | ~3.7 GB | BioTheme stages 2, 4 | data deposit (see README there) |
| GO graph cache | `main/go_graph/go_graph.pkl` | 8 MB | **included**; rebuild with `python main/go_graph/build_go_graph.py --build` from the bundled `go-basic.obo` | — |

Embedding caches under `main/species/*_embedding_cache/`, `obo_cache/` and
`main/go_enrich/cache/` are **regenerated automatically** on first run.

## Usage

### Full pipeline (all four stages)

```bash
python run_pipeline.py \
    --input_genes "input/DEG__cb-12-28-60.csv" \
    --background  "input/background.yaml" \
    --species athaliana --species_id 3702 --genome_token NCBI \
    --ppi_species athaliana --ppi_version TAIR10.1.NCBI \
    --deg_table "" \
    --output_name out/DEG__cb-12-28-60
```

Stage selection / resume (per-stage caches make completed steps a no-op):

```bash
python run_pipeline.py ... --only traceviz     # single stage
python run_pipeline.py ... --from_stage mechanism   # resume
```

As its first step (`1_Detect_extract`), `BioTheme_Agent` (`run_BioTheme_Agent.py`)
detects the input CSV type (gene list / DE table / expression table), splits out
a deduplicated gene list plus any derived DE/expression tables (cached as
`<input_stem>.parsed/` next to the input file and published as
`BioTheme_Agent/1_Detect_extract/input_profile.json`), and feeds the split
outputs to the remaining BioTheme steps and downstream agents. `--no_input_llm` /
`--force_inputparse` / `--input_type/--gene_col/--logfc_col/--padj_col/--expr_cols`
control the detection (pass `--parse_only` to `run_BioTheme_Agent.py` to stop
after step 1); `--de_table` overrides the derived DE table (pass `""` to disable
the expression-direction extension).

### Single agents

Each agent can run standalone once the upstream agent's output exists
(see module docstrings for the full option list):

```bash
python run_BioTheme_Agent.py --input_genes examples/tpj_test100/genes100.csv \
    --background examples/tpj_test100/background.yaml \
    --species athaliana --species_id 3702 --genome_token NCBI \
    --output_name out/tpj_test100
python run_GenePrioritizer_Agent.py --output_name out/tpj_test100 ...
python run_Mechanism_Agent.py  --output_name out/tpj_test100 --top_n 20
python run_Traceviz_Agent.py   --output_name out/tpj_test100
```

`run_Mechanism_Agent.py --dry_run` plans batches with 0 LLM calls — use it to
validate wiring. A tiny example input lives in `examples/tpj_test100/`
(100 *Arabidopsis* genes + background YAML).

### Expected outputs

```
<output_name>/
├── BioTheme_Agent/         1_Detect_extract/ 2_Enrich/ 3_Themebuild/ 4_Gene_annotate/ 5_Evidence_map/
├── GenePrioritizer_Agent/  1_Gene_PPI/ 2_Gene_evidence/ 3_Gene_Rank/stage2_final_ranking.csv
├── Mechanism_Agent/        00_literature/ 00_evidence/ 01_generator/ 02_review/
│                           03_final/directed_network.tsv + network_summary.json + narrative
├── Mechanism_Agent/04_global/   (with --global_synthesis)
├── Traceviz_Agent/         interactive HTML network
└── pipeline.log
```

## External PPI prediction model

Stage 2 scores all within-theme gene pairs with **ESMAraPPI**, a plant
protein–protein interaction (PPI) prediction model built on a pre-trained
protein language model. ESMAraPPI embeds each protein sequence with the
pretrained **ESM-1b** language model and classifies the pair with a
multilayer-perceptron (MLP) head, returning a continuous interaction score
per gene pair. Predictions are sequence-based rather than
database-curated, so every pair receives a score even without prior
experimental evidence (i.e. **not** a STRING/BioGRID-derived network).

> Zhou K, Lei C, Zheng J, Huang Y, Zhang Z. Pre-trained protein language
> model sheds new light on the prediction of Arabidopsis protein–protein
> interactions. *Plant Methods* 2023;19:141.
> https://doi.org/10.1186/s13007-023-01119-6 (ESMAraPPI: ESM-1b embeddings
> + MLP classifier)

The model is served as a GPU inference API. Access requires a key issued by
the service maintainers; a direct IP deployment with additional genomes
(e.g. *T. aestivum* IWGSC RefSeq v1.1) is available on request. Configure
via `.api_keys` (see above), `PPI_API_URL`/`PPI_API_KEY`, or
`--api_url`/`--api_key`. A self-contained client demo:
`python main/agents/GenePrioritizer_Agent/1_Gene_PPI/client_example.py`.

TLS note: the https endpoint serves a leaf certificate without the
intermediate chain. The client keeps **strict verification on by default** and
auto-completes the chain if `cnTrusRSAOVSSLCA2.pem` / `ppi_ca_bundle.pem` is
placed next to `client_example.py` (or set `PPI_CA_BUNDLE=/path/to/bundle.pem`).
`PPI_INSECURE=1` disables verification — emergency use on trusted intranets
only.

## Repository layout

```
run_*.py            CLI entry points (thin wrappers, one per agent + pipeline)
input/              example DEG list + experiment background YAML
examples/tpj_test100/  minimal 100-gene example input
main/agents/        agent sources (BioTheme / GenePrioritizer / Mechanism / Traceviz)
main/go_graph/      GO ontology graph builder + go-basic.obo
main/go_enrich/     GO/KEGG enrichment adapters
main/utils/         shared genome/reference resolvers
main/species/       species reference tables (small); large DBs fetched separately
```

## Citation & license

If you use this code, please cite it as Supplementary Software of the
accompanying manuscript. Version-archived DOI: **[to be assigned via Zenodo
after the tagged GitHub release]** — see `CITATION.cff` and cite as
“[Authors]. AEGO: … [version]. Zenodo https://doi.org/… (2026).”
once the DOI is issued.

Released under the MIT License (see `LICENSE`).
