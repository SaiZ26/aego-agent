# InputParse_Agent — Input Gene Table Detection and Split Extraction

## 1. Overall Responsibility

Sits at the very front of the pipeline (before BioTheme) and solves the "input CSVs come in many formats" problem:

1. **Detect** the input gene table type: `gene_only` / `de` (with logFC) / `expression` (no logFC but with expression columns);
2. **Split** out the tables each downstream consumer needs and **cache** them in `<stem>.parsed/` next to the input file;
3. When there are multiple columns with numeric signal, a **fused code-detection + LLM judgment** decides; the fast path makes zero LLM calls.

## 2. Detection Flow (Fast Path First)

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

**Fusion rules**: every column name proposed by the LLM must pass code validation (column exists + numeric parse rate ≥ 0.8); invalid fields fall back to the code result; the final `input_type` is derived from the fused column roles (has logFC → `de`; no logFC but expression columns → `expression`; otherwise `gene_only`), guaranteeing the type and columns are always consistent. `resolution` records one of: `manual / single_column / no_signal / agree / llm_override / code_only` (the last applies when the LLM fails/times out/is disabled, which **does not block the pipeline**).

## 3. Outputs (Cached in the Input Directory `<stem>.parsed/`)

| File | Condition | Contents |
|---|---|---|
| `genes.csv` | Always | Single `gene` column, deduplicated preserving order → BioTheme `--input_genes` |
| `de_table.csv` | `de` | `gene, logFC, padj?, baseMean?` + remaining statistical columns kept under original names → GenePrioritizer expression leg / Mechanism direction |
| `expression_table.csv` | `expression` | `gene, expression, <remaining columns kept under original names>` → **only** the GenePrioritizer expression leg (ranked by absolute `expression` value) |
| `input_profile.json` | Always | Source file sha256/size/mtime, rule version, LLM model, code/LLM/final three-way results, gene count, up/down counts, output paths |

Cache key = source file sha256 + rule version + LLM model name + manual override parameters; `--force` forces recomputation. `run_pipeline.py` / the runner publish a copy of the manifest to `<output_name>/InputParse_Agent/input_profile.json` so downstream runners can auto-discover the derived tables when run independently.

## 4. Data Flow to Downstream Agents

```
Input CSV
   │
   ▼
InputParse_Agent ── genes.csv ─────────────────► BioTheme (1_Enrich)
   │
   ├── de_table.csv ───┬──────────────────────► GenePrioritizer (3_Gene_Rank expression leg: |logFC| ranking)
   │                   └──────────────────────► Mechanism (direction calls: logFC sign + padj + baseMean binning)
   │
   └── expression_table.csv ──────────────────► GenePrioritizer (3_Gene_Rank expression leg: |expression| ranking)
                                                (Mechanism does not consume this table)
```

When there is no logFC column, `3_Gene_Rank/utils.py` and `_fallback_logfc` in `v2f_io.py` fall back to the canonical `expression` column; the `has_de` flag and output column names stay unchanged, so downstream code needs no modification.

## 5. Entry Script

Root-level `run_InputParse_Agent.py` (thin CLI entry; the analysis functions live in the core library in the same directory):

```bash
python run_InputParse_Agent.py --input_genes case/data/erfVII_vs_WT_Hypo/erfVII_vs_WT_Hypo.csv
python run_InputParse_Agent.py --input_genes a.csv --no_llm --force         # disable LLM, force recompute
python run_InputParse_Agent.py --input_genes a.csv --logfc_col 'xxx_FC'     # manual override
python run_InputParse_Agent.py --input_genes a.csv --input_type expression --expr_cols 'TPM,FPKM'
```

| Parameter | Default | Purpose |
|---|---|---|
| `--input_genes` | required | Input gene CSV/TSV |
| `--out_dir` | `<input dir>/<stem>.parsed/` | Output directory |
| `--input_type` | auto | Manually specify the type |
| `--gene_col / --logfc_col / --padj_col / --expr_cols` | auto | Manually specify column names (comma-separated for multiple expression columns) |
| `--no_llm` | off | Disable LLM judgment (code rules only; the fast path never calls it anyway) |
| `--api_url / --api_key / --llm_model` | `GLM_*` from `main/.env` | LLM credential overrides |
| `--force` | off | Ignore cache and force recomputation |
| `--output_name` | none | Passed by the pipeline to publish a manifest copy |

Each step prints `[timing] InputParse_Agent/1_Detect_extract <seconds>` for pipeline aggregation.

## 6. LLM and Privacy

- Credentials come from `GLM_BASE_URL / GLM_API_KEY / GLM_MODEL_NAME` in `main/.env` (or process environment variables / CLI overrides); `temperature=0`, `response_format=json_object`, and thinking disabled guarantee determinism;
- The judgment sends to that service: the file name, row count, header, per-column profiles (numeric rate / unique value count / up to 3 examples, cells truncated to 40 characters), the first 5 sample rows, and the code-detection candidate result;
- `--no_llm` (`--no_input_llm` in the pipeline) can disable it entirely; the two fast paths (single column / multi-column without signal) **never** call the LLM;
- Request timeout is 120 seconds × 2 attempts; any failure automatically degrades to the code result without blocking the analysis.

## 7. Tests

```bash
python -m pytest main/agents/InputParse_Agent/tests -q   # 17 test cases, LLM mocked, no network
```
