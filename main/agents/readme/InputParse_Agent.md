# InputParse_Agent — 输入基因表识别与拆分提取

## 1. 整体职责

位于流水线最前端（在 BioTheme 之前），解决"输入 CSV 格式各异"的问题：

1. **识别**输入基因表类型：`gene_only` / `de`（含 logFC）/ `expression`（无 logFC 但有表达量列）；
2. **拆分**出下游各自需要的表并**缓存**在输入文件同目录 `<stem>.parsed/`；
3. 多列且有数值信号时，**代码检测 + LLM 判断融合**定案；快路径零 LLM 调用。

## 2. 判定流程（快路径优先）

```
读取文件 (utf-8-sig / gbk 回退, 嗅探逗号/制表, 表头判定)
│
├─ 单列 ───────────────────► gene_only (resolution=single_column, 零 LLM)
│
├─ 多列但无 logFC / 表达量 ─► gene_only (resolution=no_signal, 零 LLM)
│                            基因列按表头 gene/gene_id/id/locus 识别, 无命中取第一列
│
└─ 多列且有数值信号 ───────► detect_by_code (列画像 + 角色识别)
                            → judge_by_llm (表头 + 画像 + 前 5 行 → 严格 JSON)
                            → fuse (手动覆盖 > LLM[须过代码校验] > 代码)
                            → extract
```

**融合规则**：LLM 给出的每个列名必须通过代码校验（列存在 + 数字可解析率 ≥ 0.8），非法字段回退代码结果；最终 `input_type` 由融合后的列角色推导（有 logFC → `de`；无 logFC 有表达量 → `expression`；否则 `gene_only`），保证类型与列永远一致。`resolution` 记录：`manual / single_column / no_signal / agree / llm_override / code_only`（LLM 失败/超时/关闭时属于最后一种，**不阻断管线**）。

## 3. 产物（缓存于输入目录 `<stem>.parsed/`）

| 文件 | 条件 | 内容 |
|---|---|---|
| `genes.csv` | 总是 | 单列 `gene`，去重保序 → BioTheme `--input_genes` |
| `de_table.csv` | `de` | `gene, logFC, padj?, baseMean?` + 其余统计列原名保留 → GenePrioritizer expression 腿 / Mechanism 方向 |
| `expression_table.csv` | `expression` | `gene, expression, <其余列原名保留>` → **仅** GenePrioritizer expression 腿（按 `expression` 值绝对大小排名） |
| `input_profile.json` | 总是 | 源文件 sha256/大小/mtime、规则版本、LLM 模型、代码/LLM/最终三方结果、基因数、上/下调数、产物路径 |

缓存键 = 源文件 sha256 + 规则版本 + LLM 模型名 + 手动覆盖参数；`--force` 强制重算。`run_pipeline.py` / runner 会把 manifest 副本发布到 `<output_name>/InputParse_Agent/input_profile.json`，供下游 runner 独立运行时自动发现派生表。

## 4. 与下游的数据流

```
输入 CSV
   │
   ▼
InputParse_Agent ── genes.csv ─────────────────► BioTheme (1_Enrich)
   │
   ├── de_table.csv ───┬──────────────────────► GenePrioritizer (3_Gene_Rank expression 腿: |logFC| 排名)
   │                   └──────────────────────► Mechanism (方向判断: logFC 符号 + padj + baseMean 分桶)
   │
   └── expression_table.csv ──────────────────► GenePrioritizer (3_Gene_Rank expression 腿: |expression| 排名)
                                                (Mechanism 不消费此表)
```

`3_Gene_Rank/utils.py` 与 `v2f_io.py` 的 `_fallback_logfc` 在无 logFC 列时回退读规范列 `expression`，`has_de` 标记与输出列名保持不变，下游无需改动。

## 5. 入口脚本

根目录 `run_InputParse_Agent.py`（薄 CLI 入口，分析函数在同目录核心库）：

```bash
python run_InputParse_Agent.py --input_genes case/data/erfVII_vs_WT_Hypo/erfVII_vs_WT_Hypo.csv
python run_InputParse_Agent.py --input_genes a.csv --no_llm --force         # 关闭 LLM、强制重算
python run_InputParse_Agent.py --input_genes a.csv --logfc_col 'xxx_FC'     # 手动覆盖
python run_InputParse_Agent.py --input_genes a.csv --input_type expression --expr_cols 'TPM,FPKM'
```

| 参数 | 默认 | 用途 |
|---|---|---|
| `--input_genes` | 必填 | 输入基因 CSV/TSV |
| `--out_dir` | `<输入目录>/<stem>.parsed/` | 产物目录 |
| `--input_type` | 自动 | 手动指定类型 |
| `--gene_col / --logfc_col / --padj_col / --expr_cols` | 自动 | 手动指定列名（逗号分隔多表达量列） |
| `--no_llm` | 关 | 关闭 LLM 判断（仅代码规则；快路径本就不调用） |
| `--api_url / --api_key / --llm_model` | `main/.env` 的 `GLM_*` | LLM 凭证覆盖 |
| `--force` | 关 | 忽略缓存强制重算 |
| `--output_name` | 无 | pipeline 传入，发布 manifest 副本 |

每步打印 `[timing] InputParse_Agent/1_Detect_extract <秒>` 供 pipeline 汇总。

## 6. LLM 与隐私

- 凭证来自 `main/.env` 的 `GLM_BASE_URL / GLM_API_KEY / GLM_MODEL_NAME`（或进程环境变量 / CLI 覆盖），`temperature=0`、`response_format=json_object`、关闭 thinking 保证确定性；
- 判定会向该服务发送：文件名、行数、表头、每列画像（数字率/唯一值数/最多 3 个示例，单元格截断 40 字符）、前 5 行样例、代码检测候选结果；
- `--no_llm`（pipeline 中为 `--no_input_llm`）可完全关闭；单列/多列无信号两类快路径**从不**调用 LLM；
- 请求超时 120 秒 × 2 次，任何失败自动降级为代码结果，不阻断分析。

## 7. 测试

```bash
python -m pytest main/agents/InputParse_Agent/tests -q   # 17 个用例, LLM 用 mock, 不联网
```
