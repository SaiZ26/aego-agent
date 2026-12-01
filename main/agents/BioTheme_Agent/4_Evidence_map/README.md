# Evidence Agent — 三阶段证据映射

把 GO/KEGG 富集 term + thememiner 模块划分，映射成「基因 → 主题」的证据关系，
供下游 geneprioritizer / mechanism 使用。**确定性 + 语义，无 LLM。**

入口脚本：根目录 [`run_BioTheme_Agent.py`](../../../run_BioTheme_Agent.py)（阶段 4_Evidence_map，
薄适配层，构造 argv 后调用 `evidence_map.main()`）。pipeline 里属 `biotheme` 阶段。

---

## 流程（三阶段）

| 阶段 | 做法 | 输出 |
|---|---|---|
| **Stage1_core_term**（确定性） | 读 `01_term_table.csv`，除 `M00_unassigned` 外各模块的 GO/KEGG term 所对应的基因直接映射到该模块主题。基因置信度 = `0.75 + 0.25·logistic(-log10 p) + 命中数加成` | `stage1_core_mappings.json` |
| **Stage1_unassigned**（语义补位） | `M00_unassigned` 的 term 基因并集 − 其余模块 term 基因并集 = 差异基因；与各主题锚点算语义相似度，分配到最高主题（不设阈值）。按构造与 Stage1_core 不重叠 | `stage1_mappings.json` |
| **Stage2_semantic**（语义映射） | 剩余输入基因与各主题算 MedCPT 语义相似度（`weighted_sim`）；与所有主题的最大相似度 `≥ SIM_THRESHOLD` 的基因分配到最高主题，`<` 阈值的丢弃 | `stage2_mappings.json` |

随后 `build_final_mapping` 汇总 → `final_mapping.json`，
`generate_theme_outputs_from_final_mapping` 生成下游输入 `theme_mappings_result.json` / `theme_gene_pairs.json`。

## 缓存加速（自动命中，无需参数）

MedCPT 编码走 **文本哈希缓存**：`MedCPTEncoder.encode` 对每条文本算 `sha256(clean_text)[:16]`，
命中 `main/species/evidence_embedding_cache/*.npz`（由 `main/species/build_evidence_embeddings.py`
预生成，含各物种基因 Function/GO 文本 + GO term 名 + KEGG 通路名的向量）即直接复用、跳过 MedCPT；
未命中的才送模型编码，两者可混用。**Stage1_unassigned / Stage2 的基因与主题锚点编码因此大幅加速**。
首次跑前建议先执行 `python main/species/build_evidence_embeddings.py` 生成对应物种的 npz。

**主题锚点文本** = 该主题下所有 GO/KEGG term 的功能名（`THEME_TEXT_MODE="anchors"`，跨 run 稳定，不受 LLM 改写主题名影响）。

**主题置信度两种算法**（`THEME_CONF_MODE`）：
- `mean`（默认）：主题内所有基因置信度的均值
- `context`：`CONTEXT_WEIGHT·cos(主题锚点, EXPERIMENT_CONTEXT) + (1−CONTEXT_WEIGHT)·基因置信度均值`；仅在提供 `EXPERIMENT_CONTEXT` 时可用

---

## 输入 / 输出

**输入**（从 `--output_name` 读）：
- `thememiner_agent/Thememiner.json` — 主题定义
- `thememiner_agent/01_term_table.csv` — term-模块归属（默认 `--term_table`；缺失时回退 `enrich_agent/`）
- `enrich_agent/gokegg/*.json` — GO/KEGG term（含 genes），构建 term-基因索引
- `geneprofiler_agent/genes_with_planteome_annotations.json` — Planteome 注释；缺失则现查 Planteome API（`--skip_planteome` 跳过）

**输出**（写 `<output_name>/evidence_agent/`）：
`stage1_core_mappings.json` / `stage1_mappings.json` / `stage2_mappings.json` /
`final_mapping.json` / `theme_mappings_result.json` / `theme_gene_pairs.json`
（`theme_mappings_result.json` 是下游 mechanism agent 的输入）

---

## 运行方式

### 方式 A · `run_BioTheme_Agent.py`（单独跑或随 BioTheme 四阶段）

```bash
python3 run_BioTheme_Agent.py --output_name out/canola/SSR/DEG__...
# 启用 context 置信度（给实验背景）
python3 run_BioTheme_Agent.py --output_name out/... \
    --theme_conf_mode context --experiment_context "B. napus–S. sclerotiorum (SSR) interaction"
```

### 方式 B · 整条 pipeline（自动按序）

```bash
python3 run_pipeline.py --output_name out/canola/SSR/DEG__...
# 透传 evidence 参数
python3 run_pipeline.py ... --experiment_context "SSR resistance" --theme_conf_mode context
```

---

## 可调参数（默认值）

| `run_BioTheme_Agent.py` 参数 | 默认 | 说明 |
|---|---|---|
| `--output_name` | — | 结果根目录 |
| `--term_table` | 自动找 `thememiner_agent/01_term_table.csv` | term-模块归属表 |
| `--skip_planteome` | 关 | 跳过 Planteome API 查询 |
| `--sim_threshold` | **0.60** | Stage2 保留阈值（作用于 `weighted_sim`），低于则丢弃 |
| `--theme_text_mode` | **anchors** | 主题锚点文本：`name`/`anchors`/`both` |
| `--theme_conf_mode` | **mean** | 主题置信度：`mean`/`context`（给 experiment_context 时默认 context） |
| `--experiment_context` | 空 | 实验背景描述（启用 context 置信度） |
| `--context_weight` | **0.7** | context 模式下背景语义相似度权重（基因置信度权重 = 1−此值） |
| `--encoder` | **auto** | 嵌入编码器：`auto`/`medcpt`/`lexical` |

> 不传任何参数即用上表默认。`Evidence Agent.py` 内部对应的全局常量：`SIM_THRESHOLD`、
> `THEME_TEXT_MODE`、`THEME_CONF_MODE`、`EXPERIMENT_CONTEXT`、`CONTEXT_WEIGHT`。

---

## 已移除的旧参数（不再支持）

旧版 Evidence Agent 走过「Stage1 + Stage2 语义 + **LLM 灰区验证**」四步，并暴露了一批
LLM 参数。灰区 LLM 映射因 `temperature=0` 仍逐次抖动（两次接受集合 0 vs 3 完全不一致）已
**彻底移除**，灰区基因直接拒绝（不送 LLM）。以下旧参数已从 `run_evidence.py` 删除，**不要再传**：

| 旧参数 | 状态 |
|---|---|
| `--only_llm` | ❌ 已删（LLM 灰区流程不存在） |
| `--batch_size` | ❌ 已删（无 LLM 批次） |
| `--max_workers` | ❌ 已删（无 LLM 并发） |
| `--model` / `--api_url` / `--api_key` | ❌ 已删（evidence 阶段不再用 LLM；LLM 凭证只 thememiner/mechanism 用） |

旧的 `run_stage2_evidence_agent(config, stage1_result)` 入口、`_ensure_enrich_inputs`
（go_highlighted 桥接）也已删除——新流程直接读 `01_term_table.csv`。
