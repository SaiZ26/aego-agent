# AEGO-Agent 子 Agent 分析步骤说明

本目录是对 `main/agents/` 下五个子 agent 分析流程的具体说明文档，按流水线顺序组织。

## 总体架构

全流程由根目录的 [run_pipeline.py](../run_pipeline.py) 统一调度（`--input_genes` 必填，
`--input_genes/--background` 文件不存在直接退出），按以下顺序串联
前置输入解析 + 四个阶段，任一阶段失败立即中止。阶段间衔接方式分两类：BioTheme 与 GenePrioritizer 的 runner 内置
adopt/publish 目录机制（见各子文档）；Mechanism 与 Traceviz 无该机制，由 agent 内部按
"新布局优先、旧名回退"直接读取上游产物：

```
InputParse_Agent → BioTheme_Agent → GenePrioritizer_Agent → Mechanism_Agent → Traceviz_Agent
(识别+拆分+缓存)   (富集+主题+注释+证据映射)  (PPI/打分/排名)    (机制网络 + 解释文本)  (溯源可视化 HTML)
```

| 阶段 | 入口 runner | 职责 | 核心产物 |
|---|---|---|---|
| InputParse | `run_InputParse_Agent.py` | 前置：识别输入类型（gene_only/de/expression），代码+LLM 融合判定，拆分出纯基因表与 DE/表达量表并缓存 | `<输入目录>/<stem>.parsed/{genes.csv, de_table.csv\|expression_table.csv, input_profile.json}` |
| BioTheme | `run_BioTheme_Agent.py` | GO/KEGG 富集分析 + 主题聚类构建（LLM 命名）+ 基因功能注释 + 三阶段基因-主题证据映射 | `BioTheme_Agent/2_Themebuild/Thememiner.json` + `4_Evidence_map/` |
| GenePrioritizer | `run_GenePrioritizer_Agent.py` | PPI 预测 → 证据打分 → RRA 排名 | `GenePrioritizer_Agent/3_Gene_Rank/stage2_final_ranking.csv` |
| Mechanism | `run_Mechanism_Agent.py` | 机制调控网络构建（有向 + 逐边挂证据）+ 机制解释文本（LLM Generator/Reviewer/Narrator；默认文献扩展：四源检索 + LLM 筛选/摘要 → EV-LIT 证据，`--no_literature` 关闭） | `Mechanism_Agent/03_final/directed_network.tsv` + `mechanism_text.md` |
| Traceviz | `run_Traceviz_Agent.py` | 基因溯源可解释网络 HTML（ECharts + LLM 解释 + 方案 A 可审计标注） | `Traceviz_Agent/trace_network.html` |

各 runner 是薄 CLI 入口，编排驱动与分析函数都位于 `main/agents/<Agent>/<步骤>/` 目录下，
例如 `BioTheme_Agent/1_Enrich/enrich_driver.py + enrich.py`。

**目录布局**：BioTheme 与 GenePrioritizer 的 agent 代码内部按**旧目录名**（`enrich_agent/`、
`thememiner_agent/`、`geneprofiler_agent/`、`evidence_agent/`、`geneprioritizer_agent/`、
`gene_rank_agent/`）读写并互相衔接；这两个 runner 运行**前**用 `_adopt_legacy_layout` 把新布局
结果收编回旧名（供缓存续跑），运行**后**用 `_publish_agent_layout` 统一发布到镜像 `main/agents/`
的 **`<Agent>/<步骤>/` 新布局**。Mechanism/Traceviz 不搬目录，读侧自适应（新布局优先）。

## 文档索引

- [InputParse_Agent.md](InputParse_Agent.md) — 输入 CSV 类型识别（快路径 + 代码/LLM 融合）、拆分提取与缓存、下游数据流
- [BioTheme_Agent.md](BioTheme_Agent.md) — 富集分析（1_Enrich，含 v5 两级 rescue）、主题构建（2_Themebuild，
  kappa 聚类 → 核心 term → LLM 命名）、基因注释（3_Gene_annotate）与证据映射（4_Evidence_map）
- [GenePrioritizer_Agent.md](GenePrioritizer_Agent.md) — PPI 预测、两因子确定性打分与 RRA 多信号排名
- [Mechanism_Agent.md](Mechanism_Agent.md) — 机制调控网络（网络优先、零外部 TF 库、S0–S3 内部证据分级）
  与机制文本（Generator/Reviewer/Narrator 三层防线）
- [Traceviz_Agent.md](Traceviz_Agent.md) — 溯源网络可视化（ECharts 自包含 HTML + 方案 A LLM 决策可审计层）

## 运行方式

```bash
python run_pipeline.py \
    --input_genes "input-clean-new/arabidopsis/CB-ER stress/DEG__cb-12-28-60.csv" \
    --background  "input-clean-new/arabidopsis/CB-ER stress/background.yaml" \
    --species athaliana --species_id 3702 --genome_token NCBI \
    --ppi_species athaliana --ppi_version TAIR10.1.NCBI \
    --output_name out/DEG__cb-12-28-60
```

常用控制项（未列参数的默认值：`--background input-clean-new/background.yaml`、
`--output_name out/<输入文件名去扩展名>`、`--species/--species_id/--genome_token
bnapus/3708/ZS11.v0`、`--ppi_species/--ppi_version` 缺省继承 `--species/--genome_token`）：

- `--no_input_llm` / `--force_inputparse`：InputParse 关闭 LLM 判断 / 忽略缓存强制重算；另有 `--input_type/--gene_col/--logfc_col/--padj_col/--expr_cols` 手动覆盖列角色
- `--from_stage mechanism` / `--only traceviz`：断点续跑或单阶段调试（`--only` 优先于
  `--from_stage`；各 agent 内部有缓存签名，已完成的计算会命中跳过）
- `--skip_ppi`：跳过外部 PPI API 阶段（主题多时耗时以小时计），GenePrioritizer 的 network 腿
  与 Mechanism 的 PPI 建边会因 PPI 产物缺失自动降级（该参数只转发给 GenePrioritizer）
- `--de_table`：未指定 → 自动使用 InputParse 派生的 DE 表（含差异表达结果）或表达量表（无 logFC，GenePrioritizer 按 expression 值排名；**Mechanism 不消费表达量表**）；显式给出 → 同时转发 GenePrioritizer 与 Mechanism；传空串 `""` → Mechanism 侧显式禁用 DEG，GenePrioritizer 侧
  **不转发**、其表达腿靠基因能否匹配项目默认 DE 表自动降级
- `--top_n`：Mechanism 取排名前 N 基因（默认 agent 内置 20），同时作 Traceviz 的 `--top`
- `--no_literature`：转发 Mechanism 关闭文献扩展（默认开启：Europe PMC / PubMed / OpenAlex /
  Crossref 四源逐基因检索 + LLM 筛选/总结 → EV-LIT 证据，需外网；缓存 `00_literature/` 跨运行复用）
- `--no_llm`：Traceviz 跳过 LLM 解释阶段（其余阶段的 LLM 仍按各自默认）

> 注意：pipeline 不转发 BioTheme 的 `--experiment_context`（context 主题置信度模式）等
> 4_Evidence_map 参数——需要时请单独运行 `run_BioTheme_Agent.py`。

关键参数说明：

- `--species / --species_id / --genome_token` 必须与输入基因匹配（物种参考基因组解析用，
  见 `main/species/species_reference_genomes.csv`；NCBI 聚合记录 token=`NCBI`）
- `--ppi_species / --ppi_version` 是外部 PPI API 的物种名/版本，支持列表可查
  `GET https://yanglab.hzau.edu.cn/test_ppi/species`（鉴权 key 优先取环境变量 `PPI_API_KEY`，
  其次 `main/agents/GenePrioritizer_Agent/1_Gene_PPI/.api_keys` 的首个非空非注释行）

## 运行时产物

全部阶段成功完成后会在 `<output_name>/` 下生成（任一阶段失败则只有 `pipeline.log` 即中止）：

- `pipeline.log` — 各阶段子进程的实时日志（tee 同时打印终端）
- `timing_summary.{json,md}` — stage（runner 进程）与 step（agent 分析步骤）两级耗时统计，
  步骤耗时来自各 runner 打印的 `[timing] <Agent>/<步骤> <秒>` 标记行（实际以 TAB 分隔）
- 各 agent 的镜像输出子目录（如 `BioTheme_Agent/1_Enrich/`，布局与 `main/agents/` 一致）

```
<output_name>/
├── pipeline.log / timing_summary.{json,md}
├── InputParse_Agent/input_profile.json        (manifest 副本; 产物本体在输入目录 <stem>.parsed/)
├── BioTheme_Agent/{1_Enrich, 2_Themebuild, 3_Gene_annotate, 4_Evidence_map}/
├── GenePrioritizer_Agent/{1_Gene_PPI, 2_Gene_evidence, 3_Gene_Rank}/
├── Mechanism_Agent/{00_literature(默认), 00_evidence, 01_generator, 02_review, 03_final, 04_global, batches, errors}/
│   + run_manifest.json + overview.md + README.md
└── Traceviz_Agent/{trace_network.html, llm_cache.json, build_meta.json}
```

## LLM 凭证

各 agent 的 LLM 配置统一从 `main/.env` 读取（`GLM_BASE_URL / GLM_API_KEY / GLM_MODEL_NAME`），
真实环境变量与 CLI 参数优先。涉及 LLM 的阶段：BioTheme 的 `2_Themebuild`（主题命名）与
`4_Evidence_map`（`context` 主题置信度模式的相关性评分，提供 `--experiment_context` 时启用）、
Mechanism（Generator/Reviewer/Narrator/全局综合，文献扩展开启时另有文献筛选/总结）、Traceviz（节点解释）、
GenePrioritizer（仅 `--reason` 时的推荐理由，默认关闭）。

