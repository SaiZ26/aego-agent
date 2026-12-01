# Baseenricher 模块说明

## 模块定位

Baseenricher 对输入基因执行 GO 和 KEGG 过度代表性分析，统一本地数据库与 g:Profiler 后端的结果格式，并将条目划分为显著和非显著集合。模块还提供 GO 与 KEGG 的探索性 rescue，用于识别与显著功能信号具有本体或成员关系、且获得差异基因重叠支持的非显著条目。全部定量步骤均为确定性计算，不调用大语言模型。

公共接口为 `Enrich` 类。主要方法包括 `get_enrich_res()` 和 `rescue_nonsignificant_terms()`。

## 输入数据

### 富集分析输入

- `genes`：经过标准化的输入基因列表；
- `species` 和 `species_id`：g:Profiler 或本地物种资源所需的物种信息；
- `type`：默认分析类型，取 `GO` 或 `KEGG`；
- `gene_go_csv`：本地基因与 GO term 的对应表；
- `kegg_pathway_csv`：本地 KEGG 通路成员表；
- `use_local_go_db`、`use_local_kegg_db`：选择本地注释后端或 g:Profiler；
- `significance_threshold_method`：多重检验方法，如 FDR、Bonferroni 或 g:SCS；
- `pval_threshold`：显著性阈值，默认0.05；
- `medcpt_path`：本地 MedCPT 模型目录，供 KEGG rescue 语义门控（MedCPT 余弦相似度）与 term 相似度辅助分析使用。

本地 GO 富集依赖基因与 GO 注释表，本地 KEGG 富集依赖通路成员表。在线后端通过 g:Profiler 获取结果。两种后端都会被转换为统一的 term 字典。

### Rescue 输入

`rescue_nonsignificant_terms()` 接收 GO highlighted、GO 显著、GO 非显著、KEGG 显著和 KEGG 非显著五组条目。每个条目需带 `native`、`name`、`source`（BP/MF/CC 或 KEGG）、`genes`（差异基因命中）与 `intersection_size` 等字段。

GO rescue 还需要 GO OBO 图（用于 Wang 语义相似度、命名空间判定与 GO id 规范化）。KEGG rescue 需要通路文本表（`ko_id → "{name}. {description}"`，供 MedCPT 编码）。输入基因列表 `G` 的规模 `N = |G|` 是 kappa 基因门控的论域。

## 运行逻辑

### 1. GO 和 KEGG 富集

模块根据配置选择本地数据库或 g:Profiler。结果统一为包含 `native`、`name`、`source`、`term_size`、`intersection_size`、`p_value`、`p_adjusted`、`genes` 和 `significant` 等字段的字典。

GO 结果同时识别 highlighted 条目。本地后端采用与 g:Profiler driver-term filtering 对应的两阶段筛选：先按 GO 直接父子关系组织显著条目，再在各连通分量中通过贪心条件超几何检验保留非冗余驱动条目。KEGG 没有对应的本体层级，不计算 highlighted 标记。

`get_enrich_res()` 将结果分为 GO highlighted、GO 显著、GO 非显著、KEGG 显著和 KEGG 非显著五组，并统计这些条目覆盖输入基因的比例。

### 2. GO rescue

GO rescue 采用 **v5 两步级联**：语义门控 + 基因门控，仅在 BP/MF/CC 各命名空间**内部**进行（跨命名空间的 Wang 相似度无定义）。显著条目（含 highlighted）作为锚点；非显著条目中命中差异基因数 `≥ min_hits`（默认 3）者进入候选池。

1. **语义门控**：候选与某显著锚点的 Wang 语义相似度 `≥ go_sim_cut`（默认 0.70，clusterProfiler `simplify()` 的冗余阈值），则该锚点记入候选的 `AnchorSet`。
2. **基因门控**：在 `AnchorSet` 中取 kappa 最大者作为驱动锚点（平局取语义相似度更高者），要求 `kappa > kappa_cut`（默认 0.35，DAVID Similarity Threshold），且仅统计共享基因数 `≥ min_shared`（默认 3）的配对。kappa 在差异基因列表 `N = |G|` 上计算（不是全基因组），以校正随机一致性、避免宽 term 仅凭规模被召回。

两步通过即 rescue。Rescue **不改变显著性**：条目保持 `significant: False`，仅追加 `rescued: True` 与证据。若 GO 图不可用、GO id 无效或命名空间内无显著锚点，结果在 `summary.skipped_reason` / `candidate_statistics.rejection_reasons` 中记录原因，不生成对应 rescue 条目。

### 3. KEGG rescue

KEGG rescue 同样是 **v5 两步级联**，只是语义门控换用通路文本嵌入（KEGG 没有本体）。非显著通路中命中差异基因数 `≥ min_hits`（默认 3）者进入候选池。

1. **语义门控**：用 MedCPT 对 `"{name}. {description}"` 文本编码（mean-pool + L2 归一化），候选与显著锚点的余弦相似度 `≥ kegg_cos_cut`（默认 0.844，162 条植物通路的随机背景 p95），则记入 `AnchorSet`。
2. **基因门控**：与 GO 完全一致 —— `AnchorSet` 中取 kappa 最大锚点，`kappa > 0.35` 且共享基因 `≥ 3`。

MedCPT 模型复用 `enrich` 实例已加载的副本（通过 `encode_fn` 注入）；若未提供模型路径，结果记 `summary.skipped_reason = "medcpt_unavailable"`。Rescue 同样不改变显著性。

## 输出结果

`get_enrich_res()` 返回六个对象：

1. `df_rate`：GO、KEGG 和联合覆盖率表；
2. `high_terms`：GO highlighted 条目；
3. `go_sig_terms`：显著 GO 条目；
4. `go_nonsig_terms`：非显著 GO 条目；
5. `kegg_sig_terms`：显著 KEGG 通路；
6. `kegg_nonsig_terms`：非显著 KEGG 通路。

`rescue_nonsignificant_terms()` 返回包含 `go` 和 `kegg` 的字典。两部分主要包括：

- `pipeline_version`：v5 输出 schema 版本；
- `rescued_terms`：通过两步级联的候选条目（每个条目在原字段之外加 `rescued: True` 与嵌套 `rescue` 证据：`anchor_native`/`anchor_name`、`semantic_method`（`wang` 或 `medcpt`）、`semantic_similarity`、`kappa`、`n_shared_with_anchor`、`n_new_genes`、`new_genes`、`overlap_ratio`）；
- `candidate_statistics`：每个候选的 `passed` 状态与分层拒绝原因（`no_semantic_anchor` / `kappa_below_threshold` / `invalid_go_id` / `no_significant_term_in_namespace` 等）；
- `thresholds`：本次运行的 `go_sim_cut`/`kegg_cos_cut`、`kappa_cut`、`min_hits`、`min_shared` 及 kappa 论域 `kappa_universe_N`；
- `summary`：`pool_candidate_count`、`semantic_survivor_count`、`rescued_count`、漏斗 `{pool, semantic, kappa}`、`rejection_breakdown`、`e0_size` 及 `skipped_reason`；
- `exploratory_notice`：rescue 结果的探索性解释边界。

Baseenricher 类本身返回内存对象，不负责完整流水线的文件组织。`main/run_enrich.py` 将主要富集结果写入 `enrich_agent/gokegg/`，并将 rescue 分析、关系及合并结果写入 `enrich_agent/rescue_filter/`。

## 上下游关系

上游由基因组解析器提供标准化基因和物种注释资源。GO highlighted、显著 KEGG 及 rescued 条目供 Thememiner_agent 构建功能主题；显著条目与基因的成员关系也供后续主题基因映射使用。

