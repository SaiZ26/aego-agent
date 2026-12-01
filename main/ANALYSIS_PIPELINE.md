# aego-agent 分析流程详解（基于源码）

> 本文档逐文件核对了 `run_pipeline.py`、四个 runner 与 `main/agents/` 下全部步骤模块的源码，
> 按流水线顺序完整描述 aego-agent 的分析方法：每一步的输入、算法、公式、阈值、缓存机制与输出文件。
> 所有公式、常数、文件名均直接取自代码，可与源码互相印证。
> （文档只引用 `main/.env`、`1_Gene_PPI/.api_keys` 的**键名**，不涉及任何凭证内容。）

---

## 目录

1. [总体架构](#1-总体架构)
2. [调度层：run_pipeline.py 与四个 runner](#2-调度层)
3. [阶段一 BioTheme_Agent：富集与主题](#3-阶段一-biotheme_agent)
4. [阶段二 GenePrioritizer_Agent：PPI 与排名](#4-阶段二-geneprioritizer_agent)
5. [阶段三 Mechanism_Agent：机制网络与解释](#5-阶段三-mechanism_agent)
6. [阶段四 Traceviz_Agent：溯源可视化](#6-阶段四-traceviz_agent)
7. [共享基础设施](#7-共享基础设施)
8. [输出目录全景](#8-输出目录全景)
9. [设计要点小结](#9-设计要点小结)

---

## 1. 总体架构

aego-agent 是一条"差异基因清单 → 可解释的基因优先级 + 机制网络 + 溯源可视化"的四阶段流水线。
全流程由根目录的 [run_pipeline.py](../run_pipeline.py) 按固定顺序串联四个独立 runner，任一阶段失败立即中止：

```
输入基因 CSV (+ 背景表型 YAML, DE 表可选)
        │
        ▼
┌─────────────────────┐   ┌──────────────────────┐   ┌────────────────────┐   ┌──────────────────┐
│ BioTheme_Agent      │   │ GenePrioritizer_     │   │ Mechanism_Agent    │   │ Traceviz_Agent   │
│ 1_Enrich 富集分析    │──▶│ Agent                │──▶│ 证据图+方向线索     │──▶│ 溯源网络 HTML     │
│ 2_Themebuild 主题    │   │ 1_Gene_PPI PPI 预测  │   │ 文献扩展(默认开)    │   │ (ECharts 自包含)  │
│ 3_Gene_annotate 注释 │   │ 2_Gene_evidence 打分 │   │ Generator/Reviewer │   │ LLM 解释+可审计   │
│ 4_Evidence_map 映射  │   │ 3_Gene_Rank RRA 排名 │   │ enforce/assemble   │   │ 方案 A 标注层     │
└─────────────────────┘   └──────────────────────┘   │ Narrator 机制文本   │   └──────────────────┘
        │                          │                 └────────────────────┘            ▲
        └──────────────────────────┴───────────────────────────┬──────────────────────┘
                                                             ▼
                                             <output_name>/ 各 agent 镜像子目录
                                             + pipeline.log + timing_summary.{json,md}
```

| 阶段 | runner | 核心产物 | LLM 使用点 |
|---|---|---|---|
| BioTheme | `run_BioTheme_Agent.py` | `2_Themebuild/Thememiner.json`、`4_Evidence_map/{final_mapping,theme_gene_pairs}.json` | 主题命名（step3）；`--experiment_context` 时主题置信度评分 |
| GenePrioritizer | `run_GenePrioritizer_Agent.py` | `3_Gene_Rank/stage2_final_ranking.csv`（RRA 排名）、`2_Gene_evidence/gene_rank.json` | 默认无（仅 `--reason` 生成 Top-50 推荐理由，不参与排名） |
| Mechanism | `run_Mechanism_Agent.py` | `03_final/directed_network.tsv + mechanism_text.md` | Generator/Reviewer/Narrator/全局综合；文献筛选与总结 |
| Traceviz | `run_Traceviz_Agent.py` | `trace_network.html`（自包含离线） | 主题/基因节点解释（缓存增量） |

**两条贯穿全流程的"主线"**：

- **排序感知（rank-aware）**：`stage2_final_ranking.csv` 的 RRA 排名（1 = 最高）是全管线统一的基因优先级——Mechanism 以 top-N RRA 基因为网络锚点，Traceviz 以 rra_rank 决定 Top-N 视图与基因环顺序。
- **证据可溯源**：Mechanism 的每条边挂可引用证据 ID（`EV-*`/`CLUE-*`），Traceviz 的每个 LLM 判断都有方案 A 的统计支撑度审计（corroborated / weak / unsupported / unknown）。

---

## 2. 调度层

### 2.1 阶段执行模型

[run_pipeline.py](../run_pipeline.py) 中：

- `STAGES = ["biotheme", "geneprioritizer", "mechanism", "traceviz"]`，按序执行。
- 每阶段是**独立子进程**（`sys.executable` 运行对应 runner，`cwd=仓库根`），stdout/stderr 合并后实时 tee 到 `<output_name>/pipeline.log` 并同时打印终端。
- 返回码非 0 → `sys.exit(rc)` 立即中止，后续阶段不执行（失败时输出目录里通常只有 `pipeline.log`）。
- `--only <stage>` 优先于 `--from_stage <stage>`（断点续跑/单阶段调试）；各 agent 内部均有缓存签名，已完成计算命中即跳过。

### 2.2 参数传递矩阵

pipeline 按阶段拼装 argv（`ARGV_FNS`），关键转发规则：

| pipeline 参数 | biotheme | geneprioritizer | mechanism | traceviz |
|---|---|---|---|---|
| `--input_genes` | ✔ | —（消费 BioTheme 产物） | —（用 RRA top_n / 自带清单） | — |
| `--background` | — | ✔ | ✔ | — |
| `--species/--species_id/--genome_token` | ✔ | ✔（species 槽传 `--ppi_species`） | — | — |
| `--ppi_species/--ppi_version` | — | ✔ | — | — |
| `--skip_ppi` | — | ✔ | —（PPI 产物缺失自动降级） | — |
| `--de_table` | — | 仅非空时转发 `--de_table` | 显式指定时转发 `--deg_table`（空串=禁用；未指定=Mechanism 默认表） | — |
| `--top_n` | — | — | ✔ | ✔（作 `--top`，缺省 20） |
| `--no_literature` | — | — | ✔（文献扩展默认开启） | — |
| `--no_llm` | — | — | — | ✔ |

默认值：`--species bnapus --species_id 3708 --genome_token ZS11.v0`；`--ppi_*` 缺省继承 `--species/--genome_token`；`--output_name` 缺省 `out/<输入文件名去扩展名>`。`--input_genes`/`--background` 文件不存在直接退出。

### 2.3 目录布局：旧名读写 + adopt/publish

BioTheme 与 GenePrioritizer 的**分析代码内部仍按旧目录名**读写（`enrich_agent/`、`thememiner_agent/`、`geneprofiler_agent/`、`evidence_agent/`、`geneprioritizer_agent/`、`gene_rank_agent/`），两个 runner：

1. 运行**前** `_adopt_legacy_layout`：把已有新布局结果（镜像 `main/agents/` 的 `<Agent>/<步骤>/`）收编回旧名，供缓存续跑；
2. 运行**后** `_publish_agent_layout`：统一发布为新布局。

Mechanism 与 Traceviz 没有该机制，**读侧自适应**：解析输入时"新布局优先、旧编号/扁平旧名回退"（Traceviz 的 `data_loading.resolve()`，Mechanism 的 `_locate()` 同理，均向上回溯最多 3 层父目录）。

### 2.4 日志与两级耗时统计

- 各 runner 在阶段内打印 `[timing] <Agent>/<步骤> <秒>` 标记行（TAB 分隔）；
- pipeline 用正则 `^\[timing\] (\S+)\s+([0-9.]+)\s*$` 逐行捕获，得到 **stage（runner 进程）+ step（agent 分析步骤）** 两级耗时；
- 全部完成后写 `<output_name>/timing_summary.json` 与 `timing_summary.md`（含每步占比表格）。
- Mechanism/Traceviz runner 通过 `_StageTimingStdout` 包装 stdout，按阶段标记行（如 `Generator phase:`、`加载完成`）切分出子段耗时。

---

## 3. 阶一 BioTheme_Agent

**职责**：把一份差异基因清单变成"有统计支撑的功能主题 + 每个基因到主题的带置信度映射"。

### 3.1 1_Enrich：本地 GO/KEGG 富集分析

代码：`agents/BioTheme_Agent/1_Enrich/{enrich_driver.py, enrich.py, rescue.py, gosim/, medcpt.py}`；数据：`main/species/gokegg/`、`main/species/obo_cache/`。

流程（enrich_driver 顺序执行）：

1. **基因 ID 解析**：输入 CSV（单列，允许表头）经 `main/utils/genome_resolver.py` 按物种参考基因组（`main/species/species_reference_genomes.csv`，NCBI 聚合记录 token=`NCBI`）解析到可注释的基因集。
2. **注释映射**：GO term 与 KEGG pathway 的本地基因成员表；GO 侧应用 **true-path rule**——子 term 的基因向上传播给全部祖先 term，保证祖先 term 的交集计数不低估。
3. **超几何过表征检验**：对每个 term 计算

   ```
   p = 1 - HypergeomCDF(k-1; N, K, n)
   ```

   其中 N=背景基因总数、K=term 基因数、n=输入基因数、k=输入∩term。KEGG 通路名经 `go_enrich/kegg_names.py` 归一化。
4. **多重校正**（`go_enrich/enrich_core.py`，方法可配 `--significance_threshold_method`）：
   - **默认 `fdr`（BH）**：`p_adjusted` 即 BH 校正 p 值；
   - 可选 `g_scs`（g:Profiler 式 set count correction）：先解析二分搜索（或 2000 次置换模拟，seed 0）得显著阈值 α_scs，再以 `p_adjusted = min(1, p_value/α_scs × pval_threshold)` 缩放桥接，使判定与 g:SCS 语义对齐；
   - 显著性统一为 `significant = p_adjusted < 0.05`（与 g:Profiler 同语义）：显著 term 落入 `go_sig_terms.json` / `kegg_sig_terms.json`，其余入 `*_nonsig_terms.json`。
5. **driver filter**（g:Profiler 风格）：对存在"父 term 完全被一个更特异子 term 驱动"的情形做层级约简，避免同一条通路父子 term 重复占用主题席位；被滤出的强信号 term 记入 `go_highlighted_terms.json`。
6. **rescue v5 两级救援**（`rescue.py`，设计文档 `rescue_design_v5.md`）：对未过显著性门槛、但与已显著 term 语义/基因上高度一致的 term 做"捞回"：
   - **语义门**：GO 用 Wang 语义相似度（`gosim/wang.py`，基于边权传播的 term-DAG 图相似度，与 IC 无关；公式详见 `SUPPLEMENT_FACTS.md` §1，缓存于 `main/species/wang_sv_cache/`）≥ **0.70**；KEGG 用 MedCPT 句向量余弦 ≥ **0.844**；
   - **基因门**：DAVID 式 kappa 统计量 ≥ **0.35**。kappa 在 **DEG 清单 universe（N=|G| 的 0/1 基因向量）**上计算，衡量两 term 命中基因的重合强度；
   - 两门都过 → 并入 `rescue_filter/go_sig_merged.json`，但**保留 `significant:false`**，绝不冒充统计显著。
7. **输出**（`<out>/BioTheme_Agent/1_Enrich/gokegg/`）：`go_sig_terms.json`、`go_nonsig_terms.json`、`go_highlighted_terms.json`、`kegg_sig_terms.json`、`kegg_nonsig_terms.json`、`rescue_filter/go_sig_merged.json`。每条 term 携带 `{native, name, description, p_value, p_adjusted, term_size, intersection_size, genes, significant, source}`。

### 3.2 2_Themebuild：主题（功能模块）构建

代码：`agents/BioTheme_Agent/2_Themebuild/{thememiner_driver.py, step1_kappa_clustering.py, step2_core_terms.py, step3_llm_theme.py}`。

- **step1 kappa 聚类**：以上一步全部候选 term 为节点，term-term 的 DAVID kappa（0/1 基因向量，universe=DEG 清单）为边权，**kappa ≥ 0.30** 建边，Louvain 社区发现得到初始模块，再做**递归细分**（模块内部重跑聚类直到稳定），得到模块 `M01…Mnn`；无法归入任何模块的 term 进"未分配模块" **M00**（M00 不作为主题，只作为补位池，见 3.4）。
- **step2 核心 term 选取**：模块内每个 term 计算 composite 去重分

  ```
  score = -log10(p_adjusted) × log2(1 + relFE)
  ```

  （relFE 为相对富集倍数），按分排序选核心 term，**kappa > 0.50 的冗余 term 剔除**，每模块最多 **5 个**核心 term。核心 term 即该主题的"骨架描述"。
- **step3 LLM 主题命名**：把核心 term 列表交给 LLM，产出英文主题名 `theme_name` 与 `theme_description`（调用规范见 §7.1；缓存按输入内容哈希，重跑不重复调用）。输出：

  - `Thememiner.json`：`[{module_id, theme_name, theme_description, term_ids(GO, 权威), kegg_pathways(锚定通路)}]`
  - `01_term_table.csv`：全部 term 明细（module/description/source/category/p_value/p_adjusted/significant/rescued/genes，genes 以 `/` 分隔）
  - `03_module_themes.csv`：模块级标签（label_en/label_zh/coherent/n_core/best_p_adjusted/rationale）

### 3.3 3_Gene_annotate：基因功能注释（GeneProfiler）

代码：`agents/BioTheme_Agent/3_Gene_annotate/geneprofiler_driver.py + gene_annotation.py`。

对步骤 1 解析出的每个基因，联表生成功能档案，并附加 KEGG 通路注释。输出 **列式 JSON** `GeneProfiler.json`：`{Gene ID, Function, Family, Domains, Subcellular_location, Gene Ontology, KEGG pathway}`，多值以 `" | "` 分隔（KEGG 内部再以 `;` 分隔多条）。这份注释是后续语义打分（gene_relevance）与机制线索挖掘（§5.3）的注释底座。

### 3.4 4_Evidence_map：三阶段基因→主题映射

代码：`agents/BioTheme_Agent/4_Evidence_map/evidence_map.py`。目标是给**每个输入基因**找到主题归属并给出可解释的置信度。三个阶段按优先级依次执行、天然不重叠：

| 阶段 | 名称 | 逻辑 |
|---|---|---|
| 1a | `Stage1_core_term` | **确定性直接映射**：`01_term_table.csv` 中非 M00 模块的 term 基因，直接映射到该 term 所属主题（semantic_score=null，置信度走核心 term 公式，见下） |
| 1b | `Stage1_unassigned_semantic` | **M00 补位**：只出现在 M00 term 里的差异基因，用 MedCPT 对基因注释 vs 各主题"核心 term 锚点文本"算余弦，补位到最高相似主题；无注释文本的基因留给 Stage2 |
| 2 | `Stage2_semantic_best` | **其余输入基因语义映射**：MedCPT 注释 vs 主题文本余弦（`weighted_sim`），取最优主题；与所有主题的最大相似度 **< 0.60（SIM_THRESHOLD）则丢弃**（宁缺毋滥） |

**置信度体系**（映射质量而非模型分数）：

- 注释质量系数（gene_relevance 的乘性系数，见 §4.2）：

  | 注释情况 | coefficient |
  |---|---|
  | Function+GO 都有（func_go） | 1.0 |
  | 仅 Function（func_only）/ 仅 GO（go_only） | 0.9 |
  | Planteome 表型注释（planteome） | 0.85 |
  | 其他（other） | 0.8 |
  | 无注释（empty） | 0 |

- 核心 term 映射的置信度（半饱和曲线，raw 为该基因命中的核心 term 数等原始计数）：

  ```
  confidence = clip(0.75 + 0.25 · raw/(raw+10) + bonus, 0.75, 1.00)
  ```

  即核心 term 映射**下限 0.75**，随证据量渐近 1.0。
- **Planteome 注入**：`main/species/planteome/` 的植物表型本体注释参与映射，基因带 Planteome 证据时按 0.85 系数入档。

**输出**（`4_Evidence_map/`）：

- `final_mapping.json`：`{genes: [{Gene ID, matches: [{theme_id, confidence, rationale, mapping_source, evidence_terms, semantic_score}]}]}`
- `theme_gene_pairs.json`：逐主题 `{theme_id, Gene ID(空格分隔), theme_confidence, theme_confidence_mode, mean_gene_confidence, core_term_similarity, llm_relevance_score}`
- 中间产物 `stage1_core_mappings.json / stage1_mappings.json / stage2_mappings.json`

---

## 4. 阶段二 GenePrioritizer_Agent

**职责**：在 BioTheme 产物之上，给基因排出**可解释的优先级**——先 PPI 网络证据（外部 API），再主题证据两因子打分，最后三腿 RRA 聚合。

### 4.1 1_Gene_PPI：外部 PPI 预测与特征构建

#### 4.1.1 run_theme_ppi.py —— 按主题的全对 PPI 预测

- **API**：`https://yanglab.hzau.edu.cn/test_ppi`（蛋白互作预测服务；客户端 `client_example.py` 以 importlib 按路径加载为模块 `plant_ppi_client`）。鉴权 key 优先取环境变量 `PPI_API_KEY`，其次 `.api_keys` 文件首个非空非注释行。支持的物种/版本可 `GET /species` 查询（`--ppi_species/--ppi_version`）。
- **组织方式**：读 `evidence_agent/theme_mappings_result.json` 的主题成员，每主题取唯一基因 ID 集合，**按主题**全对预测（同一基因对在不同主题各算一次，产物中按主题保留）。
- **两种执行模式**（服务端单请求蛋白上限 30）：
  - 主题基因 **≤ 30**：切成 ≤30 基因的块，块内 `all_vs_all` + 块间 `cross` 请求（`score_sync` 同步打分）；
  - 主题基因 **> 30**：默认提交**单个异步任务**（submit → 每 3s 轮询，最长 7200s → 取结果）。
- **断点续跑**：`batch_checkpoint.json` 以 `"左块:右块"` 为键，值为 sha256 **请求签名**（覆盖 theme_id/genes/species/version/api_url/block_size）——签名不一致的旧 checkpoint 自动作废；每请求成功即落盘，重跑只补缺。
- **重试**：每请求最多 3 次，5s 起指数退避。
- **主题完整性判定**：`status=="success" ∧ n_failed_requests==0 ∧ n_requested_pairs==n_returned_pairs` 才算 complete。
- **输出**：每主题 `request_metadata.json / ppi_edges.tsv / summary.json / ppi_batched_responses.json`；`--all-themes` 聚合到 `evidence_agent/ppi_api/all_themes/{all_themes_summary.json, all_themes_ppi_edges.json, all_themes_ppi_edges.tsv}`。任一主题失败 → 退出码 2。
- pipeline 的 `--skip_ppi` 直接跳过本步（主题多时 API 耗时以小时计）；后续 network 腿自动降级。

#### 4.1.2 build_ppi_features.py —— 逐基因 PPI 特征

- 度数对主题内**全部基因**初始化（含 0 度基因）；`weighted_degree = Σ partner scores`；
- `ppi_core_score = weighted_degree 在主题内的平均秩百分位`（并列取平均秩）；
- 主题级 `theme_ppi_support` 只在 **complete** 主题上计算；全局 `ppi_support = max`（取 (ppi_core_score, theme_id) 最优的完整主题）；
- 不可用基因标记 `ppi_status="unavailable"`、`ppi_support=None`；`mapping_confidence` 仅作诊断字段。
- 输出：`1_Gene_PPI/ppi_gene_features.json`（schema `ppi-gene-features-v1`）+ `ppi_gene_features_summary.json`。字段：`ppi_support, ppi_best_theme_id, ppi_best_theme_name, ppi_core_score_in_best_theme, ppi_weighted_degree_in_best_theme, …`（Traceviz 会用这份文件回填展示字段）。

### 4.2 2_Gene_evidence：两因子确定性打分（deterministic-medcpt-twofactor-v3）

代码：`agents/GenePrioritizer_Agent/2_Gene_evidence/evidence_score.py`（SCORE_VERSION=`deterministic-medcpt-twofactor-v3`）。**除可选 `--reason` 外全程零 LLM**，打分完全可复现。

**确定性 MedCPT 编码器**（`1_Enrich/medcpt.py` 同款约定）：随机种子 0 + `torch.use_deterministic_algorithms(True)`；masked-mean 池化 + L2 归一化；batch 64、max_len 256；文本哈希 → npz 嵌入缓存（跨运行复用）。

**主题锚点**：主题的锚点文本 = 其 GO/KEGG **term 本身的标准名**（从富集 term 文件建 `term_name_map`，优先级 highlighted>sig>nosig、first-name-wins）——**确定性、不用 LLM 主题名**。term 存在却查不到名字直接报错（防止锚点悄悄缺失）。

**三组公式**：

```
主题侧：
  semantic            = clamp01(mean cos(主题锚点, 背景表型文本))        # MedCPT 余弦
  theme_relevance     = 0.70 × semantic + 0.30 × mean_mapping_confidence
  （theme_relevance 即主题权重 theme_weight，写回 gene_rank.json 的 theme_weights）

基因侧（gene_relevance，"该基因注释与研究背景有多相关"）：
  每个注释视图（Function/GO/…）与背景文本算余弦 → view_similarities
  relevance = mean(view_similarities) × annotation_coefficient    # 系数表见 §3.4

基因×主题（theme_evidence，"主题映射给该基因多少证据"）：
  theme_evidence = 0.70 × max_i(confidence_i × theme_weight_i)
                 + 0.30 × mean_i(confidence_i × theme_weight_i)

融合：
  final_score = 0.50 × gene_relevance + 0.50 × theme_evidence     # FUSION_WEIGHTS
  无背景文本时降级为 final = theme_evidence（FUSION_WEIGHTS_NO_BG）
排序键：(-final_score, -gene_relevance, -theme_evidence, gene_id)
```

**可选 LLM 理由**（`--reason`）：只对 Top-50（REASON_TOP_K）基因、每批 10 条生成推荐理由，**从不参与排名**。

**输出**（`2_Gene_evidence/`）：

- `gene_rank.json`：`{ranking: [{gene_id, final_score, relevance_score, theme_evidence_score, evidence_coefficient, evidence_category, view_similarities, themes:[{theme_id, theme_name, confidence, mapping_source}], top_conf_theme_id/name/confidence, …}], score_version, theme_weights, params}`
- `deterministic/{theme_scores, gene_relevance, run_manifest}.json`（确定性审计副本）

### 4.3 3_Gene_Rank：两阶段 RRA 排名（scheme 3）

代码：`agents/GenePrioritizer_Agent/3_Gene_Rank/{gene_rank.py, utils.py}`。

**Stage 1 连接度预排名**：对 PPI 网络（`load_network` 宽容列名识别 source/target）做**对称化邻接**度数排名，并列以 **k-coreness** 再并列 gene_id 决胜；无网络数据时全零行（人人并列）。

**Stage 2 Robust Rank Aggregation**（Kolde RRA）：

- **三腿（legs）**：`evidence`（final_score，恒参与）、`network`（需网络文件 ∧ 至少一基因 in_network）、`expression`（DE 表中至少一基因 has_de）。缺失的腿**直接从聚合中剔除，不做插补**。
- 每腿转**平均秩**（并列取平均）得 `r_(1) ≤ … ≤ r_(m)`（m=参与腿数）；
- RRA 统计量与 p 值：

  ```
  ρ   = min_k BetaCDF(k, m, r_(k))        # Beta(k, m−k+1) 次序统计量 CDF，
                                          # Lentz 连分数法正则化不完全 Beta 函数
  p   = min(ρ × m, 1)
  ```

- 排序键 `(rra_p, mean_leg_rank, gene_id)`；
- `rra_best_k` 记录驱动 p 值的最小次序统计量条数（供 Traceviz 悬浮窗标"哪些腿真正在推这个基因"）。

**输入解析**（utils.py，"v2f_io"）：`_locate` 向上 3 层找文件；display id 经 `zs11_display_id` 模块换友好名（BnaC09G0239100ZS → BnaWRKY8.C09），`gene_id_mapping.csv` 兜底。

**输出**：`3_Gene_Rank/stage2_final_ranking.csv`，列含 `rank, gene_id, display_id, rra_p, rra_rho, mean_leg_rank, rra_best_k, rank_evidence/network/expression, evidence_raw, network_degree, expression_raw, in_network, has_de` + `run_summary.txt`。**这是全管线的统一基因优先级表。**

---

## 5. 阶段三 Mechanism_Agent

**职责**：在 top-N 优先基因上构建**有向、逐边挂证据**的基因调控网络，并生成严格贴合网络的机制文本。
代码：`agents/Mechanism_Agent/mechanism_generator_rank_aware.py`（约 4500 行，`gene-regulatory-network-v2`）。设计原则：**网络优先、零外部 TF 数据库**——所有方向判断只能来自管线内部的可审计证据，文献只许支撑"无向关联"，绝不许证方向。

### 5.1 分析范围与输入

- 范围优先级：`--gene_ids` > `--input_genes` CSV > **RRA top-N**（默认 20）；另有 `--top_families`（按家族 final_score 总和取前 N 家族全部基因）。
- 输入（读侧自适应布局）：Thememiner.json、4_Evidence_map 注释/映射、PPI 边（可选）、gene_rank.json、stage2_final_ranking.csv、背景 YAML、DE 表（可选）。
- `max_genes=300` 上限；`--dry_run` 只出分批计划（0 LLM 调用）。

### 5.2 证据图（可引用证据 ID）

为每个基因/每对基因建**证据节点**，全部带稳定 ID，供 Generator/Reviewer/Narrator 及最终 TSV 引用：

| ID 形态 | 内容 |
|---|---|
| `EV-G-<gene>-<FIELD>` | 基因注释字段证据（GO/Family/Domains/Subcellular/Planteome/KEGG…） |
| `EV-PPI` | PPI 预测边（分数 ≥ `ppi_edge_min=0.5`） |
| `EV-THEME` | 共享主题关联（映射置信度 ≥ `shared_theme_conf_min=0.75`） |
| `EV-LIT-<gene>` | 文献总结证据（§5.5） |
| `CLUE-nnnn` | 方向线索（§5.3） |

### 5.3 方向线索挖掘（clue mining）

对注释文本做**本地正则挖掘**，四类**相互独立**的方向线索 + 一类非独立线索：

1. `phosphorylate`（磷酸化修饰关系）
2. `ubiquitinate`（泛素化降解关系）
3. `signal`（信号转导描述）
4. `regex_tf`（转录因子调控：注释命中 TF 家族/调控动词模式）
5. `expression_sign`（**非独立**：DE 表中靶基因的表达方向，只能给已有方向的边做一致性校验，不能独立定方向）

另有 **regulator flags**：6 类正则标志（TF/激酶/泛素连接酶等），从 Family/Domains 等字段检测（Function 字段排除在外，避免叙述性文字误报）。这些 flag 进 Generator/Reviewer 的 prompt，但**不构成方向证据**。

### 5.4 表达方向扩展（DE 表）

`load_expression` 支持多表（可重复 `--deg_table`，标签 rep1/rep2/...）：

- `padj ≤ 0.05`（列缺失自动跳过显著性过滤）；`logfc_min=1.0`——低于此 |log2FC| 的 `expr_status` 降级 weak；
- `baseMean` 四分位分桶表达量等级；低表达 → **not usable**（不参与方向判断）；
- 多表冲突取**保守 logFC**（符号不一致即标冲突）；状态聚合而非平均。
- Mechanism runner 默认表 `input-clean-new/merged_DE_results_final_DEG.csv`（gene/combined_logFC/padj/baseMean 列），`--deg_table ""` 显式禁用（pipeline 的 `--de_table ""` 即转发到这里）。

### 5.5 文献扩展（默认开启，`--no_literature` 关闭）

`00_literature/` 缓存目录 + LLM 筛选/总结，逐基因执行：

1. **四源检索梯**：Europe PMC → PubMed（决定性源）；OpenAlex + Crossref 增补。去重键合并；候选池硬上限 **50**（LIT_POOL_HARD_CAP）。
2. **LLM 相关性筛选**：4 布尔判断（注释/GO+KEGG 相关、表型条件相关…），每批 6 篇（LIT_FILTER_CHUNK）；**本地按布尔结果重算选择**，不信任 LLM 自选列表；命中再进入总结。
3. **LLM 摘要**：结构化 `{phenotype_relevance, regulatory_findings[], summary}` → 作为 `EV-LIT-<gene>` 证据入图。**文献永远只能支撑无向关联与 rationale。**
4. 缓存 schema `LIT_CACHE_SCHEMA=6`；输出目录清空时**文献缓存保留**（免重检索）。
5. 并发 `--lit_workers 4`；`--ncbi_api_key` 可把 E-utilities 限速 3/s 提到 10/s。

### 5.6 分批（build_batches）

- universe ≤ `batch_size(15)`：单批；
- 大连通分量：**滑窗** `step = batch_size − overlap(3)`；
- 每 payload 基因对证据上限 `DEFAULT_PAIR_EVIDENCE_MAX=15`（`cap_pair_evidence`：**PPI 优先、RRA 位次加权**的选择，并保证 top-5 RRA 基因每对至少可见 2 条证据 `MIN_TOP_VISIBLE=2`）。

### 5.7 Generator（LLM 生成候选边）

schema v2 **边优先**（edges-first）输出：每条边 `{source, target, relation(activate/repress/…枚举), evidence_ids[], clue 系引用}`。

硬约束（prompt + 校验器双重强制）：

- **方向只能来自独立线索**（phosphorylate/ubiquitinate/signal/regex_tf 四类之一）；无线索 → 只许 undirected 关联；
- activate/repress 必须与 `expression_sign` **方向一致**（不一致会被 Reviewer/enforce 拍掉）；
- `rra_rank` 锚定：prompt 中给每基因 RRA 位次，引导高排名基因作调控源；
- 证据 ID 必须真实存在于 payload（校验器拒幻影 ID）。

并发 `--generator_workers 8`。

### 5.8 Reviewer（独立审计）

- **证据不相交**（evidence-disjoint）：Reviewer 看到的注释/GO/Family/Domains/Subcellular/Planteome/KEGG、regulator flags 与完整复现材料，但**不复用 Generator 的推理**，独立判断每条边；
- 规则集 R1–R5 + **R8**（DEG 数据存在时启用）；
- **只许降级不许升级**（downgrade-only）：可以把 directed 降为 undirected、把边判 invalid，不能反向加强；
- `--no_review` 可跳过（不建议）；并发 `--reviewer_workers 8`。

### 5.9 本地 enforce（五条硬规则 + 表达可用性）

`enforce_edges` 程序化过滤，LLM 说什么都没用：

1. `foreign_gene`：边端点不在基因清单；
2. `phantom_evidence`：引用不存在的证据 ID；
3. `sign_inconsistent`：activate/repress 与表达符号矛盾；
4. `no_directional_clue`：有方向却无四类独立线索之一；
5. `R4_source_flag_missing`：源基因缺相应 regulator flag；
6. `expression_unusable`：表达数据不可用却用作方向依据。

### 5.10 assemble：合网与 S0–S3 分级

`assemble_network`：

- 多批边**去重合并**；同对冲突按 `(n_sources, pass, n_evidence)` 强度仲裁；
- 每边 `evidence_sources` = {clue, association, expression} 的命中集合（expression 计入要求 level=high 或 None）；**tier = "S"+min(3, len(sources))，无源 S0**——即 S3 边同时有线索、关联、表达三类独立来源，可信度最高。

### 5.11 Top-N 中心性维持（rank_boost）

`_ensure_top_rank_centrality`：让 **top-3 RRA 基因成为网络 hub**（度数严格递减）。若证据边不足以支撑，程序化补 **rank_boost 引导边**：目标度 = `非锚点最大度 + (k−1) + (k−i)`（带 floor/prev_actual 双重封顶）。这类边**零证据**，在一切下游消费中被单列（TSV 的 evidence_types 标 rank_boost、Traceviz 画虚线且 prov=derived、展示层禁止作机制归因）。

### 5.12 模块与 Narrator（机制文本）

- **modules** = 最终网络的连通分量（module_id + 成员 + 摘要统计，摘要为**确定性程序生成**）；
- **Narrator**：把网络（边表+证据）交给 LLM 生成机制叙述，**≤3 轮 corrections_required 反馈环**：本地从文本抽三元组（动词正则、别名表、120 字符窗口对齐；被动语态/明确 hedge 豁免），**文本中的每个三元组必须 ⊆ 边集**，否则打回修正；
- **可选 Pass 2 全局综合**（`--global_synthesis`，≥2 模块时）：跨模块全局叙事，输入只来自确定性模块摘要。

### 5.13 输出目录

```
Mechanism_Agent/
├── 00_literature/   逐基因文献 JSON + literature_summary.json（跨运行保留）
├── 00_evidence/     证据图与方向线索（含 EV-LIT-*；可离线回查）
├── 01_generator/    Generator 中间产物
├── 02_review/       Reviewer 审计中间产物
├── 03_final/        directed_network.tsv + network_summary.json + mechanism_text.md (+README)
├── 04_global/       --global_synthesis 时的全局叙事
├── batches/         分批计划（dry-run 也产出）
├── errors/          失败记录
└── run_manifest.json  运行配置 + phenotype_terms（Traceviz 的表型锚定来源）
```

`directed_network.tsv` 列：`source, target, relation, tier, evidence_types(; 分隔，可含 rank_boost), evidence_ids, logfc_consistency, verdict, hedged`。

---

## 6. 阶段四 Traceviz_Agent

**职责**：把前三阶段全部产物组织成**单文件离线交互 HTML**（Gene Provenance Network），并对所有 LLM 判断叠加**可审计的统计标注层（方案 A）**。
代码：`agents/Traceviz_Agent/{build_trace_network.py, data_loading.py, graph_builder.py, llm_explain.py, provenance.py, html_renderer.py, templates/, vendor/}`。

### 6.1 数据加载（data_loading.py）

- **多代布局回退**：`resolve()` 按 `_DIRS` 表"新布局（镜像 main/agents）→ 旧编号 → 扁平旧名"取第一个存在的路径（如 enrich: `BioTheme_Agent/1_Enrich` → `enrich_agent`）。
- **GO/KEGG 双索引**：`load_term_stats`（优先级版：go_sig_merged → go_nonsig → go_highlighted；kegg_sig → kegg_nonsig）供展示；`load_term_stats_all`（**并集版**：genes 取并集、p 取最小、rescued 取或，01_term_table 的 rescued 字段优先）**专供审计**——优先级覆盖会让被覆盖文件的基因丢失，制造假的 unsupported。
- **PPI 伙伴**：`all_themes_ppi_edges.json` → 每基因 top-8 伙伴（同伙伴跨主题取最高分 + 主题列表 ≤6）+ `pair_best` 逐对最优分索引（同基因对各主题打分的最大值）。
- **RRA 排名**：`stage2_final_ranking.csv` 全字段载入（三腿位次/原始值/rra_best_k…），缺失时回退 genes_order 垫底。
- **文献**：`00_literature/*.json` → 每基因 `{papers[全部论文, abstract 截 900 字符], summary_text}`；构建期经 **PubMed esummary** 批量补 authors（前 3 位 + et al.）/journal/title（50 篇/批，缓存 `Traceviz_Agent/pubmed_cache.json`，网络失败优雅降级）；**HTML 全英文要求**：CJK 题名/期刊用 PubMed 英文记录替换，无英文记录则置空跳过。
- **表型锚定**：Mechanism `run_manifest.json` 的 `phenotype_terms`。
- **展示名映射**（可选）：数据集根 `top20_gene_symbols.csv` / `gene_symbol_map.csv` → `{display_id, symbol, chromosome}`。
- **机制网络**：`03_final/directed_network.tsv` + `network_summary.json`；`rank_boost` 边按 evidence_types 关键字单列。
- **PPI 腿回填**：gene_rank.json 由不含 PPI 腿的运行生成时（fusion_weights 无 ppi_support），从 `1_Gene_PPI/ppi_gene_features.json` 权威回填 `ppi_support` 等字段。
- **M→T 重命名**：展示层主题 id `M01→T01`（所有 join 完成后单遍统一）。

### 6.2 图构建（graph_builder.py）

**节点/边形态**（7 类节点，`NODE_SIZE=22` 统一尺寸）：

| 节点类别 | id 形态 | 含义 |
|---|---|---|
| Gene | `gene:<gid>` | 基因（标签用 display_id；payload 含 RRA 三腿块/伙伴 top-4/文献/公式快照/llm_dependency） |
| Evidence score | `comp:<gid>:score` | **合并节点**：gene_relevance 与 theme_evidence 两分量并列展示（公式/数值/逐主题记录/主导项分析） |
| PPI degree | `comp:<gid>:ppi` | RRA network 腿连接度 + 迷你 PPI 网络 top-8 |
| Theme | `theme:<Txx>` | 主题（payload 含成员表/审计结果） |
| GO/KEGG terms | `gokegg:<Txx>` | **单节点合并** GO 条目（Thememiner term_ids 为 GO 权威）+ KEGG（锚定通路 + 富集交叠） |
| Literature / Mechanism | `lit:<gid>` / `mech:<gid>` | LLM 解释卡片节点（§6.4） |

**边**：`score_component`（gene→两分量节点）、`gene_theme`（**Score→Theme**，value=映射置信度，线宽 `1.0+3.0×conf`，挂 `sup` 支撑度 + `flag`）、`theme_terms`（theme→gokegg）、`mechanism`（**top-N 基因互作边上画布**：证据边红色实线携带 relation/tier/evidence_types；rank_boost 灰色虚线、prov=derived）、`card_link`（卡片连线）。

**排序感知**：`genes_order` 按 rra_rank 升序（与 Mechanism top-N 锚定集一致）；`rank_of` 统一位次（RRA 未覆盖者 genes_order 垫底）；**位次唯一来源是 RRA，final_score 只作分值展示**。

**伙伴面板**（悬浮窗 PPI 行 top-4）：机制网络真实证据边伙伴按 `pair_best` 逐对最优分降序；**同染色体只留最强一个**（AACC 多倍体去重）；回退全库 PPI top-4；分数只来自 all_themes_ppi_edges，不虚构。

**公式快照内嵌**：REL/TW/EVI/FINAL/PPI 五条公式逐字取自产分代码并写进 Score 节点 payload 与 meta.formulas（可视化与产分公式强制一致）。

### 6.3 LLM 解释（llm_explain.py，v6 缓存 schema）

- **调用规范**：temperature 0.3、max_tokens 8192、`response_format=json_object`、GLM thinking 默认 disabled（Kimi/DeepSeek 特例处理，见 §7.1）；连续调用间隔 ≥1s 节流；429 尊重 Retry-After 指数退避，共 6 次尝试。
- **缓存**：`llm_cache.json`，key=sha256(version+model+kind+inputs)，version=6；换模型/换输入自动失效；`--llm_cache_only` 只回放缓存不发起调用。
- **主题解释**：输入 GO 条目（≤24 条）+ KEGG 锚定 + 统计 → 输出一句 ≤45 词英文主题释义 + ≤5 个核心 term_id（**用已知 term_id 集合过滤幻觉 ID**）。
- **基因解释**（取 genes_order 前 `--llm_genes` 个，与默认 Top-N 视图一致）：输入 = RRA 三腿（p/best_k/used_for_pvalue）+ 注释 + 最优 GO/KEGG + top 主题 + PPI 伙伴 + **全部检索文献（含 abstract）+ studied_phenotype**。严格两步工作流：
  1. `reported_evidence`：全部文献的集体报道总结（聚焦与所研究表型的关联，逐篇 `[n]` 引用；无相关文献时输出规定句式"No directly relevant published evidence was retrieved…"）；
  2. `mechanism_inference`：**只准用** (a) 注释信息 (b) 上一步总结过的文献——不得引用其他论文、不得捏造。
- **文献列表逐字取自检索数据**（模型不转抄题录，从根上杜绝幻觉条目）；两段文本中超出编号域 1..N 的 `[n]` 引用一律删除；
- **References 过滤**（2026-10 展示规则）：HTML 只保留两段解释**实际引用**的文献——组合式标记 `[12,14]`/区间 `[1-3]` 均可解析展开，取两段并集重编号 1..K 并同步重映射正文标记；**缓存存完整列表**（可复用），payload 用过滤后展示副本。

### 6.4 卡片节点（attach_card_nodes）

为带 LLM 解释（payload.llm 非空）的基因补挂：`lit:<gid>`（灰方块，悬浮窗展示 Reported evidence + 引用）与 `mech:<gid>`（红三角，展示基因卡 Top-confidence theme 以下内容），连线方向 `mech→gene`、`mech→lit`、`lit→gene`（card_link，prov=llm）。卡片 payload 只带 gene_id/display_id，运行时回查基因节点渲染（控制 HTML 体积）。`--no-llm` 或缓存未命中则无卡片。

### 6.5 方案 A：可审计 LLM 标注层（provenance.py）

每个节点/边带 `prov` 类别（`llm / hybrid / statistical / derived`），核心机制：

- **COMPONENT_TAINT**（final_score 各分量的"LLM 含量"系数）：`gene_relevance 0.5`（注释部分经 LLM 语义映射）、`theme_evidence 1.0`（主题命名/映射全链 LLM）、`ppi_support 0.0`（纯 API 预测）；

  ```
  llm_dependency = Σ(w_i · s_i · taint_i) / Σ(w_i · s_i)    # w=fusion 权重, s=分量分值
  ```

  写进基因节点（顶层 `dep` 字段供前端视觉编码）与 meta.audit（mean/median/p90/top30）。警告阈 `DEPENDENCY_WARN=0.60`。
- **gene→theme 支撑度审计**（`evaluate_support`）：对每个 (gene, theme) 映射断言，检查该基因是否出现在该主题 term 的**富集统计基因列表**中（别名归一化：大写 + 剥离 `.\d+` 异构体后缀 + 别名表）：

  | level | 判定 |
  |---|---|
  | corroborated | 命中 ≥1 个**显著** term（p_adj < SIG_ALPHA=0.05） |
  | weak | 只命中非显著/rescued term |
  | unsupported | term 都有统计但基因不在任何基因列表 |
  | unknown | term 缺统计（无法核查） |

  **flag 条件 = unsupported ∧ confidence ≥ FLAG_CONFIDENCE(0.70)**——LLM 非常自信却查无实据的映射才亮旗。
- **主题级审计**（`audit_theme` + `theme_flags` 五类旗）：`rescue-heavy`（rescued 占比 >50%）、`no-significant-term`、`confidence-similarity-gap`（conf≥0.7 而 sim<0.3）、`incoherent-but-confident`、`terms-missing-from-enrichment`。审计结果回填主题节点 payload.audit，摘要进 meta.audit（无浏览器环境可 diff/入 CI）。
- 汇总警告比：`UNSUPPORTED_WARN_RATIO=0.30`、`RESCUED_WARN_RATIO=0.50`。

### 6.6 自检（verify_bundle，①–⑯）

渲染前结构性校验，任一失败抛错中止：① 基因节点数==ranking 行数；② 分量节点==2×基因数；③ 主题数；④ gene_theme 边数==final_mapping 配对数；⑤ 每主题 GO 条目数==term_ids；⑥ GO term 统计字段完整；⑦ KEGG 锚定==kegg_pathways；⑧ gokegg 节点==主题数；⑨ 各类 payload 必填字段；⑩ M→T 重命名一致；⑪ 机制边/rank_boost 计数核对 + **RRA genes_order 一致**；⑫–⑯ provenance 审计段（支撑度分布/flag 数/依赖度统计/主题旗/阈值快照）。构建元信息与审计摘要写 `build_meta.json`。

### 6.7 自包含 HTML 渲染（html_renderer.py + templates/trace_network.html.j2）

- 渲染前 `_strip_lit_payloads`：把文献 abstract/原始 payload 从数据岛剥离（abstract 只作 LLM 输入，不进 HTML 防体积膨胀）；
- `esc_json` 转义 `< > &` 与 U+2028/2029，防 `</script` 逃逸；
- **ECharts 5.5.1 全量内联**：vendor 缓存优先（`--refresh_echarts` 强制更新）；缺失时按 3-CDN 兜底链下载，校验 `ECHARTS_MIN_BYTES=100000` 防残缺；**宁可失败也不产出引用 CDN 的 HTML**——产物双击 `file://` 即可离线打开（典型 1~10 MB）。

**输出**：`Traceviz_Agent/{trace_network.html, llm_cache.json, build_meta.json}`。

---

## 7. 共享基础设施

### 7.1 LLM 配置与调用规范

- **单一配置源** `main/.env`：`GLM_BASE_URL / GLM_API_KEY / GLM_MODEL_NAME`（旧键 `BASE_URL / API_KEY / MODEL` 回退），`GLM_THINKING` 控制思维链；优先级 CLI 参数 > 真实环境变量 > .env。
- 统一调用模式（Mechanism `call_json_llm` / Thememiner step3 / Traceviz `call_glm` 同款约定）：
  - `response_format=json_object`，JSON 围栏/散文包围自动剥除（括号深度配平解析兜底）；
  - temperature：结构化 JSON 生成用 0（Mechanism），解释性文本 0.3（Traceviz）；
  - **thinking 默认 disabled**（让 JSON 直接落在 content；GLM/Kimi/DeepSeek 各有特例：Kimi 关推理须 temperature=0.6，DeepSeek thinking 是顶层参数）；
  - 重试带 429 感知（尊重 Retry-After）+ 校验器驱动重试（Mechanism 8 次、Traceviz 6 次）；
  - 调用间隔节流（Traceviz ≥1s）。
- **各阶段 LLM 边界**：LLM 只做"不可计算的事"（命名、总结、解释、审计判断），**从不进入打分与排名路径**；GenePrioritizer 默认零 LLM。

### 7.2 MedCPT 句向量编码器

`BioTheme_Agent/1_Enrich/medcpt.py`：BioTerm 库 MedCPT 模型的**确定性封装**（种子 0、确定性算法、masked-mean + L2、batch 64、max_len 256），文本哈希 npz 缓存。被 1_Enrich（KEGG 语义门）、4_Evidence_map（语义映射）、2_Gene_evidence（背景/锚点/注释编码）共用；嵌入缓存还集中在 `main/species/{evidence_embedding_cache, gene_rank_embedding_cache}`。

### 7.3 GO 语义相似度（gosim）

`BioTheme_Agent/1_Enrich/gosim/{wang.py, ic.py}`：**Wang 图语义相似度**（基于边权在 term-DAG 上的传播，S 值聚合；流程实际使用），缓存 `main/species/wang_sv_cache/`。用于 rescue v5 语义门（≥0.70）。`ic.py` 另实现 Resnik/Lin/Rel/Jiang 四种 IC 型相似度，**已导出但流程未调用**。完整公式见 `SUPPLEMENT_FACTS.md` §1。

### 7.4 物种与参考数据（main/species/）

| 目录/文件 | 内容 |
|---|---|
| `species_reference_genomes.csv` | 物种↔参考基因组 token（`genome_resolver.py` 解析输入基因用；NCBI 聚合记录 token=`NCBI`） |
| `gokegg/` | GO/KEGG 本地成员表 |
| `obo_cache/` | GO 本体 OBO 缓存（true-path 用） |
| `planteome/` | Planteome 植物表型本体注释（证据映射注入） |
| `gene-info/`、`id_xref/` | 基因信息与 ID 交叉引用 |
| `evidence_embedding_cache/`、`gene_rank_embedding_cache/`、`wang_sv_cache/` | 语义计算缓存（跨数据集复用） |
| `crop_species_mapping.tsv`、`species_genome_tokens.csv` 等 | 物种映射辅助表 |

### 7.5 utils

`main/utils/utils.py`（通用 IO/日志）与 `main/utils/genome_resolver.py`（按物种参考基因组解析/归一输入基因 ID）。

---

## 8. 输出目录全景

一次完整成功运行后 `<output_name>/` 结构：

```
<output_name>/
├── pipeline.log                      # 各阶段实时日志（tee）
├── timing_summary.json / .md         # stage + step 两级耗时
├── BioTheme_Agent/
│   ├── 1_Enrich/gokegg/*.json + rescue_filter/go_sig_merged.json
│   ├── 2_Themebuild/{Thememiner.json, 01_term_table.csv, 03_module_themes.csv, …}
│   ├── 3_Gene_annotate/GeneProfiler.json
│   └── 4_Evidence_map/{final_mapping.json, theme_gene_pairs.json, stage*.json}
├── GenePrioritizer_Agent/
│   ├── 1_Gene_PPI/…(各主题) + all_themes/ + ppi_gene_features{,_summary}.json
│   ├── 2_Gene_evidence/{gene_rank.json, deterministic/*.json}
│   └── 3_Gene_Rank/{stage2_final_ranking.csv, run_summary.txt}
├── Mechanism_Agent/
│   ├── 00_literature/ 00_evidence/ 01_generator/ 02_review/ batches/ errors/
│   ├── 03_final/{directed_network.tsv, network_summary.json, mechanism_text.md}
│   ├── 04_global/（可选）
│   └── run_manifest.json（含 phenotype_terms）
└── Traceviz_Agent/
    ├── trace_network.html            # 自包含离线溯源网络
    ├── llm_cache.json                # LLM 解释缓存（内容哈希，增量补算）
    ├── build_meta.json               # 构建元信息 + provenance 审计段
    └── pubmed_cache.json             # 文献作者/期刊补齐缓存
```

关键"交接文件"（下游消费上游的契约）：

| 文件 | 生产者 → 消费者 |
|---|---|
| `Thememiner.json` / `01_term_table.csv` | BioTheme → GenePrioritizer/Mechanism/Traceviz |
| `final_mapping.json` / `theme_gene_pairs.json` | BioTheme → GenePrioritizer（锚点/置信度）/Traceviz（溯源） |
| `all_themes_ppi_edges.json` / `ppi_gene_features.json` | GenePrioritizer(1) → Mechanism（EV-PPI）/Traceviz |
| `gene_rank.json` | GenePrioritizer(2) → Mechanism/Traceviz（分数分解） |
| `stage2_final_ranking.csv` | GenePrioritizer(3) → Mechanism（top-N 锚点）/Traceviz（位次） |
| `directed_network.tsv` + `network_summary.json` | Mechanism → Traceviz（机制边上画布） |
| `00_literature/*.json` + `run_manifest.json(phenotype_terms)` | Mechanism → Traceviz（解释 grounding/表型锚定） |

---

## 9. 设计要点小结

1. **确定性优先**：排名链路（富集统计→映射置信度→两因子打分→RRA）全程可复现、零 LLM；MedCPT 固定种子 + 嵌入缓存。LLM 只出现在命名、解释、审计这类"不可计算"环节，且全部有内容哈希缓存。
2. **证据分级与诚实标注**：rescue 的 term 保留 `significant:false`；机制边按来源数分 S0–S3；rank_boost 引导边全程单列、明示"零证据、仅维持拓扑"；文献只许证关联不许证方向。
3. **多层防线防 LLM 幻觉**：Generator 的 ID 校验器 → 证据不相交的 Reviewer（只许降级）→ 本地 enforce 硬规则 → Narrator 三元组 ⊆ 边集校验 → Traceviz 的引用编号域清理 + term_id 白名单 + 方案 A 支撑度审计。
4. **可审计性**：每个 LLM 判断都能回溯到统计（`sup`/`flag`/`llm_dependency`/`theme_flags`），审计摘要独立成 JSON 可 diff、可入 CI。
5. **工程可用性**：断点续跑（checkpoint 签名、adopt/publish、缓存 schema 版本化）、失败即停（非 0 退出码）、两级耗时统计、离线自包含产物。
