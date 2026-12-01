# BioTheme_Agent — 富集分析、主题构建、基因注释与证据映射

> 源码位置：`main/agents/BioTheme_Agent/`，四个步骤子目录：
> `1_Enrich/`（GO/KEGG 富集 + rescue 挽救）、`2_Themebuild/`（kappa 聚类 → 核心 term → LLM 命名）、
> `3_Gene_annotate/`（基因功能注释）、`4_Evidence_map/`（三阶段基因-主题证据映射）
> 入口脚本：`run_BioTheme_Agent.py`

## 1. 整体职责

**"差异基因列表 → 生物学功能主题 → 基因-主题证据映射"的四阶段自动化分析 agent**：

- **`1_Enrich/`**：对输入基因列表做 GO 与 KEGG 过度代表性分析（ORA，本地超几何或 g:Profiler 在线后端），
  统一结果格式并划分为显著/非显著集合；随后用 **v5 两步级联 rescue**（语义门控 + kappa 基因门控）把
  "统计上不显著、但与显著条目语义相近且有基因重叠支持"的条目挽救回来。全部为确定性计算，不调用 LLM。
- **`2_Themebuild/`**：把阶段 1 合并后的显著+rescued GO/KEGG term 表做
  **kappa 聚类 → 模块内核心 term 去冗余 → LLM 主题命名** 三步流水线，最终产出
  `Thememiner.json`（主题列表，含 `module_id/theme_name/term_ids/kegg_pathways`），供下游 agent 消费。
- **`3_Gene_annotate/`**：纯本地表格操作，把输入基因经 `ReferenceGenomeResolver` 做 ID 解析后与
  物种 gene-info 注释表左连接，产出统一功能注释表 `GeneProfiler.json`（+ ID 转换表）。
- **`4_Evidence_map/`**：三阶段（确定性 term 直接映射 → M00 语义补位 → 全量语义映射）把输入基因
  映射到阶段 2 的主题上，产出 `final_mapping.json` / `theme_mappings_result.json` /
  `theme_gene_pairs.json`，供 GenePrioritizer 打分与 Mechanism 建网消费。

设计目标：**所有 term 全部保留、无丢弃**（不参与聚类的归入 `M00_unassigned`）；聚类无有效模块时
写 `_NO_THEMES` 哨兵，`run_thememiner` 检测后跳过 step2/3（注意：调度层 run_pipeline/runners
**并不检测**该哨兵——代码注释中"run_pipeline 检测后跳过后续阶段"是未实现的期望；实际效果是
无 `Thememiner.json` 产出，后续依赖主题的阶段因缺输入而失败或跳过）。

## 2. 输入与调用方式

### 2.1 入口脚本机制（`run_BioTheme_Agent.py`）

- 用 `importlib.import_module` 按绝对点路径加载四个步骤模块
  （`agents.BioTheme_Agent.1_Enrich.enrich_driver`、`...2_Themebuild.thememiner_driver`、
  `...3_Gene_annotate.geneprofiler_driver`、`...4_Evidence_map.evidence_map`——数字开头目录无法普通 import）；
  `sys.path` 注入 `main/` 与 `main/utils/`（`from genome_resolver import ...` 兼容）。
- `run_biotheme_agent(config)` 顺序执行四阶段，每阶段打印
  `[timing] BioTheme_Agent/<步骤> <秒>` 供 pipeline 汇总，返回四阶段结果的合并字典；
  `1_Enrich`/`2_Themebuild` 调 driver 的 `run_enrich`/`run_thememiner`，
  `3_Gene_annotate` 调 `run_geneprofiler`，
  `4_Evidence_map` 经 `sys.argv` 驱动 `evidence_map.main()`（其 argparse 会改写模块级全局变量）。
- **新旧目录布局兼容**：agent 代码内部写死旧目录名，运行期 `_adopt_legacy_layout`（按路径层数**升序**）
  把新布局结果搬回旧名（`enrich_agent/`、`thememiner_agent/`、`geneprofiler_agent/`、`evidence_agent/`）
  供缓存续跑与步骤间衔接；结束后 `_publish_agent_layout`（按路径层数**降序**，嵌套的 `ppi_api` 先移出）
  统一发布回新布局；`evidence_agent/ppi_api` 对应 `GenePrioritizer_Agent/1_Gene_PPI`（仅归位用）。
- LLM 凭证从 `main/.env` 读（优先 `GLM_BASE_URL/GLM_API_KEY/GLM_MODEL_NAME`，driver 层另回退
  无前缀的 `BASE_URL/API_KEY/MODEL` 旧命名），可用 `--api_url/--api_key/--model` 覆盖；共两个
  调用点——step3 主题命名（无 key 时只写 prompt 并跳过命名）与 step4 证据映射的 `context`
  主题置信度模式（无 key 时退化为仅核心词相似度，见阶段 4）。

### 2.2 关键默认参数

| 参数 | 默认值 |
|---|---|
| `--input_genes` | `input-clean-new/DEG__M_N_intersection_genes.csv`（单列基因 CSV。**表头兼容性注意**：仅 `2_Themebuild` 的基因计数会自动剔除 `gene/genes/gene_id/geneid/id` 表头；`1_Enrich` 与 `3_Gene_annotate` 的 `read_genes` 不剔表头，首行若为表头会被当作基因 ID 送入解析——建议输入不带表头） |
| `--species / --species_id / --genome_token` | `bnapus` / `3708` / `ZS11.v0` |
| `--medcpt` | `main/embedding_model/medcpt` |
| `--use_local_go_db / --use_local_kegg_db` | `true` / None（None 时跟随 GO 开关） |
| `--significance_threshold_method / --pval_threshold` | `fdr` / `0.05` |
| rescue 系列 | `rescue_min_positive/negative=8`、`null_permutations=200`、`rescue_random_seed=0`、`rescue_q_threshold=0.05`、`go_rescue_p_adjusted_min/max=0.05/0.25`、`go_rescue_mica_ic_percentile=0.75`、`go_rescue_min_lin_similarity=0.70`、`go_rescue_min_shared_deg=3`、`go_rescue_overlap_q_threshold=0.05`、`go_rescue_min_candidate_coverage=0.50`。**v4 遗留说明**：其中仅 `go_rescue_min_lin_similarity`（语义门控阈值 0.70，参数名是 v4 Lin 法残留——gosim 包完整移植了 IC 法 Resnik/Lin/Rel/Jiang，v5 实际用 Wang）与 `go_rescue_min_shared_deg`(3) 参与 v5 计算，其余参数（含 coverage）不生效、只进缓存签名 |
| step1 聚类 | `resolution=1.0`、`kappa_edge=0.30`、`q_split_threshold=0.35`、`min_intersection=3`、`max_term_size=2000` |
| step2 核心 | `kappa_redundant=0.50`、`n_core_max=5` |
| step3 分批 | `--llm_batch_min_modules/--llm_batch_size/--llm_batch_workers/--llm_dedup_max_rounds` 默认 None（用 agent 内置值：模块数 > 20 才分批、批大小 16、3 workers、去重最多 3 轮） |
| 3_Gene_annotate 注释目录 | `--gokegg_dir/--gene_info_dir/--id_xref_dir/--species_ref_csv` 默认 `main/species/` 下对应子目录 |
| 4_Evidence_map | `--sim_threshold`/`--theme_text_mode`/`--theme_conf_mode`/`--context_weight`/`--encoder` 默认 None（用 agent 内置值：`0.60`/`anchors`/`mean`/`0.7`/`auto`）；给 `--experiment_context` 且未显式指定 mode 时 `theme_conf_mode` 自动切 `context`；`--skip_planteome` 关。注意 `--context_weight` 仅写入输出元数据、不参与计算（见阶段 4） |

## 3. 分析步骤详解

### 阶段 0：基因解析（调用共享模块）

- `read_genes`：读 CSV（`utf-8-sig`）取每行第一列非空值。
- `resolve_genes`：按 `(species_id, genome_token)` 精确匹配 `main/species/species_reference_genomes.csv`
  选参考基因组，定位对应 gokegg 注释宽表。非 NCBI token 直接用分基因组文件并做 isoform 归一化；
  token=`NCBI` 时走 `GeneIdResolver` 经 `main/species/id_xref/` 交叉表把任意命名空间基因 ID 转到 NCBI gene_id。

### 阶段 1a：主富集（`run_primary_enrichment` → `enrich.py::Enrich`）

**两层缓存**：主富集签名（基因排序列表 + 物种 + 注释文件指纹 + 方法的 sha256）命中则直接读缓存 JSON；
rescue 签名额外含 GO obo / gene_go / medcpt 资源指纹与全部 rescue 阈值。

**注释准备**：`gokegg_adapter.py` 把 gokegg 宽表（双 schema 自动探测）explode 成 gene_go 与 kegg 两列长表，
缓存于 `main/species/gokegg/cache/`（cache_key 同时含 species_id 和 genome_token 防跨物种/跨版本冲突）。

**GO 富集核心算法**（`main/go_enrich/local_go_enrich.py` → `enrich_core.py`）：

1. GO DAG 来自 `main/go_graph/go_graph.pkl`（或从 `go-basic.obo` 重建，仅 is_a+part_of 边）；
2. **真实路径规则传播**：每基因注释沿本体上传至全部祖先 term；
3. **累积超几何检验** `hypergeom.sf(k-1, N, n, K)`（k=0 不输出），同时算
   `enrichment_ratio = k/(K·n/N)`；
4. **多重校正**：`fdr`(BH) / `bonferroni` / `g_SCS`（g:Profiler 2023 算法：解析二分搜索阈值，或
   经验法 2000 次随机模拟）；
5. **两阶段驱动 term 过滤（highlight）**（g:Profiler 2023 算法）：阶段 1 按本体父子关系把显著 term
   组织成连通分量；阶段 2 分量内按 p 升序贪婪搜索——排除已见基因后重算超几何 p，仍 ≤ α 则标 driver
   （分量内首个 term 无条件标 driver，保证每个分量至少一个 driver）。

**KEGG 富集**（`main/go_enrich/local_kegg_enrich.py`）：无本体 → 不传播、不 highlight，同一引擎；KEGG 后端由
`use_local_kegg_db` 显式决定（在线模式 GO 与 KEGG 均走 g:Profiler 在线）；输出前经 `kegg_names.py`
调 KEGG REST（`rest.kegg.jp/get/`，批 ≤10 id、持久缓存）把 ko id 解析成通路名（`fetch_kegg_names`
开关控制，失败回退为 id）。

**本地后端 `source` 标注口径**：本地 GO 结果按每个 term 的 namespace 逐一标注为 `BP/MF/CC`
（与 g:Profiler 口径一致，而非统一 "GO"；namespace 为空兜底 "GO"），使下游 kappa 聚类/主题构建在
本地与在线模式下行为一致。在线后备：`gproflier.py` POST g:Profiler API（`use_local_*=false` 时启用）。

**结果统一**：`Enrich.get_enrich_res()` 把结果统一成 gProfiler 风格字典，拆成五组：
`go_high`（highlighted）、`go_sig`、`go_nosig`、`kegg_sig`、`kegg_nosig`，并计算富集覆盖率
（显著 term 覆盖基因数 / 输入基因数）。**MedCPT 编码器**为共享惰性实例（`_encoder()`，batch 64、
不截断 max_length，全 agent 复用，rescue 复用已加载模型；自带 GO/KEGG 名称预计算缓存
`go_term_names.npz / kegg_pathway_names.npz / go_term_name_def.npz`，与阶段 4 共用
`main/species/evidence_embedding_cache/` 目录）。

**输出**（`<output_name>/BioTheme_Agent/1_Enrich/gokegg/`）：`enrich_rate.csv`、
`go_highlighted_terms.json`、`go_sig_terms.json`、`go_nonsig_terms.json`、`kegg_sig_terms.json`、
`kegg_nonsig_terms.json`、`enrichment_cache_manifest.json`。

### 阶段 1b：定量 rescue（`filter_and_merge_terms` → `rescue.py`，v5 两步级联）

设计锁定阈值（模块常量）：`GO_SIM_CUT=0.70`（clusterProfiler simplify() 冗余阈值）、
`KEGG_COS_CUT=0.844`（162 条植物通路随机背景 p95）、`KAPPA_CUT=0.35`（DAVID 默认）、`MIN_HITS=3`、
`MIN_SHARED=3`。

- **候选池**：非显著 term 中 `intersection_size ≥ 3` 者；**锚点集** = 显著 term。
- **GO 语义门控**：按 BP/MF/CC 命名空间分组，候选 × 显著的 **Wang 语义相似度**矩阵
  （`gosim/wang.py`，GOSemSim Wang 法的 Python 移植：边权 `is_a=0.8, part_of=0.6, other=0.7`
  （regulates 等其它边），SV 沿 DAG 递减传播；SV 有进程内+磁盘缓存
  `main/species/wang_sv_cache/`）。相似度 ≥ 0.70 的显著 term 进入该候选的 AnchorSet。
- **KEGG 语义门控**：MedCPT 文本编码（`"{name}. {description}"`，词库默认
  `main/go_graph/kegg-filter/kegg_ath.csv`——**拟南芥词库被所有物种复用**，换物种时注意覆盖率）
  → 余弦相似度 ≥ 0.844。
- **基因门控**：DAVID kappa 统计量在 **DEG 列表**（非全基因组）上算 2×2 列联表 `κ=(Po-Pe)/(1-Pe)`；
  仅统计共享基因 ≥3 的配对，取 κ 最大锚点，要求 `κ > 0.35`。
- **Rescue 不翻转显著性**：通过者保持 `significant: False`，追加 `rescued: True` 与嵌套 rescue 证据
  （anchor/semantic_similarity/kappa/n_shared_with_anchor/n_new_genes/overlap_ratio 等；kappa 最大
  锚点平局时按更高语义相似度打破）；分层拒绝原因记入 `candidate_statistics`，漏斗
  `{pool, semantic, kappa}` 记入 `summary`。
- **OBO 解析磁盘缓存（`gosim/obo_cache.py`）**：`go-basic.obo` 三种解析产物（networkx DAG /
  GOMetadata 映射 / gosim Ontology）均为 OBO-only、与数据集无关，按 OBO sha256 键 pickle 到
  `main/species/obo_cache/<name>_<sha16>.pkl`，命中即 load 不再解析；缓存目录沿父目录向上探测
  `main/`（同时含 species/ 与 go_graph/ 的目录）定位；损坏（占位/毒化条目、EOFError）或目录重组后
  旧 pickle 引用已迁移模块路径（ImportError/AttributeError）时自动重建并以当前模块路径覆盖落盘
  自愈，落盘失败不影响运行。rescue 内部的 OBO/KEGG 词库默认路径也改为相对 `main/` 解析。

**输出**（`1_Enrich/rescue_filter/`）：`go_rescue_analysis.json`、`kegg_rescue_analysis.json`、
`go_sig_nonsig.json`、`kegg_sig_nonsig.json`，以及**关键衔接文件 `go_sig_merged.json` /
`kegg_sig_merged.json`**（= 全部显著 + rescued 按 `native` 去重合并）。

### 阶段 2 编排（`thememiner_driver.py::run_thememiner`）

默认直接读 `rescue_filter/{go,kegg}_sig_merged.json`（可用 `--go_terms/--kegg_terms` 覆盖）；两者皆空 →
返回 `skipped_reason="no_terms"`。运行签名（go/kegg terms 全量 + 输入基因指纹 + effective_config）匹配
已有 `Thememiner.json` 时缓存命中直接返回。顺序调 step1 → 检查 `_NO_THEMES` 哨兵（term<2 或聚类后
无有效 module 时 step1 写出，跳过后续）→ step2 → step3，最后原子写 manifest。

### Step 1 — kappa 聚类（`step1_kappa_clustering.py`）

- **输入**：`go_sig_merged.json` + `kegg_sig_merged.json`（显著与 rescued 全部参与）。
- **`load_terms`**：展平 rescue 字段成统一表（term_id/description/source〔BP/MF/CC/KEGG〕/category/
  term_size/n_gene/p_value/p_adjusted/significant/rescued/genes）；**确定性平局裁决**——先按
  `(p_adjusted, term_id)` mergesort 排序再去重（上游 enrich 的行序受 set/dict 迭代顺序影响，
  不稳定排序会把任意顺序带进 kappa 矩阵列序，而 Louvain(seed 固定) 对节点顺序敏感，会导致模块
  划分不可复现）。
- **QC 过滤**（不丢弃只豁免）：`n_gene < 3` 或 `term_size > 2000` 者不参与聚类，聚类后统一归入
  `M00_unassigned`（带 `exclusion_reason`）。
- **kappa 矩阵**（全向量化）：背景 N = 所有保留 term 的**基因并集**（"研究基因池"——注意与阶段 1b
  rescue 的论域 `N=|DEG 输入列表|` **有意不同**：rescue 检验"两 term 在本次差异基因集里是否共富集"，
  聚类衡量"term 在研究基因池里的共成员模式"，两处口径不可互换）；term×gene 0/1 矩阵乘法得列联表 → κ；
  对角置 1、对称化消浮点误差。
- **建图**：`kappa ≥ 0.30` 建边（Metascape 惯例）；最大 κ < 0.30 的孤立 term 进 M00。
- **社区发现**：`networkx`（≥2.8 内置 `nx.community.louvain_communities`，无需 python-louvain 包）
  Louvain（`resolution=1.0`, seed=0）；同时做 `RESOLUTION_SCAN=[0.6,0.8,1.0,1.2,1.5,2.0]` 稳定性扫描。
- **递归细分**：模块 term 数 ≥ `MIN_SPLIT_SIZE(6)` 才尝试；对每个社区子图重跑 Louvain，若子图模块度
  `Q_sub ≥ 0.35` 且 ≥2 个 size≥3 的子簇则接受拆分并递归（深度 ≤3）；细分碎片（<3 term）不丢弃，
  按平均 kappa 就近归并。
- **小簇规则**：Louvain/细分结束后 size < `MIN_MODULE_SIZE(3)` 的簇整体改标 `M00_unassigned`
  （决定最终模块数与 M00 规模）。
- **防御**：聚类后无有效 module（term 间 kappa 全 < 建边阈值）→ 写 `_NO_THEMES` 哨兵，
  `run_thememiner` 检测后跳过 step2/3（返回 `skipped_reason="no_themes"`；调度层不检测该哨兵，
  后续依赖 `Thememiner.json` 的阶段会因缺输入而失败或跳过）。
- **模块命名**：按各模块最显著 `p_adjusted` 升序编号 `M01, M02, ...`。
- **输出**（`2_Themebuild/`）：`01_term_table.csv`（全部 term + module 归属 + 豁免原因）、
  `01_module_summary.csv`、`01_kappa_matrix.csv.gz`（**step2 复用**）、`01_not_clustered_terms.csv`、
  `01_resolution_scan.csv`、`01_split_log.csv`、`01_kappa_heatmap.png`。

### Step 2 — 模块内核心 term 去冗余（`step2_core_terms.py`，方案 2A 贪婪最大独立集）

- **输入**：step1 的 `01_term_table.csv` + `01_kappa_matrix.csv.gz`（复用矩阵，不重算相似度）。
- **复合打分** `score = -log10(padj) × log2(1 + rel_fold_enrichment)`，其中
  `rel_fold_enrichment = (n_gene/term_size) / median(n_gene/term_size)`（`SCORE_MODE=composite`，
  可切 `padj` / `fe`）。只按 padj 排会偏向宽泛 term，只按富集倍数排会偏向小 term。
- **贪婪最大独立集**：按 score 降序遍历模块内候选，与已入选核心的 kappa `> KAPPA_REDUNDANT(0.50)`
  则丢弃（记录代表 term 与 kappa），否则收入；至多 `N_CORE_MAX(5)` 个。与 clusterProfiler `simplify()`
  的局部邻居判定不同，这里保证**核心集内两两 kappa 均低于阈值**（链式 A-B-C 不会同时留下 A 和 C）。
- **三条规则**：① `CORE_MUST_BE_SIG=True`——核心 term 原则上必须显著，rescued term 只支撑聚类结构、
  不能代表模块命名主题；仅当模块内一个显著 term 都没有时降级启用 rescued 并打标
  （`degraded_to_rescued`）。② 复合打分见上。③ 两级阈值有意不同：`kappa≥0.30` 进同一模块（step1）、
  `kappa>0.50` 才算"同一件事"（本步）。④ `ENSURE_KEGG=True`——模块含显著 KEGG 但核心集没选中时，
  补一个非冗余的 KEGG 条目（`core_via_kegg_rule`；该补入**不受 `N_CORE_MAX` 限制**，
  模块可出现第 6 个核心 term）。
- **输出**（`2_Themebuild/`）：`02_core_terms.csv`（核心 term，含打分/富集倍数/基因）、
  `02_module_core_summary.csv`（模块 → 一行式汇总，含 `compression` 如 `9->3`）、
  `02_redundancy_dropped.csv`（被丢弃 term + 代表 term + kappa + `drop_reason`：`redundant` /
  `not_significant` / `over_n_core_max` / `not_clustered*`，可追溯）。

### Step 3 — LLM 主题命名（`step3_llm_theme.py`，方案 3A）

- **输入**：`02_core_terms.csv`（核心 term 的 description + 本体来源；**不送基因、不送 p 值**——
  喂 p 值会诱导模型写"显著富集于…"这类空话，喂非模式物种基因号没有语义价值）。
- **调用约定**：GLM OpenAI 兼容接口（`main/.env` 的 `GLM_BASE_URL/GLM_API_KEY/GLM_MODEL_NAME`，
  可用 `--api_url/--api_key/--model` 覆盖）；`response_format=json_object`，GLM 端点附加
  `thinking={"type":"disabled"}`（推理模型在重负载下会耗尽 token 截断 JSON）。环境变量
  `GLM_THINKING` 可切 `disabled`（默认）/`enabled`/`max`（enabled/max 时 budget_tokens=65536、
  max_tokens=98304，Kimi 态温度强制 1.0，DeepSeek 态 max_tokens=16384）。
- **一次性提交全部模块**（而非逐个调用——逐个调用时模型看不到其他模块，极易产出近义标签）；
  强制 JSON 输出，含 `coherent` 出口；只有 ≥2 个核心 term 的模块送 LLM，单核心模块直接沿用
  term 描述（`label_en=description`、`rationale="single core term, used verbatim"`）。
- **分批并发**：模块数超过内置阈值（默认 20）时启用分批（内置批大小 16、3 workers、跨批主题名去重
  最多 3 轮），可用 `--llm_batch_min_modules/--llm_batch_size/--llm_batch_workers/--llm_dedup_max_rounds`
  覆盖。
- **无 key 降级**：只写出 `03_llm_prompt.txt` 与 payload 并跳过命名；把模型返回的 JSON 存为
  `03_module_themes_manual.json` 后重跑即可。
- **实验上下文是硬编码常量**：USER prompt 里的 `EXPERIMENT_CONTEXT`（当前为油菜 ORA 分析描述）写死在
  `step3_llm_theme.py`，换物种/实验设计时需改源码——它是标签质量的**最大单一影响因素**。
- **标签后处理**：`_sentence_case` 把 `label_en` 规范为 sentence case（首词首字母大写），内置约百词的
  缩写/专有名词白名单（DNA、NAD+、P450、bZIP、ABA、Calvin、pH 等）保护真实大小写。
- **端点适配**：除 GLM 外自动探测 Kimi（k3/moonshot，温度约束 0.6/1.0）与 DeepSeek（thinking 顶层参数）
  端点；4 次指数退避重试。
- **输出**（`2_Themebuild/`）：`03_llm_payload.json` / `03_llm_prompt.txt`（送 LLM 的输入与完整 prompt）、
  `03_module_themes.csv`（模块主题：中英标签 `label_zh/label_en`、依据 `rationale`、`coherent`）、
  `03_final_annotated.csv`（核心 term + 主题的最终合并表）。

### 阶段 2 汇总产物（`thememiner_driver.py::run_thememiner` 落盘）

- `Thememiner.json`（**唯一权威主题列表**）：每主题 `module_id / theme_name / theme_description /
  term_ids / kegg_pathways`（`theme_description` 当前**恒为空串**；`M00_unassigned` 及占位主题名
  不写入），供 BioTheme 阶段 4、GenePrioritizer、Mechanism、Traceviz 共同消费。
- `thememiner_manifest.json`：运行签名、各步产物路径与配置快照。

### 阶段 3：基因功能注释（`geneprofiler_driver.py` → `gene_annotation.py::GeneProfiler`）

- `read_genes` → `resolve_genes`：`ReferenceGenomeResolver`（`main/utils/genome_resolver.py`）按
  `(species_id, genome_token)` 选参考基因组，返回 `gene_info_path`、`gokegg_csv` 与
  `gene_id_mapping`（`input_gene / converted_gene / converted / namespace`）。
- `GeneProfiler.get_uniprot_info()`：以转换后 ID 对输入基因表与 gene-info 注释表执行**左连接**
  （未命中注释的基因保留、字段留空），输出/去重后把 `Gene ID` **还原为用户原始输入 ID**（避免下游
  结果改变基因命名空间）；仅保留预定义展示字段 `Function / Family / Domains / Subcellular_location /
  Gene Ontology / KEGG pathway`（源表不存在的列不补建）。
- `_attach_kegg_pathways()`：从本地 `species/gokegg/cache/*_kegg_from_gokegg.csv` 读基因→pathway_id
  映射，通路名经 `fetch_kegg_pathway_names` 解析（本地 JSON 缓存优先、缺失走 KEGG REST），填充
  "KEGG pathway" 列（仅通路名、`; ` 连接）；任一步失败该列留空，不影响主输出。
- 缓存策略：driver **不做**"文件存在即跳过"的原始缓存（那会让输入变化后静默复用旧注释）；代码
  注释把幂等性归属"工具层（geneagent.tools 按参数哈希判定）"，该层不在本仓库内，本项目实际每次重算。
- **输出**（`3_Gene_annotate/`）：`GeneProfiler.json`（列式 DataFrame 序列化）、
  `gene_id_conversion_map.csv`（仅当发生 ID 转换时写出：`original_gene_id / converted_gene_id /
  namespace`）。

### 阶段 4：三阶段基因-主题证据映射（`evidence_map.py`，确定性映射 + 语义相似度；LLM 仅 context 置信度模式可选）

| 阶段 | 做法 | 输出 |
|---|---|---|
| **Stage1_core_term**（确定性） | 读 `01_term_table.csv`，除 `M00_unassigned` 外各模块的 GO/KEGG term 所对应的基因直接映射到该模块主题。基因置信度 = `clip[0.75, 1.00]( 0.75 + 0.25·raw/(raw+10.0) + min((命中数−1)×0.02, 0.10) )`，其中 `raw = −log10 p_adjusted`（**半饱和式**而非 logistic，`CONF_HALF_SAT=10.0`） | `stage1_core_mappings.json` |
| **Stage1_unassigned_semantic**（语义补位） | `M00_unassigned` 的 term 基因并集 − 其余模块 term 基因并集 − Stage1_core 已映射基因 = 差异基因；与各主题算语义相似度（用**核心 term 锚点**），分配到最高主题（不设阈值）。按构造与 Stage1_core 不重叠 | `stage1_mappings.json` |
| **Stage2_semantic_best**（语义映射） | 剩余输入基因与各主题算 MedCPT 语义相似度（`weighted_sim`，用**全量 term 锚点**）；与所有主题的最大相似度 `≥ SIM_THRESHOLD`（默认 0.60）者分配到最高主题，`<` 阈值者丢弃（**灰区基因直接拒绝，不送 LLM**） | `stage2_mappings.json` |

- **两套主题锚点**（勿混）：`Stage1_unassigned` 用**核心 term 锚点**（`02_core_terms.csv` 的
  term_id→term 名称索引，缺失时回退全部 term 名、再回退 theme_name，summary 记
  `"anchor":"core_terms"`）；`Stage2` 用**全量锚点**（`THEME_TEXT_MODE="anchors"` 时该主题下所有
  GO/KEGG term 的功能名，`build_theme_embeddings` 编码）。两套 term 名均来自本体、跨 run 不变，
  不受 LLM 改写主题名影响（这是稳健性关键）。
- **`weighted_sim` 计算**（`score_gene_vs_themes`）：基因的 Function 与 Gene Ontology 两个注释
  视角分别与该主题**全部锚点**算平均余弦，再取视角均值；空视角跳过。
- **主题置信度两种算法**（`compute_theme_confidence`，`THEME_CONF_MODE`）：
  - `mean`（默认）：主题内基因置信度均值（同基因多 match 先取最高置信度去重）；
  - `context`（提供 `--experiment_context` 且未显式指定 mode 时自动启用）：
    **`conf = 0.1 × core_sim + 0.9 × llm_score`**——
    `core_sim` = 主题**核心 term 描述**（`02_core_terms.csv` 的 description 列）与实验背景串的
    MedCPT 平均余弦（原始值）；`llm_score` = LLM 对"核心 term vs 实验背景"的相关性评分 0–1
    （`compute_theme_llm_relevance`：植物分子生物学家角色，按 1.0=直接核心 / 0.5=部分相关 /
    0.0=无关 housekeeping 打分，返回 `{"score","reason"}`；temperature=0、6 次指数退避）。
    无 LLM 凭证时退化为仅 `core_sim`（mode 记 `coreterm(no_llm)`）；无 `core_sim` 时回退 `mean`；
  - `--context_weight`（默认 0.7）是**遗留参数**：只写进输出的 `theme_confidence_config` 元数据，
    **不参与计算**（旧公式 `CONTEXT_WEIGHT·cos+(1−W)·均值` 已废弃，勿再引用）。
- **注释完整度系数**（`get_gene_info_fast`，决定 stage1_unassigned/stage2 输出的 `confidence`
  数值）：按基因注释完备度分级 `func_go=1.0`（Function+GO 双全）/ `func_only=go_only=0.9` /
  `planteome=0.85`（仅 Planteome）/ `other_fields=0.8`（仅 Family/Domains/Subcellular）/
  `empty=0`；`confidence = weighted_sim × coeff`（即 final_score）。
- **MedCPT 文本哈希缓存**：`MedCPTEncoder.encode` 对每条文本算 `sha256(clean_text)[:16]`，命中
  `main/species/evidence_embedding_cache/*.npz`（含各物种基因 Function/GO 文本 + GO term 名 +
  KEGG 通路名向量）即直接复用、跳过模型编码，未命中的才送 MedCPT，两者可混用。**注意**：原先
  预生成这些缓存的 `build_evidence_embeddings.py` 脚本已不在仓库中——新物种目前无缓存再生成入口，
  未命中条目会现场编码（结果不变、耗时增加）。`--encoder` 可切 `auto/medcpt/lexical`
  （`lexical` 为 HashingVectorizer 词面回退，相似度与 MedCPT **不可比**，仅无 GPU 时的降级手段）。
- **编码参数**：阶段 4 `EMBED_BATCH=32`、`max_length=512` 截断（与 1_Enrich 侧 batch 64、不截断
  不同——两处编码器行为有意不同）。
- **Planteome 补注释**（流程最前执行）：已有 `genes_with_planteome_annotations.json`（evidence_agent/
  或 geneprofiler_agent/ 下；旧文件名 `gene_profiles.json` 也兼容）或 `--skip_planteome` 时跳过；
  否则读 `GeneProfiler.json`，对
  **Function 与 Gene Ontology 均为空**的基因查 Planteome API（`browser.planteome.org/api/search/annotation`，
  rows=3、线程池并发 50、AT 基因号自动尝试加/去 `.1` 后缀变体），`annotation_class_label` 去重后
  `;` 连接；结果与缓存原子写盘。Stage1_unassigned/Stage2 的基因注释文本即来自该文件（缺失抛
  `FileNotFoundError`）。
- **输出**（`4_Evidence_map/`）：`stage1_core_mappings.json`、`stage1_mappings.json`、
  `stage2_mappings.json`、`final_mapping.json`（基因→主题统一映射，含 `confidence`/`mapping_source`）、
  `theme_mappings_result.json`（**每主题成员基因**，GenePrioritizer step1 PPI 的直接输入）、
  `theme_gene_pairs.json`（各主题 `theme_confidence` 与成员对）、`genes_with_planteome_annotations.json`、
  `planteome_cache.json`。

### 已移除的旧流程（不再支持）

- 旧 Evidence Agent 走过「Stage1 + Stage2 语义 + **LLM 灰区验证**」四步；灰区 LLM 映射因
  `temperature=0` 仍逐次抖动（两次接受集合 0 vs 3 完全不一致）已**彻底移除**，Stage2 灰区基因
  直接拒绝、不送 LLM。旧参数 `--only_llm`、`--batch_size`、`--max_workers` 已删除，不要再传。
- 旧入口 `run_stage2_evidence_agent(config, stage1_result)` 与 `_ensure_enrich_inputs`
  （go_highlighted 桥接）也已删除——新流程直接读 `01_term_table.csv`。
- **更正**：早期版本的本文档曾称 "`--model/--api_url/--api_key` 已删除、evidence 阶段不再用 LLM"——
  该说法**已过时**：`main()` 现已重新暴露这三个参数（`run_BioTheme_Agent.py` 的 step4 会转发），
  在 `context` 置信度模式下用于 LLM 主题相关性评分（见上）；三阶段映射与阈值判断本身仍是确定性的。

---

## 4. 数据流总览

```
输入基因 CSV ──read_genes──> 基因列表
   │
   ├─ 阶段0 resolve_genes（ReferenceGenomeResolver, species_reference_genomes.csv）
   │     └─ 非 NCBI token: 分基因组 gokegg 宽表
   │         token=NCBI:   id_xref 交叉表 → NCBI gene_id
   ↓
阶段1a 主富集 (enrich.py::Enrich)                         [签名缓存 v2]
   GO DAG 传播 + 超几何 + 多重校正 + highlight + KEGG REST 通路名
   → 1_Enrich/gokegg/{go_sig,go_highlighted,go_nonsig,kegg_sig,kegg_nonsig}_terms.json
   ↓
阶段1b v5 两步级联 rescue (rescue.py)                     [签名缓存 v4]
   GO: Wang 语义≥0.70 + kappa>0.35,≥3 shared;  KEGG: MedCPT cos≥0.844 + 同 kappa 门
   → 1_Enrich/rescue_filter/{go,kegg}_sig_merged.json   ← 阶段 2 的关键输入
   ↓
阶段2 2_Themebuild (thememiner_driver: step1→step2→step3)  [run 签名 thememiner-run-v3]
   step1 kappa 聚类 → step2 核心 term → step3 LLM 命名
   → 2_Themebuild/Thememiner.json  ← 唯一权威主题列表
   ↓
阶段3 3_Gene_annotate (geneprofiler_driver) —— 仅依赖输入基因 + species 注释表
   → 3_Gene_annotate/GeneProfiler.json (+ gene_id_conversion_map.csv)
   ↓
阶段4 4_Evidence_map (三阶段确定性映射 + 语义相似度; context 置信度模式可选 LLM)
   输入: 2_Themebuild/01_term_table.csv + 02_core_terms.csv + Thememiner.json
         + 1_Enrich/gokegg/*.json + 3_Gene_annotate/genes_with_planteome_annotations.json
   → 4_Evidence_map/final_mapping.json + theme_mappings_result.json + theme_gene_pairs.json
```

**下游消费**：

- `Thememiner.json` → GenePrioritizer step1（PPI 分组单元）、step2（theme_weight 锚点）、
  Mechanism（payload 主题名/定义）、Traceviz（主题节点 + GO 聚合权威）；
- `theme_mappings_result.json` → GenePrioritizer step1（每主题基因全对全 PPI）；
- `final_mapping.json` → GenePrioritizer step2（证据映射）、Mechanism（mapped_themes）、Traceviz（gene↔theme 对）；
- `1_Enrich/gokegg/*.json` + `rescue_filter/go_sig_merged.json` → GenePrioritizer step2（term 文件）、
  Traceviz（GO/KEGG 条目统计索引）、Mechanism（证据图 GO/注释线索）；
- `3_Gene_annotate/GeneProfiler.json` → Mechanism（节点注释 + regulator flag）、Traceviz（基因证据悬浮窗）；
- `theme_gene_pairs.json` → GenePrioritizer step2（top-conf 主题标注）、Mechanism（主题置信度阈值建边）、
  Traceviz（theme_confidence）。

**降级链**：无 GO/KEGG 有效 term → `run_thememiner` 返回 `skipped_reason="no_terms"`；
step1 聚类无有效模块 → 写 `_NO_THEMES` 哨兵、跳过 step2/3（无 `Thememiner.json`，下游依赖主题的
阶段缺输入即失败/跳过）；无 Planteome → 注释表缺该字段（不报错）；无 LLM key → step3 只写
prompt（主题名退化）。

## 5. 外部依赖

| 依赖 | 用途 |
|---|---|
| **g:Profiler API**（`use_local_*=false` 时） | 在线 GO/KEGG 富集后端 |
| **KEGG REST**（`rest.kegg.jp/get/`） | 把 ko id 解析成通路名（持久缓存，失败回退 id） |
| **Planteome API** | `4_Evidence_map` 补表型注释（有本地 JSON 则跳过） |
| **GLM LLM API**（`main/.env` 的 `GLM_*`） | step3 主题命名（无 key 时降级只写 prompt）+ step4 `context` 置信度模式的相关性评分（无 key 时退化为仅核心词相似度） |
| **MedCPT 本地模型**（`main/embedding_model/medcpt`） | KEGG rescue 语义门控、stage1b/4 语义相似度与编码 |
| **本地物种数据库** `main/species/` | gokegg、gene-info、id_xref、参考基因组表、`obo_cache/`、`evidence_embedding_cache/` |
| **GO 本体** `main/go_graph/` | `go-basic.obo` / `go_graph.pkl`（GO DAG 与 Wang 相似度） |
| **Python 库** | `numpy`/`scipy`（超几何）、`networkx` ≥2.8（内置 Louvain 聚类，无需 python-louvain）、`pandas`、`torch`+`transformers`（MedCPT）、`requests`、`python-dotenv` |

