# GenePrioritizer_Agent — PPI 预测、证据打分与优先级排序

> 源码位置：`main/agents/GenePrioritizer_Agent/`，三个步骤子目录：
> `1_Gene_PPI/`（外部 PPI 预测）、`2_Gene_evidence/`（确定性两因子打分）、`3_Gene_Rank/`（RRA 多信号排序）
> 入口脚本：`run_GenePrioritizer_Agent.py`
> （基因注释与三阶段证据映射已并入 BioTheme_Agent 的 `3_Gene_annotate/`、`4_Evidence_map/`，
> 详见 [BioTheme_Agent.md](BioTheme_Agent.md)）

## 1. 整体职责

**基因优先级排序 agent**：在 BioTheme_Agent 产出的"功能主题（Theme）+ 基因-主题证据映射"框架下，
完成 3 步流水线。

设计原则：**排名路径完全本地、确定性**（`SCORE_VERSION="deterministic-medcpt-twofactor-v3"`）——
LLM 不参与排名，主题相关性打分也是确定性的（term 锚点 + MedCPT 余弦），LLM 仅用于可选的推荐理由；
语义匹配用 MedCPT 句向量；PPI 已与第 2 步打分解耦，只作为网络证据供第 3 步与 Mechanism_Agent 使用。

## 2. 输入与调用方式

### 2.1 入口脚本机制

- 按路径 `importlib` 加载各步骤模块（目录名数字开头无法普通 import）；step2 用其自带
  `parse_args(argv)+run(args)`；step3 先用 `v2f_io` 名注册 `utils.py` 再经 `sys.argv` 驱动
  `gene_rank.main()`（`--data-root` 指向 `<output_name>`、`--output-dir` 指向
  `<output_name>/gene_rank_agent/`）；step1 用 subprocess 调 `run_theme_ppi.py` +
  `build_ppi_features.py`（**`check=True`：任一主题 PPI 失败使 run_theme_ppi 返回码 2 时，
  整个 agent 中断，step2/step3 不再执行**）。
- 每步打印 `[timing] GenePrioritizer_Agent/<步骤> <秒>` 供 pipeline 汇总。
- **前置检查**：`Thememiner.json`（BioTheme `2_Themebuild/` 或旧 `thememiner_agent/`）与
  `theme_mappings_result.json`（BioTheme `4_Evidence_map/` 或旧 `evidence_agent/`）必须存在，
  否则提示先运行 `run_BioTheme_Agent.py`。step3 还有一道自动修复：旧名 `gene_rank.json` 缺失但
  新布局 `GenePrioritizer_Agent/2_Gene_evidence/gene_rank.json` 存在时，自动 rename 搬回旧名再继续。
- **新旧目录布局兼容**（`_STEP_DIR_MAP`）：运行期一律用旧名落盘衔接——步骤执行**前**
  `_adopt_legacy_layout`（升序）把新布局结果搬回旧名供缓存续跑，结束后 `_publish_agent_layout`
  （降序）统一发布到新布局：
  `enrich_agent`→`BioTheme_Agent/1_Enrich`、`thememiner_agent`→`BioTheme_Agent/2_Themebuild`、
  `evidence_agent`→`BioTheme_Agent/4_Evidence_map`、`evidence_agent/ppi_api`→`GenePrioritizer_Agent/1_Gene_PPI`、
  `geneprioritizer_agent`→`GenePrioritizer_Agent/2_Gene_evidence`、
  `gene_rank_agent`→`GenePrioritizer_Agent/3_Gene_Rank`。

### 2.2 关键参数

| 参数 | 默认值 | 用途 |
|---|---|---|
| `--background` / `--output_name` | `input-clean-new/background.yaml` / `out/new` | 背景表型与输出根目录（需已含 BioTheme 结果） |
| `--species / --species_id / --genome_token` | `bnapus / 3708 / ZS11.v0` | 物种与参考基因组 |
| `--medcpt` | `main/embedding_model/medcpt` | MedCPT 本地模型目录 |
| `--skip_ppi` | 关 | 跳过 step1 |
| `--ppi_species / --ppi_version / --ppi_large_request_mode / --ppi_max_wait` | 继承 `--species/--genome_token`，`async / 7200` | step1 PPI API 参数 |
| `--top_k / --reason / --reason_model` | `50 / 关 / 同 --model` | step2 推荐理由（可选，默认关闭） |
| `--de_table / --network` | `None`（自动探测） | step3 表达腿 / 网络腿输入 |
| `--ppi_dry_run` | 关 | step1 只打印请求计划不实际调用 |
| `--gene_rank_directed / --gene_rank_top_n` | 关 / None | step3 网络度只计出边 / 限制候选数 |
| `--api_url / --api_key / --model` | `main/.env` 的 `GLM_*` | step2 推荐理由 LLM 凭证 |

## 3. 分析步骤详解

### Step 1：`1_Gene_PPI` 外部 PPI 预测 + 特征压缩

**文件**：`run_theme_ppi.py` + `build_ppi_features.py` + `client_example.py`（API 客户端）

#### 1a. `run_theme_ppi.py` — 每主题 mapped 基因全对全预测

- **输入**：BioTheme `4_Evidence_map/theme_mappings_result.json`（每主题成员基因）；mapped 基因 <2 的
  主题直接跳过。
- **PPI API**：`https://yanglab.hzau.edu.cn/test_ppi`（自建植物 PPI 推理服务，**非 STRING/BioGRID**）；
  Bearer 鉴权（`PPI_API_KEY` 环境变量 > 同目录 `.api_keys` 的首个**非空非 `#` 注释**行）。客户端内置
  26 个 (species,version) 支持表（含可用性风险标注），另有 `GET /health`（免鉴权探活）与
  `GET /species`（实时物种列表）端点。
- 端点：`POST /ppi/sync`（同步，去重蛋白硬上限 30，`mode=all_vs_all` 产 C(n,2) 对 / `mode=cross` 笛卡尔积）、
  `POST /ppi/submit` → `GET /ppi/status/<id>` → `GET /ppi/result/<id>`（异步）。返回行字段
  `gene1, gene2, protein1, protein2, score`。
- 基因数 >30 的主题默认 `async` 模式整体提交一个异步 job（轮询 3s、最长等 7200s，**async 路径无重试**，
  失败直接写 error.json）；`batched` 模式把基因切成 ≤30 的块，块内 all_vs_all + 块间 cross。**串行**提交
  （保护共享 GPU 服务）；batched 同步请求失败重试 3 次（退避初始 5s 逐次翻倍）。HTTP 超时 180s。
- 断点续跑（batched）：`batch_checkpoint.json` 按请求键恢复，键带签名校验（theme_id+genes+species+
  version+api_url+block_size 的 sha256，不匹配即重来）；`--no-resume` 强制重跑。`--top-n` 可限制每主题
  只取前 N 个 mapped 基因（默认 0=全部）。同一基因对出现在多个主题时每主题保留一条。

**输出**：每主题 `1_Gene_PPI/theme_<id>/`（`ppi_edges.tsv` 7 列：
theme_id/theme_name/gene1/gene2/protein1/protein2/score、`summary.json` 等）；聚合 `all_themes/`
（`all_themes_ppi_edges.{json,tsv}` + summary；单主题 `--theme-id` 模式也写同名聚合文件）。

#### 1b. `build_ppi_features.py` — 压缩为每基因 ppi_support

核心公式（无阈值、无模块发现）：

```
weighted_degree(g,T) = Σ_h PPIscore(g,h)          # 主题 T 内所有返回边求和
ppi_core_score(g,T)  = percentile_rank_T(weighted_degree)   # 主题内百分位（并列取平均秩）
ppi_support(g)       = max_T ppi_core_score(g,T)  # 跨主题取最强
```

- 只用**完整成功**的主题（`status==success` 且 `n_failed_requests==0` 且
  `n_requested_pairs == n_returned_pairs`）；不完整主题记 skipped 不当 0 分；
- `mapping_confidence` 明确**不乘入** ppi_support（theme_evidence 已含它，避免双重计入）；
- ppi_support 并列时按 `(ppi_core_score, theme_id)` 取 max；全局特征只枚举 `final_mapping.json` 中的
  基因，PPI 不可用的基因显式写 `ppi_status="unavailable"` 行。

**输出**：`1_Gene_PPI/ppi_gene_features.json`（每基因 `ppi_support`/最佳主题/`ppi_weighted_degree`；
每主题×基因明细含 `ppi_mean_score/n_ppi_partners/ppi_rank_in_theme/theme_ppi_support/mapping_confidence`）
+ `ppi_gene_features_summary.json`（含 `n_genes_with_ppi_available` 覆盖率）。

### Step 2：`2_Gene_evidence` 确定性两因子打分

**文件**：`evidence_score.py`（自称 Deterministic Gene Prioritizer, GPA）。输入：`final_mapping.json`、
`Thememiner.json`、`genes_with_planteome_annotations.json`、enrich gokegg 五个 term 文件、
`theme_gene_pairs.json`（top-conf 主题标注）；可选 `--background`（缺失降级）。MedCPT 编码器开确定性算法
（`torch.use_deterministic_algorithms(True)`、seed 0）保证逐位可复现。
注意：agent 自身 CLI 的 `--medcpt` 默认值是相对脚本位置的 `PROJECT_ROOT/medcpt`，目录重组后该路径
**不存在**——直连运行必须显式传 `--medcpt main/embedding_model/medcpt`（runner 已显式传入，不受影响）。

**主题打分**：

- 锚点 = 该主题 `term_ids` + `kegg_pathways` 的 term 功能名（确定性锚点，不用 LLM 改写的 theme_name）；
  **边界行为**：空主题（无 term_ids 且无 kegg_pathways）跳过编码、`semantic=0`（theme_weight 退化为
  `0.30×mean_confidence`）；有 term 但在 enrich gokegg 文件中**找不到名 → 直接 raise ValueError
  终止运行**（属上游数据不一致，需人工介入）；
- `semantic[t] = clamp01(mean cos(锚点, background))`；
- `mean_confidence[t]` = 该主题全部 gene-theme pair 的 confidence 均值；
- **`theme_relevance = 0.70×semantic + 0.30×mean_confidence`**（无背景降级：= mean_confidence；
  background **文件存在但为空**同样触发降级）。

**基因相关性**：多视角注释文本（质量系数 func_go=1.0 / 单项=0.9 / planteome=0.85 / 其它=0.8）分别与背景
算余弦（clamp01）→ 视角均值 → `relevance_score = mean_similarity × coefficient`。无背景时全置 0。

**融合与排名**：

```
weighted_evidence[match] = confidence × theme_weight(该主题)
theme_evidence = 0.70 × max(weighted_evidence) + 0.30 × mean(weighted_evidence)
final_score    = 0.50 × gene_relevance + 0.50 × theme_evidence     # 常规
降级(无背景)   = 1.00 × theme_evidence
```

排序键（显式全序决胜）：`(-final_score, -gene_relevance, -theme_evidence, gene_id)`。

**LLM 推荐理由（可选，默认关闭）**：排序后 Top-50（`REASON_TOP_K`）基因各一句英文（植物生物学家
口吻、只准用提供的注释、不得编造机制/表型/互作/文献），批大小 10、最多 10 线程并发，
`temperature=0`、`max_tokens=32768`、HTTP 超时 120s、3 次尝试（退避 1.5s×(attempt+1)；deepseek
端点附加 `thinking disabled`），结果按 (model, system, user, temperature) sha256 缓存于
`geneprioritizer_agent/reason_cache/`；严格校验返回 JSON 的基因覆盖与字段；**结果永不回馈打分**。
step2 自身 CLI 另有 `--batch_size 64 / --max_length 256`（编码参数，写入 run_manifest）。

**输出**（`2_Gene_evidence/`）：`gene_rank.json`（`ranking[]` + `theme_weights` + `params`，含
`llm_used_for_ranking: False` / `llm_used_for_reasons` / `degraded_mode`；每基因条目另补写
`top_conf_theme_id/top_conf_theme_name/top_conf_theme_confidence`——取 theme_gene_pairs.json 中
theme_confidence 最高的所属主题，缺失回退首个主题，即 Mechanism/Traceviz 消费的 top-conf 主题标注）、
`deterministic/theme_scores.json`、`deterministic/gene_relevance.json`、
`deterministic/run_manifest.json`。

> 注：`SCORE_VERSION="deterministic-medcpt-twofactor-v3"` 当前只落盘 `gene_rank.json` 这一份排名
> （**不再产出 `gene_rank_top10.csv`**、也无 core/candidate 切分）。Mechanism_Agent 的默认分析范围
> 已改为读 GenePrioritizer step3 的 `stage2_final_ranking.csv`（RRA 名次）取 top-20；该 CSV 缺失时
> 回退 `gene_rank.json` 的 final_score 排序。

### Step 3：`3_Gene_Rank` scheme 3：网络腿 + 三路 RRA 聚合

**文件**：`gene_rank.py` + `utils.py`

**信号加载**（`Signals` dataclass）：`evidence`(final_score) / `network`(degree) / `expression`(|logFC|)
三路原始值，不预归一；DE 表/网络缺失 → 对应信号置零、由 stage2 决定弃腿而非报错（网络缺失时 stage1
仍产出全零度行保持 CSV 完整）。网络候选优先 step1 聚合边表 `all_themes_ppi_edges.tsv`，其次旧
directed_network。DE 表默认找 `input-clean-new/merged_DE_results_final_DEG.csv`。

**Stage 1 — 网络连接度排名**：邻接表默认**对称化**累计权重，每条边 +1.0（`--gene_rank_directed`
可改为只计出边）；`degree = Σ adj[i].values()`。**注意重复边语义**：聚合边表"同一基因对每主题保留
一条"，同一对跨 N 个主题出现 N 次会**累加 N 次进 degree**——用 `all_themes_ppi_edges.tsv` 作网络腿
（runner 默认）时 degree 是"主题加权度"，仅旧 directed_network（无重复对）才是纯唯一边度。
k-core 经典剥离算法；排序键 `(-degree, -coreness, gene_id)`（确定性）。输出 `stage1_network_ranking.csv`
（`display_id` 列依赖可选的 `zs11_display_id.py` 符号映射——该文件不在本仓库，回退
gene_id_mapping.csv 通常也没有，**一般恒为空**）。

**Stage 2 — 三路 RRA 聚合**：

- 三条排名表（降序，并列取**平均秩**——避免同源基因被任意拆开）：evidence / network(degree) / expression(|logFC|)；
- **RRA（Kolde et al. 2012）**：归一化秩 `r/n`；第 k 小秩在零假设下服从 `Beta(k, m−k+1)`
  （Lentz 连分式实现正则化不完全 beta 函数）；`rho = min_k BetaCDF(k, m, r_(k))`；
  `rra_p = min(rho × m, 1)`（Bonferroni）。"一条腿第 1、其余垫底"不会显著；
- **可用腿动态组合**：evidence 恒在；network 腿需网络存在且 ≥1 候选命中；expression 腿需 DE 记录。
  缺失腿不参与 RRA，对应 `rank_*` 列写空串（不伪造 0 分排名；但 `network_degree`/`expression_raw`
  原始值列写 0）；
- 最终排序 `(rra_p, mean_leg_rank, gene_id)`。

**输出**（`3_Gene_Rank/`，结果直接落在该目录下，**无 `scheme_3/` 子目录**）：`stage1_network_ranking.csv`
（rank/gene_id/display_id/degree/coreness/in_network/evidence_final_score）、`stage2_final_ranking.csv`
（rank/gene_id/display_id/rra_p/rra_rho/rra_best_k/mean_leg_rank/三路 rank 与 raw 值/in_network/has_de）、
`run_summary.txt`（top10 by degree、top15 by RRA、p<0.05 / p<0.01 计数）。
注：`utils.py` 是 `v2f_io.py` 的**逐字节相同副本**（两份并存）；`gene_rank.py` 只 `import v2f_io`，
runner 把 `utils.py` 以 `v2f_io` 名注册进 `sys.modules` 完成衔接。`v2f_io` 是三个重打分 scheme 的
共享数据加载层（候选/DE 表/网络三路信号定位与读取，`Signals` dataclass 不预归一）。

## 4. 数据流总览

```
BioTheme_Agent（前置，必须先运行）
  ├─ 4_Evidence_map/theme_mappings_result.json ──→ Step1 每主题基因全对全 PPI
  │                                                     ↓
  │                                        all_themes_ppi_edges.tsv + ppi_gene_features.json
  ├─ 4_Evidence_map/final_mapping.json ──┐                        │（network 腿）
  ├─ 2_Themebuild/Thememiner.json ───────┼─→ Step2 两因子打分 ────┤
  ├─ 1_Enrich/gokegg/*.json ─────────────┤        ↓               │
  └─ 4_Evidence_map/genes_with_planteome_annotations.json ──┘ gene_rank.json
  └─ 4_Evidence_map/theme_gene_pairs.json → Step2 top-conf 主题标注（详见 step2）
外部 DE 表 ──→ Step3 expression 腿 ←───────────────┴──────────────┘
                              ↓
                 Step3 RRA（evidence + network + expression）
                              ↓
                 3_Gene_Rank/stage2_final_ranking.csv（RRA 名次，直接落在该目录，无 scheme_3/ 子目录）
```

要点：

- **Theme 是贯穿核心**：BioTheme 的主题定义决定证据映射的映射目标、step1 的 PPI 分组单元、step2 的
  theme_weight 锚点、step3 evidence 腿的来源；
- **降级链**：background 缺失 → step2 只用 theme_evidence（权重 1.0）；未跑 PPI 且无网络 → step3 弃
  network 腿；DE 表缺失 → 弃 expression 腿；`gene_rank.json` 缺失 → step3 整体跳过
  （`skipped_reason="no_gene_rank"`）；
- **PPI 双路径**：`ppi_support` 特征当前**不参与** step2/step3 打分（已解耦）；PPI 信息通过
  `all_themes_ppi_edges.tsv` 边表进入 step3 的 network 度腿，并被 Mechanism_Agent 读取作互作证据。

## 5. 外部依赖

| 依赖 | 用途 |
|---|---|
| **PPI 预测 API**（yanglab.hzau.edu.cn/test_ppi，自建服务） | step1 每主题基因全对全互作打分；Bearer 鉴权 |
| **LLM（可选，OpenAI 兼容）** | step2 推荐理由（默认关闭）；不参与排名 |
| **MedCPT 本地模型** | step2 确定性语义编码 |
| **本地物种数据库** `main/species/` | 本 agent 直接读的只有 `gene_rank_embedding_cache/`（基因注释向量 npz，命中即跳过 MedCPT 编码）；gene-info/gokegg/id_xref 等经 BioTheme 上游产物间接消费 |
| **Python 库** | `numpy`、`torch`+`transformers`（MedCPT）、`requests`、`python-dotenv` |

## 6. 备注（值得注意的实现细节）

- step1 的 PPI 产物在旧布局下写于 `evidence_agent/ppi_api/`（含 `all_themes/`），runner 的
  `_publish_agent_layout` 会把它发布到 `GenePrioritizer_Agent/1_Gene_PPI/`；`_resolve_network`
  两个位置都查（新布局优先），可直接引用任一代布局的产物；
- `theme_gene_pairs.json` 中数值以字符串格式化，step2 读取时做 `float()` 容错转换；
- step2 的 `--gene_emb_cache` 默认自动解析
  `main/species/gene_rank_embedding_cache/{species_id}[_{genome_token}].npz`——命中即跳过基因注释的
  MedCPT 编码（**不改打分结果**，只加速）；
- step3 通过 `sys.modules["v2f_io"] = utils.py` 的注册技巧解决 `gene_rank.py` 的旧导入名，
  加载顺序不可颠倒（先 utils 后 gene_rank）。
