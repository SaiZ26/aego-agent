# Mechanism_Agent — 排序感知的机制调控网络构建与机制解释文本

> 源码位置：`main/agents/Mechanism_Agent/`：
> `mechanism_generator_rank_aware.py`（唯一实现，约 5100 行单文件：证据图 / 线索挖掘 / 文献四源检索
> 与 LLM 筛选摘要 / 边校验 / 网络组装 / 排序感知后处理 / 三段 LLM 编排）
> 辅助文件：`mechanism_rank_based_plan.md`（排序感知改造的设计稿，**实现与其有差异，以代码为准**）、
> `plot_network_simple.R`（ggplot2 网络可视化；本地测试驱动 `run_test.sh` 已移至
> `main/old-agents/Mechanism_Agent/`）
> 入口脚本：`run_Mechanism_Agent.py`
> schema：`gene-regulatory-network-v2`（输出目录默认 `Mechanism_Agent/`，镜像 `main/agents/`）

## 1. 整体职责

**"RRA 排名 top-N 基因 → 有向、逐边挂证据的调控网络（第一产物）→ 围绕网络的机制解释文本"**：

- **网络优先（主从倒转）**：第一产物是结构化边表 `03_final/directed_network.tsv`，
  机制文本是网络的**叙述化**产物，且**文本中的方向性三元组必须 ⊆ 网络有向边**（Narrator 超纲即
  反馈重写，最多 3 轮，仍超纲则该模块只留网络、不写叙述）。
- **零外部 TF 数据库**：不使用 PlantTFDB / PlantRegMap FunTFBS / iGRN / `species/tf_target/`。
  方向的证据**全部来自管线内部**——注释线索（激酶/底物、泛素连接酶/底物、激素信号、TF 家族弱线索）、
  logFC 符号组合、PPI/共主题无向关联。因此**任何物种、任何参考基因组命名空间直接可跑**（无 ID 映射步骤）。
  文献扩展（见下）提供的公开文献摘要**只支撑无向关联与 rationale**，永远不给方向边供证据。
- **排序感知（rank-aware）**：分析范围按 GenePrioritizer 的 **RRA 排名**（`stage2_final_ranking.csv`）
  取 top-N（默认 20）；排名进一步进入 **Generator prompt**（每基因 `rra_rank` 字段 + "Rank priority"
  硬约束：低名次基因须为网络中心 hub）、**rank-aware 证据截断**（高排名基因对的证据/线索优先保留、
  批内 top-5 基因配额保证）与网络组装后的**中心性保证后处理**（top-3 锚点，见第 3.4 节）。
- **信息不对称审核**：Generator 只看到「Function 文本 + 主题 + 表达定性 + 证据图切片」；
  Reviewer 额外看到「GO term / Family / Domains / Subcellular / Planteome / KEGG + regulator flags」
  等 Generator 看不到的注释面，因此审核不是自证。
- **文献扩展（默认开启，`--no_literature` 关闭）**：逐基因 Europe PMC / PubMed / OpenAlex / Crossref
  四源检索（按 gene ID，回退基因符号+物种），LLM 逐篇相关性筛选（注释/GO+KEGG 匹配 + 表型条件规则）
  后总结成英文摘要，作为 **`EV-LIT-<gene>` 可引用证据**（Generator/Narrator 可见；Reviewer 保持证据
  不相交、不看文献）。文献只支撑**无向边**或 rationale（"reported in the literature"）；方向边仍需
  管线内部独立线索（CLUE-*）。失败降级不阻塞管线；缓存 `00_literature/` 跨运行复用。

### 三层防线

1. **Prompt 硬约束**：Generator / Reviewer / Narrator 的 system prompt 写死规则（方向边只许出现在有
   independent 线索的基因对上；每条边必须引用合法证据 ID 等）；
2. **Validator 重试层**：`call_json_llm` 内嵌 validator，schema 违规（幻觉引用、无证据边、外来基因）
   像传输错误一样触发重试（最多 8 次）；
3. **本地硬校验**：`enforce_edges` 五规则纯代码兜底（不调 LLM），违规强制降级 `undirected` 并记录。

### 五阶段流程

```
00_literature run_literature_stage   逐基因 Europe PMC / PubMed / OpenAlex / Crossref
             四源检索（--no_literature 关闭）→ LLM 逐篇相关性筛选 → LLM 总结
             → EV-LIT-<gene> 证据并入证据图（缓存 00_literature/，失败降级不阻塞）
00_evidence  build_evidence_graph  把全部非 TF 信息标准化成可引用条目
             (EV-G-<gene>-<FIELD> / EV-PPI-<a>|<b> / EV-THEME-<a>|<b> / CLUE-<nnnn>)
             → mine_directional_clues 对每条无向边挖方向线索
             → detect_regulator_flags 正则判定 6 类调控者 flag
01_generator Generator schema v2「先出边后成文」：{edges:[{source,target,relation,
             evidence[IDs],hedged,one_line_rationale}], draft_passage}
02_review    Reviewer 逐边 pass/revise（只许降级不许升级/加边）
             → 本地硬校验 enforce_edges 五规则
03_final     assemble_network 跨批去重/冲突裁决/S0-S3 分级
             → _ensure_top_rank_centrality 排序感知中心性保证（RANK_BOOST 边）
             → directed_network.tsv + network_summary.json
             → Narrator 按网络模块叙述（validator 校验三元组 ⊆ 边）
04_global    --global_synthesis 时用确定性模块摘要做一次 Pass 2 全局叙事
```

## 2. 输入与调用方式

### 2.1 入口脚本机制（`run_Mechanism_Agent.py`）

- 用 `importlib.util.spec_from_file_location` 按路径加载 `mechanism_generator_rank_aware.py`，
  **先注册进 `sys.modules` 再 exec**（模块顶层即读 `main/.env`、建 `DEFAULT_*` 常量）；
- 同进程调用 `ag.run_mechanism_gene_centric(config)`；运行期**替换 `sys.stdout`** 为包装器，按阶段标记行
  （`Generator phase:` / `Reviewer phase:` / `Narrator phase:`）记录时间点，输出
  `[timing] Mechanism_Agent/<段名> <秒>`（段名 `0_prepare` / `1_generator` / `2_reviewer` / `3_narrator_final`，
  `--no_review` 等缺段自动跳过）；
- 输入路径解析：agent 内部 `resolve_input()` 按**新布局优先、旧名回退**查找（见下表）；
- LLM 凭证优先级：CLI 显式参数 > 进程环境变量 > `main/.env`（`GLM_BASE_URL / GLM_API_KEY / GLM_MODEL_NAME`）；
  可用 `--api_url/--api_key/--model` 或 `--generator_*/--reviewer_*` 细分覆盖，缺失时启动即报错；
- DEG 表默认 `input-clean-new/merged_DE_results_final_DEG.csv`（runner 侧；agent 直连 CLI 时无默认），
  **文件不存在时停用表达方向扩展并提示**（不报错）；传空串 `--deg_table ""` 显式禁用。
- 文献扩展参数（runner 与 agent 同名，下划线/连字符差异）：`--no_literature` 关闭、
  `--lit_workers`（默认 4）、`--literature_model`（默认同 `--model`）、`--ncbi_api_key`
  （可选，E-utilities 限速 3/s → 10/s）。文献缓存 `00_literature/` 在清空输出时**自动挪出再挪回**，
  重跑免重检索（schema/模型/论文指纹变更才重做对应步骤）。
- 默认**清空** `mechanism_dir` 旧产物（`--no_clear_output` 保留），保证单次运行一致。

### 2.2 上游输入（`_INPUT_DIRS`：新布局优先 → 旧编号布局 → 扁平旧目录名，均相对 `--output_name`）

| 用途 | 新布局（当前） | 旧编号布局 | 扁平旧名 | 读取文件 |
|---|---|---|---|---|
| `evidence` | `BioTheme_Agent/4_Evidence_map` | `GenePrioritizer_Agent/2_Evidence_map` | `evidence_agent` | `final_mapping.json`★、`genes_with_planteome_annotations.json`★、`theme_gene_pairs.json`（主题置信度） |
| `ppi` | `GenePrioritizer_Agent/1_Gene_PPI` | `GenePrioritizer_Agent/3_Gene_PPI` | `evidence_agent/ppi_api` | `theme_*/ppi_edges.tsv`（glob 扫描） |
| `rank` | `GenePrioritizer_Agent/2_Gene_evidence` | `GenePrioritizer_Agent/4_Gene_evidence` | `geneprioritizer_agent` | `gene_rank.json`★ |
| `rank_csv` | `GenePrioritizer_Agent/3_Gene_Rank` | `GenePrioritizer_Agent/5_Gene_Rank` | `gene_rank_agent` | `stage2_final_ranking.csv`（RRA 名次） |
| `themes` | `BioTheme_Agent/2_Themebuild` | — | `thememiner_agent` | `Thememiner.json`★ |

★ = 必需（缺失即 `FileNotFoundError` 逐条列出）；另有 `--background`（YAML/纯文本，**必需且非空**，
`parse_background()` 提取 phenotype / trait / treatment / comparison / biological_context /
phenotype_terms 六类关键词）。

**可选**：PPI 缺失 → 证据图无 PPI 边、机制网络退化为共主题关联建网；RRA CSV 缺失 → 回退
`gene_rank.json` 的 final_score 排序。

**分析范围（优先级从高到低，四选一）**：

1. `--gene_ids G1,G2`：显式基因清单（最高优先级）；
2. `--input_genes a.csv`：单列基因 ID CSV（自动判断首行是否列名并跳过）；
3. `--top_families N`：前 N 个基因家族的**全部基因**（家族 = `Family` 列优先、`Domains` 首条兜底；
   家族排名 = 家族内 `final_score` 总和）；
4. `--top_n N`：`stage2_final_ranking.csv` 的 RRA 名次前 N（agent 内置默认 `DEFAULT_TOP_N=20`）。

显式指定范围即 `explicit_scope=True`：**不受 `--max_genes` 截断**，且改用 **cohort 分批**（全体基因
共享上下文滑窗）。默认（未指定范围）时 `degraded=True`（记入 manifest）。

### 2.3 关键默认参数（以 runner 为准；agent 直连 CLI 时部分默认不同，见备注）

| 参数 | 默认值 | 用途 |
|---|---|---|
| `--output_name` / `--mechanism_dir` | `out/new` / `Mechanism_Agent` | 输出根目录 / 本 agent 输出子目录 |
| `--background` | `input-clean-new/background.yaml` | 实验背景 YAML/文本（必需） |
| `--no_clear_output` | 关（默认**清空** `mechanism_dir`） | 保留旧产物 |
| `--batch_size` / `--batch_overlap` | `15` / `3` | 每 LLM 批基因数 / 大连通分量滑窗重叠 |
| `--max_genes` | `300` | universe 基因数上限（仅非显式范围时截断） |
| `--ppi_edge_min` | `0.5` | PPI 建边分数阈值 |
| `--shared_theme_conf_min` | `0.75` | 共主题建边的 mapping 置信度阈值 |
| `--relation_mode` | `both` | `both` / `pairs_only` / `effects_only` |
| `--pair_evidence_max` | `DEFAULT_PAIR_EVIDENCE_MAX = 15` | 每 payload 基因对证据上限（PPI 优先，控 token） |
| `--no_reduce_top_theme` | 关（默认只留最高置信度主题） | 保留每基因全部主题 |
| `--generator_workers` / `--reviewer_workers` | `8` / `8` | Generator / Reviewer 并发 |
| `--no_review` | 关 | 跳过独立审计（仅调试 Generator） |
| `--thinking` | 关 | 开启模型思维链（默认关以保证确定性 JSON；开启时 GLM/Kimi `budget_tokens=65536`） |
| DEG 系列 | `--gene_id_col=gene`、`--logfc_col=combined_logFC`、`--padj_col=padj`、`--padj_max=0.05`、`--logfc_min=1.0`、`--basemean_col=baseMean` | 表达方向扩展 |
| `--dry_run` | 关 | 0 LLM 调用，只准备分批并打印计划 |
| `--global_synthesis` / `--synthesis_model` | 关 / 同 `--model` | Pass 2 跨模块全局叙事（需 ≥2 模块） |
| `--no_literature` | 关（默认**开启**文献扩展） | 关闭文献检索/总结（行为与扩展前一致） |
| `--lit_workers` | `4` | 文献检索 + 筛选 + 总结的并发线程数 |
| `--literature_model` | 同 `--model` | 文献筛选/总结用的模型 |
| `--ncbi_api_key` | None | 可选 NCBI api_key（E-utilities 限速 3/s → 10/s） |
| `--api_url/--api_key/--model` | `main/.env` 的 `GLM_*` | Generator/Reviewer/Narrator/全局综合默认同模型 |
| `--generator_*/--reviewer_*` | None | 单独覆盖生成/审核侧凭证与模型 |

> 备注：agent 自身 CLI（`python main/agents/Mechanism_Agent/mechanism_generator_rank_aware.py`）的
> DEG 列名默认是 DESeq2 风格（`gene_id` / `log2FoldChange`），且参数名用连字符（`--top-n` 等）；
> 经 `run_Mechanism_Agent.py` 运行时被 runner 覆盖为本项目列名（`gene` / `combined_logFC`）。
> `--evidence_top_k` 已废弃（保留仅为兼容，传入被忽略）。

### 2.4 运行方式

```bash
# 最小运行（默认 RRA 排名 top-20，含 Reviewer）
python run_Mechanism_Agent.py --output_name out/new --background input-clean-new/background.yaml

# 显式范围
python run_Mechanism_Agent.py --output_name out/new --top_n 50
python run_Mechanism_Agent.py --output_name out/new --input_genes my_genes.csv
python run_Mechanism_Agent.py --output_name out/new --gene_ids BnaC04G0050900ZS,BnaC01G0240100ZS

# 0 LLM 调用，只验证分批
python run_Mechanism_Agent.py --output_name out/new --dry_run

# 加全局综合 + 关闭表达方向扩展
python run_Mechanism_Agent.py --output_name out/new --global_synthesis --deg_table ""

# 关闭文献扩展（离线环境 / 不需要文献佐证时）
python run_Mechanism_Agent.py --output_name out/new --no_literature
```

整条 pipeline：`run_pipeline.py --top_n 20`（同时作 Traceviz 的 `--top`）。

## 3. 分析步骤详解

### 阶段 0：准备（`prepare_batches`）

1. **读入并建索引**：`annotation_index`（注释）、`mapping_index`（基因→主题）、`theme_index`（主题定义）、
   `parse_rank_entries`（`gene_rank.json`）、`parse_rank_csv`（RRA 名次 → `ranked_order`）。
2. **rank_info 加载**：从 `stage2_final_ranking.csv` 读每基因
   `rank / rank_evidence / rank_network / rank_expression / evidence_raw / network_degree` 六字段，
   存 `config["_rank_info"]` 供 3.4 的中心性保证使用。
3. **主题范围瘦身**：默认每基因只保留 `theme_confidence` 最高的一个主题
   （`reduce_mappings_to_top_conf`）——每 10 基因 6~7 个全量主题曾把 reviewer payload 推到 ~40KB
   触发 GLM 空响应；`--no_reduce_top_theme` 关闭。
4. **基因范围（`build_gene_universe`）**：见 2.2 四选一；universe 排序有 RRA 名次时按名次、
   否则按 final_score 降序（均以 gene_id 决胜，确定性）。
5. **表达索引（`load_expr_index_from_config` → `load_expression`）**：多份 DEG 表按基因聚合，产出每基因
   `expr_status`（`consistent_up` / `consistent_down` / `partial` / `conflicting` / `missing`）、
   `direction`、`usable_for_direction`、`basemean`、`expression_level`（baseMean 按 DEG 表全集四分位
   分桶 `high/mid/low`，`low` 不参与方向判断；列不存在时该维度自动关闭）。
   `|logFC|` 低于 `--logfc_min` 的基因 `usable_for_direction=False` 且强度桶标 weak（`expr_status`
   本身不变）；logFC 强度另分桶 strong≥2.0 / moderate≥1.0 / weak。记录覆盖率并在不足时警告
   （ID 命名空间不匹配 → `missing`）。
6. **建无向对图（`build_pair_graph`）**：PPI 边（≥ `--ppi_edge_min`；同一基因对跨主题重复出现时取
   **max score**）+ 共主题边（双方共享同一主题且该基因-主题 mapping 的
   `confidence ≥ --shared_theme_conf_min`——用的是 `final_mapping.json` 的 mapping 置信度，不是
   theme_gene_pairs 的 theme_confidence），返回邻接表与两套 pair 集合。
7. **证据图（`build_evidence_graph`）**：节点 = universe 基因 + 每基因的属性/注释证据条目；边 = PPI ∪ 共主题。
   - 节点证据 ID：`EV-G-<gene>-<FIELD>`（FIELD ∈ FUNC/GO/FAM/DOM/SUB/KEGG/PLT，由 `EV_NODE_FIELDS` 定义；
     每基因必有 `EV-G-<gene>-FLAGS`（regulator flags），有表达记录则加 `EV-G-<gene>-EXPR`）；
   - 边证据 ID：`EV-PPI-<a>|<b>`（含 score）、`EV-THEME-<a>|<b>`（含共享主题列表）；
   - `evidence_index` 是**引用校验的唯一合法集合**；`stats` 记
     `n_nodes / n_edges / n_ppi_edges / n_theme_edges / n_evidence_items`。
8. **方向线索挖掘（`mine_directional_clues`）**：对每条无向边**双向**尝试四类注释线索
   （`independent=true`，是方向边的**唯一合法来源**）：

   | 线索类型 | 源头条件（regulator flag） | 对侧条件（注释正则，按 GO → Function → Domains → KEGG 顺序搜索） | relation 提示 |
   |---|---|---|---|
   | `annotation_ptm` | `protein_kinase` 或 `phosphatase` | 磷酸化 / 去磷酸化 / kinase activity | `phosphorylate` |
   | `annotation_ubiq` | `ubiquitin_ligase` | 泛素化 / proteasome / proteolytic | `ubiquitinate` |
   | `annotation_signal` | `hormone_signaling` | 激素响应类 GO（auxin/ABA/ethylene/JA/SA/GA/BR/CTK/SL） | `activate` |
   | `regex_tf` | `dna_binding_tf` | 转录调控类 GO（弱线索） | 由表达符号定（同号 activate / 异号 repress），符号不可用则 `relation_hint=None` |

   另有一条**表达符号组合线索**（`evidence_type="expression_sign"`，`independent=False`）：双方
   `usable_for_direction` 时记录同号/异号提示——**单独不构成方向来源**（enforce 规则 d 只认 independent）。
   线索 ID 为 `CLUE-0001...`，也写入 `evidence_index`。
9. **regulator flag 检测（`detect_regulator_flags`，六类调控者类别）**：对 `Family + Domains + GO +
   Subcellular` 四字段合并文本转小写做关键词正则（**Function 刻意排除**，保证 Reviewer 证据面与
   Generator 不相交）；任一模式命中即置 flag，结果按字母序返回。数据集只带 GO term **名称**
   （无 GO ID），故全部为文本匹配。六类 flag 及具体匹配模式（`REGULATOR_PATTERNS` 正则原文）：

   | flag | 匹配模式（正则，不区分大小写） |
   |---|---|
   | `dna_binding_tf` | TF 家族词边界匹配：MYB / WRKY / NAC / bHLH / AP2 / ERF / bZIP / HSF / TCP / DOF / GZ / GATA；"transcription factor"、"DNA-binding"、"sequence-specific DNA" |
   | `protein_kinase` | "protein kinase"、"kinase domain"、Ser/Thr(eonine) kinase、"receptor kinase" |
   | `phosphatase` | "phosphatase" |
   | `ubiquitin_ligase` | F-box、RING（finger/type/domain 均可）、U-box、"ubiquitin-protein ligase"、"E3 ligase" |
   | `chromatin_modifier` | "chromatin"、histone acetyl/methyl/deacetyl、"chromodomain"、"romodomain"（词边界） |
   | `hormone_signaling` | auxin / abscisic / ABA / ethylene / jasmonat\* / salicylic / gibberell\* / brassinosteroid / cytokinin / strigolactone / "response to …hormone" |

   flag 的四处用途：① `mine_directional_clues` 的**源头条件**（见第 8 步线索表；`hormone_signaling`
   另是 signal 线索的专属源头条件 `CLUE_SIGNAL_SOURCE_FLAGS`）；② **R4 / enforce 规则 e** 的
   源头 flag 要求（`RELATION_SOURCE_FLAGS`：activate/repress→`dna_binding_tf`；phosphorylate→
   `protein_kinase` 或 `phosphatase`；ubiquitinate→`ubiquitin_ligase`；`chromatin_modifier` 不对应
   任何 relation 要求）；③ Reviewer facts 的 `regulator_flags` 字段（R4 审核依据）；④ 证据图
   节点条目 `EV-G-<gene>-FLAGS`（每基因必有）。
10. **文献扩展（`run_literature_stage`；`--no_literature` 关闭，`--dry_run` 跳过）**：逐基因并发
    （`--lit_workers`，默认 4）执行「缓存优先检索 → LLM 筛选 → LLM 总结 → 落盘缓存」，永不抛异常：
    - **检索（`retrieve_gene_papers`）**：Europe PMC / PubMed / OpenAlex / Crossref 四源合并，
      **阶梯命中池 ∪ 裸符号池**——阶梯查询为「精确 gene ID → 符号+物种」（首个命中 ≥1 篇的级别生效，
      胜负只由精准源 EPMC/PubMed 判定）；无论阶梯命中与否，**裸符号（无物种约束，`BnaXxx` 与剥
      `Bna` 前缀的 `Xxx` 两形态）四源查询无条件并入同池**（`via_bare_symbol` 留痕），跨物种同符号
      直系同源文献由此进入、交由筛选层 `homolog_match` 把关。池合并按跨源去重键（PMID → DOI →
      标题词集）归并 + **预印本→正式版合并**（标题词集包含度 ≥0.6 且年份吻合只留正式版），截到
      `LIT_CACHE_HARD_CAP=60`（检索安全上限 `LIT_POOL_HARD_CAP=50`）；全部 0 命中走模糊源兜底
      （OpenAlex → Crossref，带本地布尔保障）。**符号解析三级链**（覆盖 307 表 ∪ crop 表 = 317 物种）：
      L1 本地 `gene-info/<taxid>.csv`（UniProt 导出）→ L2 油菜 ZS11 特例表（`display_id` 同规则）→
      L3 在线链 mygene（附 entrezgene uid 回环验证）→ UniProt 双查询 → KEGG，符号过 locus 回显/
      蛋白名严格校验；解析结果缓存于 `00_literature/_ladder_hits.json` 与逐基因缓存。NCBI 调用
      全局限速（无 key 3 req/s，`--ncbi_api_key` 后 10/s）；HTTP 层 429/指数退避重试
      （`LIT_GET_MAX_TRIES=6`）。检索只按基因本身（ID/符号）召回、不带表型约束——表型相关性
      完全交给筛选层判定（表型词 AND 进查询会过早清空池子，召回与精度分层）。
    - **LLM 筛选（`LIT_FILTER_SYSTEM`）**：逐篇判**七个布尔 + 一个分类字段**，每次判
      `LIT_FILTER_CHUNK=6` 篇，selected 由本地规则重算（`_lit_filter_selected`，不信任 LLM 的
      自选结果）。七个布尔判据（早期版本只判前述四布尔——annotation_match / gokegg_match /
      phenotype_discussed / phenotype_match，即 "four Boolean relevance criteria"；`homolog_match`
      为第五布尔、`is_review`/`phenotype_other` 为第六/七布尔，逐版演进而来）：

      | 判据 | 含义 |
      |---|---|
      | `annotation_match` | 论文报告了**该基因本身**的具体实验/功能结果（同物种、同符号或同 gene ID）；仅与 Function 注释主题一致、或只在家族级 survey 中出现，**不算** |
      | `homolog_match` | 论文**主要对象**是本基因在其它物种的同源/直系同源基因——同符号（如 Arabidopsis WRKY40 对 BnaWRKY40）或明确陈述同源关系，且被深入研究（非顺带提及）；仅当同源的功能/调控发现可合理迁移到本基因时置 true |
      | `gokegg_match` | 摘要提及的功能/过程/通路与本基因 GO/KEGG 注释一致；同源论文按**同源化注释**判定（同源保功能）；未供给 GO/KEGG 时改按 Function 注释判定 |
      | `phenotype_discussed` | 摘要是否讨论过实验的表型语境（`phenotype_terms` 所列性状/胁迫） |
      | `phenotype_match` | 摘要把本基因（或其同源基因）与该表型语境联系起来 |
      | `phenotype_other` | 论文**主线**实验表型是明显不同的无关农艺性状（如实验研究菌核病抗性，论文研究分枝角/株高/花期/果实品质/氮利用…）；纯分子机制论文与其它病害/胁迫论文置 false |
      | `is_review` | 论文是家族/领域综述·survey·meta 分析（典型信号：标题/摘要含 "review"、"research progress"、"advances in"、"genome-wide identification of the … family"），无新的一手实验数据 |
      | `phenotype_relation`（分类） | 按**表型同类性**三分类：`direct`=直接研究/联系目标表型本身（如菌核病/茎腐病抗性）；`indirect`=主线实验表型是与目标**同类**的表型（先从 phenotype_terms 判定目标类别，菌核病=真菌病害 → 只认其它真菌病害：灰霉病、枯萎病、白粉病、锈病等；病毒/细菌病害、非生物胁迫、激素/发育性状即使防御相关也判 none）；`none`=其余（纯分子机制——结合/表达调控/蛋白复合体/蛋白稳定性、激素发育表型、非生物胁迫、不同病原类型的病害） |

      **入选规则（全部满足才 selected）**：
      (a) 基因维度 = `annotation_match` **或** `homolog_match`；**且** (b) `gokegg_match`；
      **且** (c) `is_review` = false（综述一票否决）；**且** (d) `phenotype_other` = false
      （无关性状一票否决）；**且** (e) `phenotype_relation` ∈ {direct, indirect}
      （`none` 一票否决——机制再深也不入选）；**且** (f) `phenotype_discussed` = false
      **或** `phenotype_match` = true。validator（`validate_lit_filter`）要求七个布尔 +
      分类字段逐篇齐全（缺失即触发重试）。
    - **LLM 总结（`LITERATURE_SYSTEM`）**：只对选中论文产出 ≤150 词英文摘要 + regulatory_findings +
      phenotype_relevance + pmids；总结者若一个 PMID 都不认（`summary.pmids` 空）→ 判定文献与该基因
      无关，不进入机制生成。
    - **证据并入（`add_literature_evidence`）**：每基因一条 `EV-LIT-<gene>`（kind=literature，
      text 截 600 字符）写入 `evidence_index` 并 append 到节点 `evidence_ids`——引用白名单自动纳入。
      **方向边规则不变**：方向仍需 CLUE-* 独立线索，文献只支撑无向边/rationale。
    - **缓存 `00_literature/<gene>.json`（schema=`LIT_CACHE_SCHEMA`=11）+ `literature_summary.json`
      + `_ladder_hits.json`**：缓存优先（0 命中也写 `zero_hit` 标记避免重查；symbol 变更且 0 命中
      才重查）；检索结果、筛选判定、总结分层缓存——论文指纹 / filter 模型 / summary 模型任一变更
      才重做对应层（schema 11 引入七布尔 + 分类与同类表型约束，旧缓存整体重检）。清空输出时该
      目录自动挪出再挪回。
    - **降级**：检索/筛选/总结任一层失败 → 该基因 `no_literature`（reason 记入统计），管线照跑；
      顶层灾难性失败记日志返回空。
11. **分批（`build_batches`）**：
    - **cohort 模式**（`force_cohort=explicit_scope`）：全部基因作为一个队列滑窗
      （`step = batch_size - overlap`），保证能生成相互关系，不产生 effects-only 批；
    - **component 模式**（默认）：对连通分量滑窗；<3 基因的碎片合并为 `effects_only=True` 的批
      （只做基因→表型效应，不生成基因间关系）。
    - 批 ID `B01, B02, ...`；批内排序按 `(-final_score, gene_id)`。
12. **批内证据切片**：每批挂 `_annotations`（**只含 Function 文本与 Gene Names 短符号**，
    Function 截断 `GEN_FIELD_CHARS=400`，贫信息原则）、`_annotations_full`、`_expr`、`_ev_edges`
    （批内无向关联）、`_ev_clues`、`_ev_clue_pairs_independent`、`_ev_ids`（本批合法引用 ID 全集，
    用于幻觉引用剔除）、`_rra_rank`（基因→RRA 名次映射，供 payload `rra_rank` 字段与 rank-aware
    证据截断使用）。分批定义落盘 `batches/batch_<Bxx>.json`。

`--dry_run` 到此为止（0 LLM 调用）；`--deg_table ""` 显式禁用 DEG；PPI 产物目录缺失（如 pipeline
`--skip_ppi` 未跑 PPI）时建边自动降级为共主题关联（注意 agent/runner 本身**没有** `--skip_ppi` 参数）。

### 阶段 1：`01_generator` — Generator（schema v2，先出边后成文）

- **payload（`build_generator_payload`）**：实验背景（含表型）+ task_scope（max_relations = 2×批内基因数）+
  每基因 Function 文本与 Gene Names 短符号 + **`rra_rank`（RRA 名次，1 = 最高优先）** +
  表达定性（direction/level/status/usable）+ 映射主题（默认仅最高置信度主题）+
  证据图切片（`cap_pair_evidence` 截到 `--pair_evidence_max`：PPI 对按 score 降序、主题对按共享主题数
  降序，**并列时按两基因 RRA 名次之和升序决胜**——top 基因对始终留在 LLM 视野；另有**配额保证**：
  批内 RRA top-5 基因各至少占 `MIN_TOP_VISIBLE=2` 个名额，不足时换入该基因最强的候选对、换出不含
  任何 top-5 基因的最弱对）+ 线索列表（`clue_payload_rows`：independent 排前，**并列按两基因 RRA
  名次之和升序**，上限 2×pair_evidence_max）。
- **硬约束（prompt）**：
  - 每条边两端都必须是本批基因，不得提及范围外基因；
  - **方向边**（activate/repress/phosphorylate/ubiquitinate）**只许出现在有 `independent=true` 线索的
    基因对上**，且须遵从线索的 relation 与 source→target 方向；
  - 每条边**必须引用至少一个合法证据 ID**（CLUE-* 和/或 EV-*）；无引用的边非法；
  - **Rank priority**：每基因条目带 `rra_rank`（1 = 最高）——网络须**锚定在名次最靠前的基因上**，
    它们必须是连接最多的中心 hub；选边时优先名次更靠前的基因对，名次靠后的基因居外围；
  - activate/repress 需表达方向一致（同号 activate / 异号 repress）；任一基因
    `usable_for_direction=false` 或 status 为 `conflicting`/`missing` 时该对只能用 `undirected`；
  - PPI 是计算预测，**不得表述为实验验证**；不得引用外部通路、同源基因、其他物种基因或 payload 之外的任何参考。
  - **文献引用（文献扩展开启时）**：gene 条目可能带 `literature_summary`（EV-LIT-<gene>）——可以引用该 ID
    为**无向边**补充证据或支撑 rationale（表述为 "reported in the literature"）；**文献永远不支撑方向**，
    方向边仍须有该基因对的独立 CLUE-* 引用。
- **validator（`validate_generator_edges`）**：经 `normalize_edge_entry` 规范化（relation 不在
  `RELATION_ENUM` 内按 undirected 兜底；空基因、`source==target`、批外基因直接丢弃）；
  无证据引用/幻觉引用/无线索方向边逐条剔除记 `rejected_edges`；「有 independent 线索却 0 合规边」
  抛错整批重试；`edges` 缺失/非 list 抛错（`draft_passage` 为空串不抛错、不触发重试）。
  同批内同基因对的**去重取强不在 validator**，发生在阶段 3 的 `assemble_network`。
- **并发**：`ThreadPoolExecutor(max_workers=generator_workers)`；失败批记
  `errors/generator_batch_<Bxx>.json` 并存 `parsed_response` 便于排查。
- **输出**：`01_generator/batch_<Bxx>.json`（`batch_id / edges / draft_passage / rejected_edges`）。

### 阶段 2：`02_review` — Reviewer + 本地硬校验

**Reviewer（信息不对称审核）**

- **facts（`build_reviewer_facts`）**：每基因给出 Generator **没看过**的注释类：GO term、Family、
  Domains、Subcellular、Planteome trait（含 TO/PO/PATO 术语正则提取）、KEGG pathway，以及由此派生的
  regulator flags、表达完整明细与 `rank_category`（gene_rank.json 的类别字段，非名次）；字段截断
  `REV_FIELD_CHARS=400`。`directional_clues` 双侧都给（它是管线硬约束而非假设来源）。
- **审核规则（prompt，`REVIEWER_SYSTEM_BASE`，共六条，编号 R1–R6 连续）**：Reviewer 逐边审计，
  判 `"pass"`（relation 与方向均有注释支撑）或 `"revise"`（relation 错误、夸大或无支撑——修正
  方式：降级为 `undirected`、置 `hedged=true` 或剔除非法证据引用），并在 `issues` 里标注违反的
  规则号（如 `R4`）。具体内容：
  - **R1（表型因果须有注释支撑）**：表型/因果解读必须有该基因的 GO term、Planteome trait term 或
    KEGG pathway 支撑；否则边的 rationale 必须保持假设性措辞（"may contribute to"），
    **不得**写成断言式（"confers resistance"）。
  - **R2（方向边的注释可解释性）**：方向边必须在注释证据上可解释——共享 KEGG 通路、互补的 GO
    分子功能、一致的亚细胞定位、或结构域级支持（如激酶结构域配磷酸化相关条目）四类锚点任一即可；
    注释给不出任何此类支撑时 revise 为 `undirected`。
  - **R3（PPI 只查合理性、不查真伪）**：draft 里的 PPI 对是计算预测，Reviewer **没有**互作数据——
    不得确认或否认预测本身，只检查两基因注释是否使该关联可信（plausible）；且绝不允许边被描述为
    "experimentally validated"（实验验证）。
  - **R4（方向边源头须带匹配 regulator flag）**：方向边的 source 基因必须携带与 relation 匹配的
    调控者 flag：activate/repress → `dna_binding_tf`；phosphorylate → `protein_kinase` 或
    `phosphatase`；ubiquitinate → `ubiquitin_ligase`；否则 revise 为 `undirected`。
  - **R5（禁止引入外部实体）**：不得引入未提供的基因、通路、表型或参考文献。
  - **R6（表达方向一致性，`REVIEWER_RULE_R6`，仅在有 DEG 数据时注入）**：断言 "A activates B" 须
    A、B 双方 `usable_for_direction=true` 且 `A.direction == B.direction`；断言 "A represses B" 须双方
    usable 且方向**不同**。任一基因 `expr_status="conflicting"`、`usable_for_direction=false` 或
    expression_level 为 low（低 baseMean）时 revise 为 `undirected` 并标 issue
    `expression_conflicting`。**R6 只约束 activate/repress（转录层）边，不约束
    phosphorylate/ubiquitinate（蛋白层）边——mRNA 水平不约束 PTM。**
  - **注入机制（`reviewer_system()`）**：`expression_enabled=False`（无 DEG 数据）时 prompt =
    `REVIEWER_SYSTEM_BASE + REVIEWER_RETURN_SPEC`（无 R6）；有 DEG 时在两者之间追加
    `REVIEWER_RULE_R6`。
- **权限**：只许修改/删边（降级 relation、加 `hedged`、剔除非法引用），**不许加新基因对、不许把
  undirected 升级为方向边、不许改边的基因**（validator 对升级边强制降回并标 `upgraded_direction_rejected`）。
- **validator（`validate_reviewer_edges`）**：新基因对丢弃、verdict 规范为 `pass`/`revise`、空 edges
  视为跳过审核抛错重试。

**本地硬校验（`enforce_edges`，五规则，纯代码、无 LLM，就地降级并记录）**

| 规则 | 触发条件 | 处理 |
|---|---|---|
| **a** `foreign_gene` | source/target 不在批内基因集 | 整条丢弃（规范化阶段） |
| **b** `phantom_evidence` | 引用 ID 不在证据图（`_ev_ids`） | 剔除幻觉引用；剔完为空 → 降 `undirected` |
| **c** `sign_inconsistent` | activate/repress 与 logFC 符号矛盾 | 降 `undirected` |
| **d** `no_directional_clue` | 基因对无 independent 线索却给方向 | 降 `undirected` |
| **e** `R4_source_flag_missing` | 源头缺少该 relation 要求的 regulator flag | 降 `undirected` |
| （附） `expression_unusable` | 双方都有表达记录、任一不可用（低表达/符号冲突） | 降 `undirected` |

违规边强制 `relation="undirected"`、`verdict="revise"`，追加 `issues`（去重）与 revision 说明。
违规数与按规则分布汇总写 `02_review/edge_enforcement.json`（`n_violations` / `by_rule` / `per_batch` /
`violations`），另写 `02_review/review_issues.md`（被 revise 的断言清单，中文可读）。

**失败回退**：Generator 成功但 Reviewer 失败的批，退回 **Generator 边（过一遍 enforce）** 并标
`review_failed; generator edges kept`（不丢失结果）。`--no_review` 时全部边直接标 `verdict="pass"`
再过 enforce，`review_notes="review_skipped"`。

**输出**：`02_review/batch_<Bxx>_reviewer.json`（修订后边表 + `review_notes`）。

### 阶段 3：`03_final` — 跨批组装网络 + 排序感知中心性 + 内部证据分级 + Narrator

**跨批组装（`assemble_network`）**

- 输入 = 各批审核后的边（审核失败但已回退 Generator 边的批也收，按有无 `edges` 判断）；
- 按 `normalize_relation_key(source, target)`（无向规范化，字典序）分桶：
  - **同对同 relation 同方向** → 去重**取强**（合并 `batches` 来源与 `evidence` 引用）；
  - **同对出现多个不同有向 relation** → 视为**冲突**，按（证据源数、审核 `pass`、引用数）裁决保留一条，
    其余记入 `conflicts`（裁决记录写入 `network_summary.json`）。
- **S0–S3 内部证据分级**（`edge_evidence_sources`，**只数管线内部证据源**，全程可回查）：

  | tier | 含义 |
  |---|---|
  | `S3` | 独立线索（`clue`）+ PPI/共主题关联（`association`）+ 表达符号一致（`expression`）三源齐备 |
  | `S2` | 任两源 |
  | `S1` | 单源（实际只剩「仅线索」，表达单独不构成方向来源） |
  | `S0` | `undirected`（仅关联） |

  表达量分级可用时，`expression` 源须至少一方为 `high`；无该维度时退回「方向一致即给源」。
- `logfc_consistency` = `consistent` / `inconsistent` / `not_applicable`（PTM 类边不受 mRNA 约束）。

**排序感知后处理（`_ensure_top_rank_centrality`，top-3 锚点版）**

`rank_info` 非空时执行：目标从「rank-1 一个基因度数最高」升级为「**RRA 排名前 `top_k=3` 的基因是
全网连接最多的 hub，且度数按名次严格递减（rank-1 最高）**」。相对旧版的三处修复/改进：

- **覆盖 top-3 锚点**（不再只补 rank-1）；锚点 = universe 按 RRA 名次升序（无名次者垫底、gene id
  决胜）取前 3；
- **候选池 = 整个 universe**（旧版只限 top-10 的另外 9 个基因——当原 hub 度数很高、所需补边数 > 9
  时候选池必然耗尽，兜底失效）；
- **目标度数按名次递减**，每个锚点按三重约束计算：底线 = `max(补边前非 anchor 最大度数快照
  non_anchor_max0, 名次更靠后 anchor 的当前度数) + 1`（修倒挂）；公式目标 =
  `non_anchor_max0 + (k-1) + (k-i)`（k-1 预留非 anchor 被 anchor 补边抬高的余量，k-i 保证锚点间
  递减）；上限 = 严格低于前一个锚点的实际度数。生成端已让 top 基因自然成为 hub 时（公式目标低于
  现状）**不补边**；候选基因跳过已连接对、并跳过度数已达 `max_degree` 的基因（补边不该把非 anchor
  也抬成 hub）。

虚拟边字段不变：`relation="undirected"`、`tier="S0"`、`evidence_types=["rank_boost"]`、
`evidence=["RANK_BOOST"]`、`verdict="pass"`、`hedged=true`、`batches=["rank_boost"]`。RANK_BOOST 边
**计入度数**：hubs top10 与模块划分都在该后处理之后计算，rank-1 基因常居 hub 首位。此函数只是
**最终兜底**——生成端已通过 payload 的 `rra_rank` 字段 + rank-aware 证据截断（见第 6 节）优先以
高排名基因为中心。

**模块划分（`network_modules`）**：按最终网络的**无向连通分量**划模块，按 `(-边数, module_id)` 排序后
重编号 `M01, M02, ...`；每模块记 `genes` 与 `edge_indices`。

**落盘**：`03_final/directed_network.tsv` + `network_summary.json`（stats / conflicts / hubs top10 / modules）。

**Narrator（叙述化）**

- 对每个有边的模块调 LLM（`build_narrator_payload`，模块间并发复用 `generator_workers` 线程池）：
  输入该模块基因的 Function + 表达方向 + 该模块全部边的 relation / tier / 证据
  （文献扩展开启时另带每基因 `literature_summary` + PMIDs）。
- **硬约束（prompt）**：每个方向性陈述**必须对应一条已提供的边**（"A activates B" 仅在存在
  `A→B relation=activate` 的边时方可写），绝不发明方向、基因对或 relation；S1 边必须 hedged
  （"may activate" / "is predicted to"），S2/S3 可直述，S0 只能描述为关联；`edge_class="rank_guidance"`
  的边（RANK_BOOST 结构性补边）**无证据支撑，不得据其归因任何机制/共功能/共享生物学**——机制
  推理只能建立在 `edge_class="evidence_backed"` 边上，提及该连接时只能作为拓扑维持性连接表述
  （"connected to keep the top-ranked gene central"）；只许提及本模块基因；
  表型因果保持假设性；不得引用外部通路/其他物种基因。
- **文献背景（文献扩展开启时）**：文献发现只许以**被动/报道式背景**出现（"X has been reported to
  be induced under low oxygen"，按 PMID 归因），主动方向陈述仍只允许对应网络边，不得把文献发现
  表述为本网络的边。
- **超纲反馈重写**：payload 可带 `corrections_required`（上一轮被判定超纲的陈述），模型**只修那些
  陈述**。validator `check_text_against_edges` 用 `extract_directional_triples`（支持别名索引、被动语态
  跳过、主宾语窗口 `TRIPLE_MAX_WINDOW=120` 字符、动词两侧夹其它基因 mention 时保守跳过该对）抽取
  三元组并与边表比对，超纲即带反馈重试，
  **最多 3 轮**（温度 0 下纯重试会死循环，反馈是收敛唯一途径）；3 轮失败该模块记
  `errors/narrator_<Mix>.json` 并跳过叙述（**网络不受影响**，其余模块不受影响）。
- **最终文本** = 各模块段落按模块序拼接；**草稿文本** = 各批 `draft_passage` 拼接
  （写入 `mechanism_text.md` 作对照）。
- 网络边转 claims 视角伪断言（`RELATION_SUMMARY_VERB` 动词）后进入表达审计。

**表达方向审计（`run_expression_audit`，本地、不调 LLM）**：对每条 activate/repress 边独立复算符号
一致性，统计 `n_claims_audited` / `n_inconsistent` / `verdict_counts`，并把每基因 INCONSISTENT 计数并入
`gene_pass_revise_evidence.csv`；仅有 DEG 数据时才写 `03_final/expression_audit.json`。

### 阶段 4：`04_global` — 可选 Pass 2 全局综合

- 模块非空时写出 `04_global/module_summaries.json`：每模块由 `build_module_summary` 生成的**确定性**摘要
  （成员基因、边数、tier 分布、hub top3、主题等，另含 `n_rank_guidance`——该模块 rank_guidance
  结构补边计数）。网络零边 → 无模块 → 该文件与 04_global 目录都不写。
- `--global_synthesis` 且模块数 ≥2 时，把模块摘要（**不是全文**——规模 ∝ 模块数而非基因数）+
  全网 tier 分布（`tier_totals`）+ 背景喂给一次 Generator（模型取 `--synthesis_model`，默认同
  `--model`）生成 2-4 段跨模块叙事（模块/hub 上下游、通路汇聚、前馈模式），须保留 tier 措辞；
  rank_guidance 边只能当作**拓扑脚手架**、绝不作为机制证据；写 `global_narrative.json` / `.md`。
- 失败只记 `errors/global_synthesis.json`，**不影响主产物**。

## 4. LLM 调用基础设施（`call_json_llm`）

- **请求**：`POST {api_url}/chat/completions`，`temperature=0`、`max_tokens=16384`、单次超时 300s、
  `response_format={"type":"json_object"}`；`extract_json()` 兼容 ```json 围栏与花括号截取。
- **thinking 控制**（默认禁用，保证确定性 JSON）：deepseek → `extra_body={"thinking":{"type":"disabled"}}`；
  bigmodel/glm → `request["thinking"]={"type":"disabled"}`；kimi/moonshot → 同 GLM 且强制
  `temperature=0.6`（`--thinking` 开启时改 1.0）。`--thinking` 开启时 GLM/Kimi `budget_tokens=65536`、
  `max_tokens=98304`。
- **重试**：最多 **8 次**；HTTP 429 退避 `30 + attempt×20 + jitter(0,15)` 秒（打散并发惊群），
  其它错误指数退避 `2^attempt + jitter(0,1.5)` 秒；空 content、JSON 解析失败、validator 抛错均按失败重试。
  **无响应缓存**（每次运行都真实调用）。
- **调用点**：Generator（提边+草稿）、Reviewer（逐边审计）、Narrator（模块叙述，复用 generator
  模型配置）、GlobalSynthesis（`--synthesis_model` 可单独指定）；文献扩展开启时另有两类——
  LitFilter（逐篇相关性筛选，每次判 `LIT_FILTER_CHUNK=6` 篇）与 LitSummary（逐基因总结，模型取
  `--literature_model` 默认同 `--model`），均复用 `call_json_llm` 的重试与 validator；重试耗尽仍失败
  时该基因降级为 `no_literature`（reason 入统计），不阻塞管线。

## 5. 输出产物

```
Mechanism_Agent/
├── 00_literature/                       文献扩展缓存（--no_literature 时无此目录）
│   ├── <gene>.json                      每基因：检索论文池 + 七布尔/分类判定 + 总结（分层缓存，schema=11）
│   ├── _ladder_hits.json                检索构成留痕：阶梯命中查询 / 裸符号并入数 / 预印本合并数
│   └── literature_summary.json          合并摘要：model + stats（覆盖数/检索数/保留数/四源贡献）+ 逐基因明细
├── 00_evidence/evidence_graph.json      证据图（nodes / edges / clues / literature / stats / clue_stats）+ schema_version
├── 01_generator/batch_<Bxx>.json        Generator 边假设 + draft_passage + rejected_edges
├── 02_review/
│   ├── batch_<Bxx>_reviewer.json        Reviewer 修订边表 + review_notes
│   ├── edge_enforcement.json            边级硬校验报告（n_violations / by_rule / per_batch / violations）
│   └── review_issues.md                 被 revise 的断言清单（中文）
├── 03_final/
│   ├── directed_network.tsv             ★第一产物：有向、逐边挂证据的调控网络（含 RANK_BOOST 边）
│   ├── network_summary.json             网络统计 + 冲突裁决 + top10 hub + 模块成员表
│   ├── mechanism_text.{json,txt,md}     最终机制文本（.md 含「Generator 草稿 vs Narrator 终稿」对照）
│   ├── narration_M<nn>.json             各模块 Narrator 原文（含反馈轮数）
│   ├── gene_pass_revise.json            每基因 pass/revise 统计 + 涉及断言
│   ├── gene_pass_revise_evidence.csv    每基因判定 + 全部证据列（31 列，按 final_score 降序）
│   ├── relations.tsv                    claims 视角无向对照边表（可导入 Cytoscape）
│   └── expression_audit.json            本地方向一致性审计（有 DEG 数据时才存在）
├── 04_global/{module_summaries.json, global_narrative.json/.md}
├── batches/batch_<Bxx>.json             分批定义 + 本地证据（含表达聚合明细，不入 LLM）
├── errors/                              LLM 调用失败记录（正常为空）
├── run_manifest.json                    运行清单
├── overview.md                          人类可读入口（中文）：机制文本 + pass/revise 表 + 质量诊断
└── README.md                            目录说明
```

### `03_final/directed_network.tsv` 列说明

| 列 | 含义 |
|---|---|
| `source` / `target` | 有向边两端基因 ID（`undirected` 边按字典序存放） |
| `relation` | `activate` / `repress` / `phosphorylate` / `ubiquitinate` / `undirected` |
| `tier` | S0–S3 内部证据分级（S0=undirected，S1=单源，S2=双源，S3=三源） |
| `evidence_types` | 命中的证据源（`clue` / `association` / `expression` / `rank_boost`，分号分隔） |
| `evidence_ids` | 支撑该边的全部证据 ID（EV-* / CLUE-* / RANK_BOOST，可回查 `00_evidence`） |
| `logfc_consistency` | `consistent` / `inconsistent` / `not_applicable`（PTM 类边不受 mRNA 约束） |
| `verdict` | `pass` / `revise`（revise = 被 Reviewer 或本地硬校验降级修订过） |
| `hedged` | 是否要求弱化措辞（`true`/`false`） |

边表按 `(source, target, relation)` 排序落盘（确定性）。

### `run_manifest.json` 关键字段

- **选型与配置**：`background_file` / `phenotype_source` / `phenotype_terms` / `analysis_scope` /
  `explicit_scope` / `degraded_input` / `n_universe_genes` / `n_batches` / `batch_size` / `batch_overlap` /
  `ppi_edge_min`；`--top_families` 时另含家族构成表；
- **证据与线索**：`evidence_graph`（`stats`）、`directional_clues`（`stats`）；
- **文献**：`literature`（`enabled` / `model` / 开启时含 `n_genes_universe` / `n_genes_with_lit` /
  `n_papers_retrieved_total` / `n_papers_kept_total` / `source_counts` / `per_gene`）；
- **网络**：`network`（`n_edges` / `n_directional` / `tier_distribution` / `relation_distribution` /
  `n_conflicts` / `n_modules` / `n_narrated_modules` / `n_pass` / `n_revise`）；
- **质检**：`edge_enforcement`（`n_violations` / `by_rule`）、`quality`（`n_edges` / `n_directional` /
  `tier_distribution` / **`n_text_triples` / `n_beyond_network`（目标恒为 0）**）；
- **LLM 与并发**：`generator_model` / `reviewer_model` / `review_enabled` / workers；
- **表达**（有 DEG 时）：覆盖率、`status_counts` / `level_counts` / `audit`；
- `schema_version = "gene-regulatory-network-v2"`。

## 6. 排序感知（rank-aware）的准确边界

排名信息在代码中起**五处作用**：

1. **决定分析范围**：`--top_n` 按 `ranked_order`（RRA 名次升序）取前 N；CSV 缺失回退 final_score 排序；
   universe 内部按名次排序，影响分批内基因顺序；
2. **加载 `rank_info`**：六字段（rank / 三腿名次 / evidence_raw / network_degree）存入 config；
   批准备阶段另把名次写进 `batch["_rra_rank"]` 供 payload 与证据截断用；
3. **Generator prompt 注入**：每基因条目带 `rra_rank` 字段（1 = 最高优先），system prompt 写死
   **"Rank priority" 硬约束**——网络须锚定在名次最靠前的基因上（它们必须是连接最多的中心 hub），
   选边优先低名次基因对，高名次基因居外围；
4. **rank-aware 证据截断**（payload 侧两级）：`cap_pair_evidence` 在「PPI score 降序 / 共享主题数降序」
   主排序上加 **RRA 名次和决胜**（名次和小的基因对先保留），并有**配额保证**——批内 RRA top-5 基因
   各至少占 `MIN_TOP_VISIBLE=2` 个证据名额（不足时换入该基因最强候选对、换出不含任何 top-5 基因的
   最弱对；纯分数截断曾把 rank-1 基因 0.984 的 PPI 对全挡在窗口外，LLM 完全看不到 top 基因）；
   `clue_payload_rows` 同样按 independent 优先 + 名次和升序排线索（原来是按基因对字母序，偏向
   字母序小的基因）；
5. **`_ensure_top_rank_centrality` 后处理兜底**：保证 RRA 前 3 名基因是全网度数最高的 hub 且按名次
   严格递减（RANK_BOOST 虚拟边；候选池为整个 universe，见第 3.4 节）。

下游一致性：RANK_BOOST 边在 Narrator payload 中标 `edge_class="rank_guidance"`（机制推理只许建立在
`evidence_backed` 边上），模块摘要带 `n_rank_guidance` 计数。**名次数字没有**进入 Reviewer facts
（只有一个 `rank_category` 类别字段，是 gene_rank.json 的 category 列而非名次）与 Narrator 的
gene 条目；也没有动态调整 PPI/主题阈值。`mechanism_rank_based_plan.md` 设计稿中的「rank 分层动态
阈值（rank 1-5 ppi_min=0.3 → rank 20+ 0.6）」与「`--rank-aware`/`--rank-boost-*` CLI 参数」仍**未
实现**（prompt 注入与证据截断这两项已实现，以代码为准）。

## 7. 外部依赖

| 依赖 | 用途 |
|---|---|
| **GLM LLM API**（`main/.env` 的 `GLM_BASE_URL` / `GLM_API_KEY` / `GLM_MODEL_NAME`） | Generator / Reviewer / Narrator / 全局综合 / 文献筛选与总结；OpenAI 兼容接口，重试与 thinking 控制见第 4 节 |
| **上游管线本地产物** | BioTheme（Thememiner / 注释 / final_mapping / theme_gene_pairs）+ GenePrioritizer（gene_rank / PPI 边表 / stage2_final_ranking） |
| **文献 API（可选，`--no_literature` 关闭）** | Europe PMC REST / PubMed E-utilities（`--ncbi_api_key` 提限速）/ OpenAlex / Crossref，需外网可达；逐基因检索 + 跨源去重，失败自动降级 |
| **DEG 差异表**（可选） | 表达方向扩展 + 本地方向一致性审计 |
| **Python 库** | `requests`（agent 本体）；runner 另用 `python-dotenv` |
| **R（可选）** | `plot_network_simple.R` 网络可视化：dplyr + ggplot2 + jsonlite（PPTX 另用 officer），读 `03_final/directed_network.tsv` + `evidence_graph.json` + `network_summary.json` + `stage2_final_ranking.csv`，节点填充色 = 基因的 top-confidence 主题，基因标签补 ZS11 symbol 与染色体，输出 PNG + PPTX |

**运行前置**：`<output_name>` 下需已有 BioTheme_Agent 与 GenePrioritizer_Agent 的结果
（先运行 `run_BioTheme_Agent.py` + `run_GenePrioritizer_Agent.py`）。

## 8. 关键约定速查

- **方向边的唯一合法来源**是注释线索（`independent=true`）+ 表达符号一致性；PPI/共主题只提供无向关联，
  **永远不是方向证据**；文献（EV-LIT-*）同**只支撑无向边/rationale**，不给方向供证据；
  RANK_BOOST 边也是 `undirected`/S0，只影响中心性、不携带调控含义——Narrator/全局综合中只能作为
  拓扑脚手架（`rank_guidance` 边类）提及，不得据其归因机制；
- **文本 ⊆ 网络**：机制文本中的每个方向性断言必须对应网络里的一条边（硬校验，超纲即反馈重写，
  3 轮后该模块无叙述但网络保留）；
- **S 级只数内部证据源**，与外部数据库无关，全程可回查 `00_evidence/evidence_graph.json`；
- **PPI 均为计算预测**，任何输出不得表述为实验验证（Generator R3 / Reviewer R3 双重约束）；
- **Planteome 为空的数据集**表型/抗病关联一律为假设性表述（"may contribute to"），由 Reviewer R1 保证；
- **确定性**：默认关闭 thinking、temperature=0；批内排序、去重、冲突裁决、模块编号全部有显式决胜键；
  但 LLM 输出本身不缓存，重跑会重新调用。
- **`--dry_run`** 是完整的阶段 0 演练：落盘 `batches/` 并打印批计划，0 次 LLM 调用。

## 9. 与旧版（`mechanism_generator_auditor.py`）的差异

实现文件已改名 `mechanism_generator_rank_aware.py`，旧文件与
`mechanism_generator_auditor_explained.md` 说明文档已删除。主要变化：

| 项 | 旧版（auditor） | 现版（rank_aware） |
|---|---|---|
| 排名利用 | 只用排名选 top-N 基因 | `rank_info` 加载 + Generator prompt 注入 `rra_rank`/"Rank priority" 约束 + rank-aware 证据截断（名次决胜 + top-5 配额）+ `_ensure_top_rank_centrality`（RANK_BOOST 边保证 top-3 锚点度数递减） + Narrator `rank_guidance` 边类隔离 |
| 分析范围 | 三选一（gene_ids / input_genes / top_n） | **四选一**（新增 `--top_families`） |
| LLM 重试 | 4 次指数退避 | **8 次**；429 专项退避 `30+attempt×20+jitter` |
| LLM 供应商适配 | GLM 禁 thinking | GLM/deepseek/kimi 分支适配；kimi 强制 temperature≥0.6；`--thinking` 开启时 budget 65536 |
| 证据 ID 命名 | `EV-<gene>-<TAG>` / `EV-PPI-<a>-<b>` | `EV-G-<gene>-<FIELD>`（FUNC/GO/FAM/DOM/SUB/KEGG/PLT/FLAGS/EXPR）/ `EV-PPI-<a>|<b>` |
| regulator flag 检测 | Function+Family+Domains+GO | **Function 排除**（Family+Domains+GO+Subcellular），保证与 Generator 证据面不相交 |
| Reviewer validator | 边集合一致即可 | 新增 `upgraded_direction_rejected`（升级边强制降回）、空 edges 抛错重试 |
| Generator 输出 | edges + draft_passage | 另存 `rejected_edges`（被 validator 剔除的违规边，可追溯） |
| 可视化 | 无 | `plot_network_simple.R`（ggplot2，节点色 = top-conf 主题）+ `run_test.sh` 测试驱动 |
| 文献扩展 | 无 | 逐基因 Europe PMC / PubMed / OpenAlex / Crossref 四源检索 + LLM 筛选/总结 → `EV-LIT-<gene>` 证据（只支撑无向边/rationale；缓存 `00_literature/` 跨运行复用；`--no-literature` 关闭） |

旧参数 `--evidence_top_k` 保留但被忽略（Deprecation）；旧产物目录结构（00_evidence → 04_global）不变。
