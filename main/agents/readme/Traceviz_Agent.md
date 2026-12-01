# Traceviz_Agent — 基因溯源可解释网络可视化

> 源码位置：`main/agents/Traceviz_Agent/`：
> `build_trace_network.py`（CLI 主入口）、`data_loading.py`（阶段 1）、`graph_builder.py`（阶段 2）、
> `llm_explain.py`（阶段 3，**当前启用**）、`provenance.py`（**方案 A：LLM 决策可审计标注层**）、
> `html_renderer.py`（阶段 4）、`templates/trace_network.html.j2`（前端模板）、
> `vendor/echarts.min.js`（ECharts 5.5.1 离线缓存）、`tests/test_provenance.py`、
> `tools/audit_sanity_check.py`
> 入口脚本：`run_Traceviz_Agent.py`

## 1. 整体职责

**整条管线的末端汇总/可视化 agent**：从一次 pipeline 运行的产物构建**单个自包含离线 HTML** 的
基因溯源网络（Gene Provenance Network）——以 `gene_rank.json` 的排名基因为起点，把 final_score 的
3 个分量、主题（theme）、GO/KEGG 条目组、GeneProfiler 证据与 LLM 解释组织成可交互的 ECharts 网络，
`file://` 直接打开、无任何外链。

设计目标：全部数据内嵌（切换 Top-N 在客户端完成）、确定性径向布局（无力导向抖动）、可访问性配色
（浅色主题、CVD 校验 + 每类别独立形状的次级编码——早期版本的 Light/Dark 双主题切换已从模板移除，
现为单一 light 主题）、构建期自检（`verify_bundle`）、**LLM 决策可审计**（方案 A）。

> **关键代码现状**：LLM 解释阶段（`llm_explain.run_llm_stage`）**当前已启用**——`build_trace_network.main()`
> 在未传 `--no-llm` 时正常调用并发起 LLM 请求；`--no-llm` 时跳过且 `meta.llm_genes` 置 0、
> `meta.llm_used=false`（不动缓存）。

### 方案 A：LLM 决策可审计标注层（`provenance.py`）

这是当前版本新增的**可靠性设计**：整条管线里 theme 聚类/命名、gene→theme 置信度等都有 LLM 参与，
Traceviz 作为末端可视化必须能把「哪些结论来自 LLM、哪些来自统计」标出来，而不是把两者混在同一个
视觉通道里。三个机制：

1. **provenance 类别**：每个 node / edge 标注信息来源类别
   `llm`（LLM judgement）/ `hybrid`（LLM scope + statistics）/ `statistical`（Statistical）/
   `derived`（Derived / config）；
2. **gene_theme 边的统计交叉验证**（`evaluate_support`）：对每条 LLM 断言的 gene→theme 边，
   检查该基因是否真的出现在该主题**条目（term）的基因列表**中，给出四级支撑
   `corroborated`（命中显著条目）/ `weak`（仅命中非显著条目）/ `unsupported`（零命中）/
   `unknown`（条目未落在索引里，非阴性证据）；零命中且置信度 ≥ `FLAG_CONFIDENCE(0.70)` 者标 **flagged**；
3. **LLM 依赖度**（`llm_dependency`）：`final_score` 中来自 LLM 判定的比例
   `dep = Σ wᵢ·sᵢ·taintᵢ / Σ wᵢ·sᵢ`，其中 `COMPONENT_TAINT = {gene_relevance: 0.5,
   theme_evidence: 1.0, ppi_support: 0.0}`（theme_evidence 的 confidence 由 LLM 给出 → 1.0；
   gene_relevance 的比对对象含 LLM 撰写成分 → 取保守 0.5；ppi_support 与 LLM 无关 → 0.0）。

> **`unsupported` ≠ 错误**：零命中只表示「该主张缺少本管线内的独立证据」，可能来自 LLM 的真实先验
> 知识（富集分析覆盖不到），也可能是幻觉——`provenance.py` 只做标注、不做裁决，交人工判断。

## 2. 输入与调用方式

### 2.1 入口脚本机制（`run_Traceviz_Agent.py`）

- 按路径 `importlib` 加载 `build_trace_network.py`（先**把 agent 目录插入 `sys.path`**，因其内部以平级
  模块名 `from data_loading import ...` 导入同目录模块），注册进 `sys.modules` 后 exec；
- 替换 `sys.argv` 后同进程调用 `ag.main()`；运行期包装 `sys.stdout`，按阶段标记行
  （`加载完成` / `图构建` / `LLM: 新生成` 或 `跳过 LLM 阶段`）打印
  `[timing] Traceviz_Agent/<段名> <秒>`（段名 `0_load_dataset` / `1_build_graph` /
  `2_llm_explain` / `3_checks_render`）；
- CLI 参数：`--output_name`（默认 `out/new`，**需已含 BioTheme/GenePrioritizer 结果**）、
  `--top`（默认 20，HTML 默认 Top-N 基因数，可选 10/20/50/-1 全部）、`--no_llm`、
  `--llm_genes`（默认 20）、`--refresh_echarts` / `--skip_checks` / `--open`；
- 完成后打印 `trace_network.html` 路径与大小。

### 2.2 上游输入（`data_loading._DIRS`：新布局优先、旧编号/扁平旧名自动回退）

| 上游 agent（步骤） | 产物文件 | Traceviz 用途 |
|---|---|---|
| BioTheme/1_Enrich | `gokegg/go_{nonsig,highlighted,sig}_terms.json`、`rescue_filter/go_sig_merged.json`、`gokegg/kegg_{sig,nonsig}_terms.json` | 建 GO/KEGG 条目统计索引（p 值/term_size/genes）→ 聚合节点明细 + 每基因最显著条目 |
| BioTheme/2_Themebuild | `Thememiner.json`（**GO 条目聚合计数的唯一权威**）、`01_term_table.csv`、`03_module_themes.csv` | 主题节点/GO 聚合/KEGG 锚定、term 归属与 rescued 标记、主题中英名与 rationale |
| BioTheme/3_Gene_annotate | `GeneProfiler.json`（Function/Family/Domains/Subcellular/GO/KEGG） | 基因节点证据悬浮窗 + LLM 基因提示词输入 |
| BioTheme/4_Evidence_map | `final_mapping.json`、`theme_gene_pairs.json` | gene↔theme 溯源对（→ gene_theme 边与置信度）、主题成员基因表 |
| GenePrioritizer/1_Gene_PPI | `all_themes/all_themes_ppi_edges.json`（**可选**，缺失返回空） | 每基因 Top-8 伙伴 → PPI_support 悬浮窗（缺失时网络仍构建） |
| GenePrioritizer/2_Gene_evidence | `gene_rank.json`（ranking[]/fusion_weights/theme_weights）、`deterministic/theme_scores.json` | **网络骨架起点**：排名基因 + 三分量 + 主题权重 |

路径解析由 `data_loading.resolve(ds, key, filename)` 统一处理（`_DIRS` 每键给一组候选目录，
「最新优先、旧名回退」，`--dataset` 即数据集根目录）。

注意：Traceviz **不消费 Mechanism_Agent 的输出**——二者是并列的下游兄弟 agent，共同消费
BioTheme/GenePrioritizer 的结果；Mechanism 走 RRA 排名表，Traceviz 走确定性两因子打分的 `gene_rank.json`。

## 3. 分析步骤详解

主流程顺序：`load_dataset` → `build_graph` →（`run_llm_stage`，`--no-llm` 可跳过）→ `verify_bundle` 自检 →
`ensure_echarts` → `render_html` → 写 `build_meta.json`。

### 阶段 1：数据加载与清洗（`data_loading.py::load_dataset`）

- **清洗工具**：`to_float`（confidence 多为字符串）、`to_bool`、多值按 `|` 切分（再 strip，兼容
  带不带空格两种写法）、KEGG 列额外按 `;` 切分、term_table 的 genes 列按 `/` 切分；全程 pathlib
  （数据集路径可能含空格）。
- **条目统计索引（两级）**：展示用优先级索引——GO 优先级 `go_sig_merged`（rescue 合并版）→
  `go_nonsig` → `go_highlighted`；KEGG：`kegg_sig` → `kegg_nonsig`（先读到者胜）。
  另有**全集并集索引 `go_stats_all` / `kegg_stats_all`**（`load_term_stats_all`，方案 A 支撑度判定
  的直接数据源）：同一 term 在多个文件出现时 genes 取**并集**、p_adjusted/p_value 取**最小**、
  rescued 取**或**；`go_sig_merged` 独有（不在 go_sig 中）的条目回退判 rescued。term_index 必须用
  并集版——用优先级版会发生"后读文件覆盖基因列表"导致**假 unsupported**。
- **每基因最显著条目**：基因为该条目 `genes` 列表成员；显著性 = `(p_adjusted, p_value)` 最小。
- **PPI 伙伴**：边双向展开成邻接表；同一伙伴跨主题多次 → 按 partner 去重保留最大 score + 最多 6 个
  theme_id；每基因按 score 降序取 **Top-8**。
- **主题四路 join**：`Thememiner.json` × `theme_scores.json`（semantic_similarity/theme_weight 等）×
  `03_module_themes.csv`（label_en/label_zh/coherent/rationale）× `theme_gene_pairs.json`
  （theme_confidence/成员基因）。
- **主题 id 显示级重命名**：所有 join 完成后单遍执行 `M(\d+) → T\1`（M01→T01），覆盖全部结构。

**输出**（data dict，16 键）：`ranking, genes_by_id, profiler, themes, mapping, go_stats, kegg_stats,
go_stats_all, kegg_stats_all, term_table, ppi_partners, gene_best_terms, counts{...}` 及元数据键
`dataset_path / params / fusion_weights / score_version / theme_weights`。注意其中**不含**
`gene_alias_map`（见下）。

### 阶段 2：溯源网络构建（`graph_builder.py::build_graph`）

**7 类节点类别**（`CATEGORIES`，索引即前端分类号）：0 Gene、1 Relevance、2 Theme evidence、
3 PPI support、4 Theme、5 GO terms、6 KEGG terms；所有节点统一尺寸（`NODE_SIZE=22`）。

节点与边构造：

1. 排名基因节点 + 每基因 3 个**打分分量节点**（`comp:<gene>:relevance|evidence|ppi`）+
   `score_component` 边（value = 融合权重，读自 `gene_rank.json` 的 `params.fusion_weights`；
   三键各有缺省回退 `gene_relevance→0.4 / theme_evidence→0.4 / ppi_support→0.2`，仅作展示——
   当前两因子打分实际写入 gene_relevance/theme_evidence 各 0.50）；
2. 分量节点与主题间的量化贡献（`confidence × theme_weight`，标注 is_max）；
3. PPI 信息（best_theme/core_score/weighted_degree/Top-8 伙伴）；
4. 每基因每主题一条 **`gene_theme` 边**：`comp:<g>:evidence → theme:<t>`，value = confidence；
5. 主题节点 + **GO 聚合节点**（条目列表严格来自 Thememiner.json 的 term_ids——GO-only 权威，
   统计字段从 go_stats/term_table 双源回填）+ **`theme_terms` 边**；
6. KEGG 聚合节点：**锚定条目**（Thememiner kegg_pathways，anchor=True）+ **富集衍生条目**
   （主题成员基因 ∩ 条目 genes ≥1，anchor=False）；排序 `(not anchor, -n_gene_in_theme, p_value)`。

**方案 A 的注入点（同一遍构建内完成）**：

- 每个 node/edge 带 `prov`（类别见 `NODE_PROV_BY_CATEGORY` / `EDGE_PROV_BY_TYPE`）；**节点**中
  gene/comp:evidence/comp:ppi/theme/go/kegg 六类另带 `payload.prov_note`（comp:relevance 没有；
  **边**只有 `prov` 短字段，gene_theme 边的 payload 是 `support`）；
- **每条 `gene_theme` 边**（`comp:<g>:evidence → theme:<t>`）额外做 `prov.evaluate_support`：
  写 `sup`（支撑等级，短字段给前端）、`flag`（1 = 高置信零支撑）、`payload.support`（含
  `sig_hits`/`weak_hits`/`n_sig`/`n_weak`/`n_checked`），并给边加置信度线宽编码
  （`lineStyle.width = 1.0 + 3.0×confidence`，常态下也生效）；
- **每个基因节点**额外写 `payload.llm_dependency` 与顶层短字段 `dep`（供前端视觉编码：基因节点边框宽度
  编码 LLM 依赖度）；
- **每个主题节点**额外写 `payload.audit`（`audit_theme` 结果）与顶层 `flag`（1 = 该主题有统计根基告警）；
- 构建期收集 `audit_records`（edges / genes / themes），最后 `_summarize_audit` 压成 `graph["audit"]`。

**规模基线**（拟南芥数据集实测）：约 750 节点 = 180 基因 + 540 分量 + 10 主题 + 10 GO 聚合 +
10 KEGG 聚合；965 边 = 540 score_component + 405 gene_theme + 20 theme_terms。
LLM 依赖度通常偏高（theme_evidence 权重占半且 taint=1.0，mean ≈ 0.7 量级）——这正是审计模式
要显式暴露的信息。

### 阶段 3：LLM 解释（`llm_explain.py::run_llm_stage`，**当前启用**）

- **配置**：`main/.env` 的 `GLM_BASE_URL/GLM_API_KEY/GLM_MODEL_NAME`（真实环境变量可覆盖；
  `GLM_MODEL_NAME` 缺省回落 `glm-5.3`）；OpenAI 兼容接口、`temperature=0.3`、`max_tokens=8192`、
  `response_format=json_object`、4 次指数退避重试（单次超时 180s）；端点自动探测三家族——
  GLM（glm*/bigmodel/z.ai）附加 `thinking={"type":"disabled"}`（`GLM_THINKING` 可切
  disabled/enabled/max，enabled/max 时 budget_tokens=65536、max_tokens=98304、Kimi 温度 1.0、
  DeepSeek 态 max_tokens=16384），Kimi（k3*/kimi/moonshot）按推理开关仅接受
  temperature 0.6/1.0，DeepSeek 的 thinking 为顶层参数。缺 key 时打印提示并跳过（返回 `None`，
  不报错；提示行在每次调用时重复打印，非一次性）。
- **缓存**：`Traceviz_Agent/llm_cache.json`（`CACHE_VERSION = 2`，v2 起为英文提示词/输出，
  与 v1 中文缓存不兼容），key = sha256(版本+模型+类别+输入)；version/model 不匹配整体作废，
  **失败不写缓存**。重跑只增量补算。
- **主题解释**（全部主题）：输入主题 GO 条目前 24 条 + KEGG 锚定条目名 + 中英主题名，让 LLM 解释
  "这些 term 为何聚成一个主题、生物学上意味着什么"，输出英文 ≤120 词 + ≤5 个核心 term id。
- **基因解释**（按 `final_score` 排名前 `--llm_genes` 个，默认 20）：输入 rank/final_score/三分量明细/
  注释，让 LLM 解释"什么驱动该基因的排名"，输出 ≤120 词 + `main_driver`（三分量之一，非法值回退
  为加权贡献 argmax）。**注意**：基因解释的 system prompt 硬编码权重文案 "weight 0.4 / 0.4 / 0.2"，
  与实际 fusion_weights 无关——当前两因子打分实为 0.50/0.50 时，提示词告知模型的权重与真实权重
  不一致（已知瑕疵，解读 main_driver 时留意）。
- **幻觉过滤**：`core_terms` 用该主题已知 term_ids 集合过滤；失败回退——悬浮窗仍展示全部确定性信息。
- **统计行**：`[traceviz] LLM: 新生成 N · 缓存命中 M · 失败 K`（同计数也写入 `meta.llm_stats` 并
  落盘 build_meta.json）；`--no-llm` 时改印 `--no-llm：跳过 LLM 阶段` 并把 `meta.llm_genes` 置 0。

### 阶段 3.5：构建期自检（`verify_bundle`）

**①–⑪ 结构一致性检查**（任一失败 → 返回 `ok=False`，但不中断构建）：

① 基因节点数 == ranking 数；② 分量节点 == 3×基因；③ 主题节点 == Thememiner 主题数；
④ gene_theme 边数 == final_mapping 对数；⑤ 每主题 GO 聚合 count == Thememiner term_ids 数；
⑥ GO term 行统计完整（`p_adjusted`/`n_gene`/`rescued` 均非空）；⑦ KEGG 聚合节点非空；
⑧ KEGG 锚定条目数 == Thememiner kegg_pathways；⑨ confidence 已转数值（抽查首个基因节点的 `top_conf_theme_confidence` 字段，非全面检查）；
⑩ 各类节点 payload 必需字段非空；⑪ 无残留 `M\d+` 形式主题 id（M→T 重命名已生效）。

**⑫–⑯ 方案 A 审计自检**（`_verify_provenance`，定义在 `build_trace_network.py`，只打印
`[OK]/[WARN]`，**不影响 ①–⑪ 的 `ok` 语义**）：

| 编号 | 检查 | 告警阈值 |
|---|---|---|
| ⑫ | 每个 node/edge 都有 `prov` 字段（覆盖完整） | 任一缺失即 WARN |
| ⑬ | `gene_theme` 支撑度分布（corroborated/weak/unsupported/unknown + 无支撑率） | 无支撑率 > `UNSUPPORTED_WARN_RATIO(0.30)`；另 ⑬b：`unknown` 占比 > 10% 提示 term 索引未覆盖主题条目 |
| ⑭ | 高置信（≥`FLAG_CONFIDENCE(0.70)`）但零富集命中的 gene→theme 断言逐条列出（前 15 条） | 存在即 WARN |
| ⑮ | 主题统计根基告警（`rescue-heavy` / `no-significant-term` / `confidence-similarity-gap` / `incoherent-but-confident` / `terms-missing-from-enrichment`） | 任一主题有 flag 即 WARN |
| ⑯ | **全部排名基因**的 LLM 依赖度统计（mean/median/p90 + 依赖度降序前 30 基因中
>`DEPENDENCY_WARN(0.60)` 的基因数——与前端 Top-N 概念无关） | 仅报告 |

> ⑭ 的 flagged 边也会写入 `build_meta.json` 的 `audit.flagged_edges`（最多 200 条，按 confidence
> 降序），**不开浏览器即可 diff**。
> `tools/audit_sanity_check.py` 则是**运行前置预检**（Phase 0）：校验 ranking 基因名能否在富集条目
> 的 genes 列表命中（ID 体系一致是 unsupported 判定有意义的前提），输出 raw/norm 两档命中率——
> norm ≥90% 可进 Phase 1；70–90% 是别名映射问题（需在 `provenance.normalize_gene` 补别名表；
> 注意 `graph_builder` 的 `gene_alias_map` 挂载点已预留但 `data_loading` 从不生成该键，别名能力
> 当前处于**休眠**状态，需自行接线）；<70% 不要继续（此时 unsupported 只反映 ID 体系不一致，而非
> LLM 质量）。该预检只硬编码识别**新布局**数据集路径，旧布局需手动改脚本内常量。


### 阶段 4：HTML 渲染（`html_renderer.py` + Jinja2 模板）

- **`ensure_echarts`**：优先用 `vendor/echarts.min.js` 缓存（>100KB 校验）；否则按 3-CDN 链下载
  ECharts 5.5.1（jsdelivr → unpkg → npmmirror）；三链全失败且本地有旧缓存时打印 `[warn]` 回退用
  旧缓存（无大小校验）；任何情况下**不产出引用 CDN 的 HTML**。
- **`render_html`**：Jinja2 渲染模板，注入数据 JSON / ECharts 源码 / DEFAULT_TOP 等（另注入
  DATASET_NAME 等 7 个 Jinja 变量，模板当前未使用，属死参数；前端审计模式初始态硬编码
  `AUDIT_MODE=false`，注入的 `AUDIT_DEFAULT` 不生效）；JSON 转义 `< > &` 与 U+2028/2029、
  并检查 echarts.min.js 自身是否含 `</script`（命中即 raise）防 `</script>` 逃逸。

**模板前端要点**：

- **布局算法**：`layout:'none'` + 前端确定性极坐标径向布局——R1 基因内圈、R2 分量第二环、
  R3 主题第三环、R4 GO/KEGG 最外环；起始角 -π/2；Top-N/Single 切换客户端重算坐标（无需重建）；
- **视觉编码**：7 类节点一一对应 7 种形状（circle/diamond/triangle/pin/roundRect/rect/arrow，
  图例同形）；7 色板已过 CVD 校验（浅色主题）；边统一 1.5px 灰色直线加箭头（基因→打分→主题→GO/KEGG
  单向）；emphasis 聚焦邻接、标签防重叠、roam 缩放平移；
- **交互**：Genes 下拉 Top 10/20/50/All/**Single gene**（含三级基因查找策略：大小写不敏感精确 →
  唯一前缀 → 唯一子串，兼容 isoform 后缀）；Data table 按钮；点击节点 → 悬浮窗按类别渲染
  （基因 Score composition 表、Theme contributions 表 ★max 项、Top partners 表、GO/KEGG 明细折叠表、
  主题原始 rationale、LLM interpretation 节）；跨节点跳转；
- 原始 PPI 边（数千条）**不进图**，每基因 Top-8 伙伴只放 PPI_support 悬浮窗。

**审计模式（方案 A，前端 `AUDIT_MODE`）**：

- **`Audit mode` 开关**（`#auditToggle`）：开启后**颜色让位给信息来源**（`color = PROV_COLORS[n.prov]`），
  而**形状仍编码节点类别**（每类别符号不变），图例同步切换为信息源图例——即颜色/形状双通道不冲突；
  同时基因节点**边框宽度**编码 LLM 依赖度（`0.5 + 3.5×dep`）、带统计根基告警的主题节点加橙色粗边框、
  gene_theme 边按支撑等级着色（`SUPPORT_STYLE[unsupported/weak/corroborated/unknown]`，flagged 边
  加粗至 ≥3px 且不透明）、**其余边按 provenance 着色并压暗**（opacity 0.35，让位给 gene_theme）；
- **常态编码**（不开审计模式也生效的只有一项）：gene_theme 边**线宽**编码 confidence
  （`1.0 + 3.0×confidence`，由 graph_builder 写入）；基因边框宽度与主题告警标记均为审计模式专属；
- **`Audit report` 按钮**（`#auditReportBtn`）：弹出三 Tab 报告——
  ① **Flagged assertions**（高置信零富集命中的 gene→theme 断言，可点击跳转到对应基因）、
  ② **Theme grounding**（各主题条目数/显著数/rescued 比例/semantic_similarity/confidence/coherent/flags）、
  ③ **Gene LLM-dependency**（按依赖度降序的完整排名）；
- **provenance 徽章**：每个悬浮窗顶部显示该节点的信息来源类别（`provBadge`，含 `prov_note` 说明）；
- HTML 里通过 `<script type="application/json" id="tv-prov">` 注入 `PROV_META`
  （实含 `taint / flag_confidence / sig_alpha / unsupported_warn_ratio / dependency_warn` 五键；
  `PROV_LABEL` / `PROV_COLORS` 是模板内硬编码 JS 常量，不经该注入）；`DATA` 内嵌 `graph["audit"]`；
  旧构建（无 audit 段）时 `AUDIT = null`，两个审计控件自动置灰禁用（向后兼容）。

**输出**（`<output_name>/Traceviz_Agent/`）：`trace_network.html`（数据 + ECharts 全内嵌，
典型 1~10 MB）、`llm_cache.json`（LLM 解释缓存）、`build_meta.json`（构建元信息）。

`build_meta.json` 内容：

- `graph["meta"]` 全量展开：`dataset_path` / `score_version` / `fusion_weights` / `formulas`
  （final/evidence/relevance 公式文本）/ `ppi_edges_total` / `built_at` / `counts`
  （genes/components/themes/go_aggs/kegg_aggs/nodes/edges/gene_theme_edges）/ `llm_genes` /
  `llm_stats`（new/hits/failures 计数）；
- `default_top`（`--top`）、`llm_used`（是否跑了 LLM 阶段）；
- **`audit`**（`schema_version: 1`）：`gene_theme_support`（total/corroborated/weak/unsupported/
  unknown/flagged）、`flagged_edges`（≤200 条，按 confidence 降序）、`themes`（每主题 `audit_theme` +
  `flags`）、`llm_dependency`（mean/median/p90 + top 30 基因）、`component_taint`、`thresholds`
  （`sig_alpha` / `flag_confidence`）；
- `html_bytes` / `elapsed_sec` / `generated_at`。

## 4. 数据流总览

```
run_Traceviz_Agent.py (argv 转发 + stdout 包装计时)
  └─ build_trace_network.main()
       ├─ [1] load_dataset ──读──> BioTheme / GenePrioritizer 六组产物
       ├─ [2] build_graph ──> {categories, nodes, edges, gene_themes, genes_order, audit, meta}
       │        └─ 方案 A：provenance 标注 + evaluate_support + llm_dependency + audit_theme
       ├─ [3] run_llm_stage（就地填 payload.llm）──> llm_cache.json        [--no-llm 可跳过]
       ├─ [3.5] verify_bundle ──> [OK]/[WARN]（①–⑪ 结构 + ⑫–⑯ 审计，--skip-checks 可跳）
       ├─ [4] ensure_echarts + render_html ──> trace_network.html（数据 + ECharts + PROV_META 全内嵌）
       └─ build_meta.json（含 audit 摘要）
```

## 5. 外部依赖

1. **GLM LLM API**（`main/.env` 的 `GLM_*`）——阶段 3 用（**当前启用**，`--no-llm` 可关闭）；
2. **ECharts 5.5.1 CDN**——仅首次构建时三链下载缓存到 `vendor/`（jsdelivr → unpkg → npmmirror，
   >100KB 校验），此后完全离线；**任何情况下不产出引用 CDN 的 HTML**；
3. **上游管线本地产物**——BioTheme + GenePrioritizer 六组文件（PPI 可选）；
4. **Python 库**：`requests`、`jinja2`（agent 本体）；runner 另用 `python-dotenv`。

**运行前置**：`<output_name>` 下需已有 BioTheme_Agent 与 GenePrioritizer_Agent 的结果
（先运行 `run_BioTheme_Agent.py` + `run_GenePrioritizer_Agent.py`）。

## 6. 运行方式

```bash
# 默认：out/new，LLM 解释前 20 基因
python run_Traceviz_Agent.py

# 纯确定性构建（0 LLM 调用）
python run_Traceviz_Agent.py --no_llm

# 更大默认 Top-N + 更多基因解释
python run_Traceviz_Agent.py --top 50 --llm_genes 50

# 直接调用 agent CLI（等价）
python main/agents/Traceviz_Agent/build_trace_network.py --dataset out/new --top 20
```

pipeline 里是 `traceviz` 阶段：`--top` 由 pipeline 的 `--top_n` 转发，`--no_llm` 由 pipeline 的
`--no_llm` 转发。

## 7. 备注（值得注意的实现细节）

- **`unsupported` 是标注而非裁决**：`provenance.py` 只回答"该主张在本管线内有/无独立统计支撑"，
  不做对错判断；`unknown` 表示索引缺失（非阴性证据），⑬b 会单独提示；
- `COMPONENT_TAINT` 的 `gene_relevance = 0.5` 是**保守中间值**（比对对象含 LLM 撰写成分），
  该值会写进 `build_meta.json` 并在前端面板展示，可按需自行折算；
- 主题 id 重命名 `M(\d+) → T\1` 在**所有 join 完成后单遍执行**，覆盖全部结构（前端显示 T01，
  上游文件仍是 M01）；
- 自检 `verify_bundle` 返回 `ok` 但**不中断构建**（问题只打印），⑫–⑯ 的告警同样不影响 `ok`；
- `tests/test_provenance.py` 覆盖 `provenance.py` 的关键函数（该模块不 import
  `graph_builder`/`data_loading`，可独立单测）；
- **已知前后端脱节**：Data table 的 "Evidence category" 列读取 `pl.evidence_category`，但
  `_gene_payload` 从不写该字段 → 该列恒显示 "—"；
- runner 会设置 `KMP_DUPLICATE_LIB_OK=TRUE`（numpy/torch OpenMP 冲突防护）并把
  stdout/stderr 重设为 UTF-8。