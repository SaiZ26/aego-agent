# GO/KEGG 富集分析说明（go_enrich 模块）

本目录实现了一套**本地复刻 g:Profiler gost/profile** 的 GO/KEGG 富集分析流水线，同时保留在线
g:Profiler REST API 的调用入口。本文详细讲述分析全过程及每一步对应的数学公式，并与代码实现
（函数/行号）一一对应，便于溯源与维护。

---

## 目录

1. [模块总览](#1-模块总览)
2. [总体流程](#2-总体流程)
3. [数据准备：宽表展开与基因集构造](#3-数据准备宽表展开与基因集构造)
4. [GO 专属步骤：真实路径规则与本体处理](#4-go-专属步骤真实路径规则与本体处理)
5. [核心统计检验：累积超几何检验](#5-核心统计检验累积超几何检验)
6. [多重检验校正：Bonferroni / BH-FDR / g:SCS](#6-多重检验校正bonferroni--bh-fdr--gscs)
7. [两阶段驱动术语过滤（highlight，仅 GO）](#7-两阶段驱动术语过滤highlight仅-go)
8. [KEGG 流程与通路名解析](#8-kegg-流程与通路名解析)
9. [输出列说明](#9-输出列说明)
10. [缓存机制](#10-缓存机制)
11. [在线路线：g:Profiler API](#11-在线路线g-profiler-api)
12. [调用示例](#12-调用示例)
13. [参考文献](#13-参考文献)

---

## 1. 模块总览

| 文件 | 职责 |
|---|---|
| [enrich_core.py](enrich_core.py) | 核心算法库：真实路径规则、累积超几何检验、三种多重校正（fdr/bonferroni/g_SCS）、富集主流程 `enrich`、两阶段驱动术语过滤 `GODriverTermFilter` |
| [local_go_enrich.py](local_go_enrich.py) | 本地 GO 富集薄封装：加载 GO 注释与 GO DAG、输入 ID 映射、namespace 过滤、调用 `enrich`、附加 go_name/namespace/highlighted 列 |
| [local_kegg_enrich.py](local_kegg_enrich.py) | 本地 KEGG 富集薄封装：KEGG 通路无本体层级，不做真实路径传播、不做 highlight，直接调用 `enrich` |
| [gokegg_adapter.py](gokegg_adapter.py) | 双 schema 感知的适配器：把 `species/gokegg` 下的宽表（gene_id, GO, KEGG...）展开为富集所需的 2 列长表 `[go_id, gene_id]` / `[pathway_id, gene_id]` |
| [gproflier.py](gproflier.py) | 在线路线：POST `https://biit.cs.ut.ee/gprofiler/api/gost/profile/`，参数模拟本地默认值 |
| [gprofiler_species_inputs.json](gprofiler_species_inputs.json) | 物种 taxid → g:Profiler organism 代码（如 3702 → athaliana）及样本基因/可用性验证记录 |
| [kegg_names.py](kegg_names.py) | KEGG 通路 id → 人类可读名称解析（rest.kegg.jp），带 JSON 持久缓存与礼貌限速 |
| [cache/](cache/) | 各类中间结果缓存（见[第 10 节](#10-缓存机制)） |

---

## 2. 总体流程

```
                    ┌────────────────────────────────────────────────┐
                    │  species/gokegg 宽表 (gene_id, GO, KEGG, ...)  │
                    └───────────────────────┬────────────────────────┘
                                            │ gokegg_adapter 展开（宽表→长表）
                     ┌──────────────────────┴──────────────────────┐
                     ▼                                            ▼
          [go_id, gene_id] 长表                        [pathway_id, gene_id] 长表
                     │                                            │
                     ▼                                            ▼
        local_go_enrichment()                        local_kegg_enrichment()
        1. 输入 ID 映射（多列映射表→主键）             1. query = 输入 ∩ 背景
        2. 加载 GO DAG（go-basic.obo）                2. pathway → 基因集（无本体，不传播）
        3. 真实路径规则传播（is_a + part_of）                     │
        4. namespace 过滤（BP/MF/CC）                            │
        5. alt_id 补全                                            │
                     │                                            │
                     └──────────────────┬─────────────────────────┘
                                        ▼
                          enrich_core.enrich()  ← 核心统计
                          A. 逐 term 累积超几何检验 P(X≥k)
                          B. 多重校正（fdr / bonferroni / g_SCS）
                          C. 显著性过滤 + 稳定排序
                                        │
                     ┌────────────────────┴──────────────────────┐
                     ▼ （仅 GO）                                  ▼
        GODriverTermFilter 两阶段过滤                  KEGG 结果 DataFrame
        （连通分量 + 贪婪搜索 → highlighted）
                     │
                     ▼
              GO 结果 DataFrame
```

GO 与 KEGG 共用同一套核心统计（`enrich_core.enrich`），区别仅在于：GO 有本体（DAG）层级，
需要真实路径规则传播与驱动术语过滤；KEGG 通路是扁平集合，两步都省略。

---

## 3. 数据准备：宽表展开与基因集构造

### 3.1 宽表 → 长表（gokegg_adapter.py）

富集算法的输入契约是 **2 列长表**（每行一条"term–基因"注释对）。`gokegg_adapter` 自动探测
两种宽表 schema 并展开（[gokegg_adapter.py:36-87](gokegg_adapter.py#L36-L87)）：

| schema | GO 列 / 分隔符 | KEGG 列 / 分隔符 |
|---|---|---|
| 聚合/NCBI 宽表 | `go_terms` / `;` | `kegg_pathway` / `;` |
| 分参考基因组宽表 | `GO` / `,`（字段带引号，自动 strip） | `KEGG_Pathway` / `,` |

展开逻辑：对每行，把 GO/KEGG 字段按分隔符 split、去空白、丢弃空串，与 `gene_id` 做
笛卡尔展开：

```
(gene_id="G1", go_terms="GO:0001; GO:0002")
    →  [(GO:0001, G1), (GO:0002, G1)]
```

多文件合并版 `to_*_csv_multi` 把「分基因组 + NCBI 兜底」两份长表 `concat` 成一张，
供混合命名空间（部分基因走分基因组注释、部分走 NCBI）的富集使用；产物按
`max(源文件 mtime)` 判断缓存新鲜度（[gokegg_adapter.py:130-159](gokegg_adapter.py#L130-L159)）。

### 3.2 背景基因集与查询基因集

本流水线等价于 g:Profiler 的 `domain_scope="annotated"`（只用有注释的基因做背景）：

- **背景基因集 B**：注释长表中出现的全部去重 `gene_id`，
  $$N = |B|$$ 即背景基因总数。
- **查询基因集 Q**：输入基因列表映射到背景口径后的交集，
  $$K = |Q| = |\,\text{input} \cap B\,|$$。

KEGG 侧同理（[local_kegg_enrich.py:66-68](local_kegg_enrich.py#L66-L68)）。

### 3.3 输入 ID 映射（仅 GO，local_go_enrich.py:170-203）

- **无映射表**（`gene_id_csv=None`）：`mapped = input ∩ 注释表基因集`。
- **单列映射表**（无表头基因 ID 列表）：同样取交集，同时以该列表为已知基因全集。
- **多列映射表**：第一列为主键，构造 `任意列 ID → 主键` 的字典后再映射：

$$\text{mapped} = \{\,\mathrm{id\_to\_primary}[g] \;:\; g \in \text{input},\; g \in \mathrm{id\_to\_primary}\,\}$$

---

## 4. GO 专属步骤：真实路径规则与本体处理

### 4.1 GO DAG 加载与关系过滤

从 `go_graph/go-basic.obo` 构建（或直接加载 pickle 缓存 `go_graph.pkl`）networkx DiGraph，
边方向 **child → parent**，边属性 `rel_type` 标注关系类型。仅保留两种关系参与传播
（[local_go_enrich.py:51](local_go_enrich.py#L51)、[145-156](local_go_enrich.py#L145-L156)）：

$$\text{PropagateRels} = \{\text{is\_a},\ \text{part\_of}\}$$

`regulates`/`positively_regulates`/`negatively_regulates` 家族**不传播**（GO 标准语义：
调节关系不隐含注释继承）。

### 4.2 真实路径规则（True Path Rule）

GO 的核心语义：**基因注释到某 term，即隐式注释到其所有祖先 term**。
设 $D(t)$ 为直接注释到 term $t$ 的基因集，$\mathrm{Desc}(t)$ 为 $t$ 在本体中（沿 is_a/part_of）
的所有后代，则传播后每个 term 的基因集为（[enrich_core.py:31-68](enrich_core.py#L31-L68)）：

$$G(t) \;=\; D(t)\;\cup\!\!\bigcup_{t'\,\in\,\mathrm{Desc}(t)}\!\! D(t')$$

等价的逐基因表述：基因 $g$ 注释到 $t'$ ⟹ 对所有 $t \in \mathrm{Anc}(t')$ 都有 $g \in G(t)$。

实现为带 memo 缓存的迭代 DFS 求祖先集（`ancestors_of`），复杂度对每个不同 term 只算一次。
参数 `apply_true_path=False` 可关闭传播（此时 $G(t)=D(t)$）。

> 传播的作用：让上层 term（如 "signal transduction"）汇集所有后代注释基因，
> 使低层级注释也能在上层生物学过程中被检验；这也是 term_size 的统计口径。

### 4.3 namespace 过滤与 alt_id 补全

- **namespace 过滤**（[local_go_enrich.py:329-336](local_go_enrich.py#L329-L336)）：
  `sources` 参数取值 `GO:BP / GO:MF / GO:CC`，映射到本体 namespace
  `biological_process / molecular_function / cellular_component`，只保留命中 namespace
  的 term（namespace 缺失的 term 保留作兜底）。
- **alt_id 补全**（[local_go_enrich.py:86-142](local_go_enrich.py#L86-L142)）：
  注释文件里可能残留已被合并/弃用的旧 GO id（alt_id）。解析 obo 的 `alt_id:` 行构造
  `alt_id → {namespace, name}` 映射，使这些 id 的 source 仍能正确归类到 BP/MF/CC，
  而不是落到 "GO" 兜底桶。

---

## 5. 核心统计检验：累积超几何检验

### 5.1 问题设定

对每个 term $t$，检验："查询基因集 $Q$ 落在 $t$ 中的基因数，是否显著多于随机期望？"
这是一个 2×2 列联表问题（等价于单侧 Fisher 精确检验）：

|  | 在 term $t$ 内 | 在 term $t$ 外 | 合计 |
|---|---|---|---|
| **查询集 Q** | $k$ | $K-k$ | $K$ |
| **非查询** | $n-k$ | $N-n-K+k$ | $N-K$ |
| **合计** | $n$ | $N-n$ | $N$ |

其中（[enrich_core.py:71-102](enrich_core.py#L71-L102)）：

- $N = \|\text{background}\|$：背景基因总数；
- $K = \|\text{query}\|$：映射到背景后的查询基因数；
- $n = \|G(t)\|$：term $t$ 的基因数（GO 含真实路径传播，KEGG 为直接注释）；
- $k = \|Q \cap G(t)\|$：交集大小。**$k=0$ 的 term 直接跳过不输出。**

### 5.2 概率模型

把 $Q$ 视为从背景 $N$ 个基因中**无放回随机抽取**的 $K$ 个，则落在 term 内的基因数
$X$ 服从超几何分布：

$$P(X = i) \;=\; \frac{\binom{n}{i}\binom{N-n}{K-i}}{\binom{N}{K}},\qquad i = 0,1,\dots,\min(K,n)$$

富集检验取**上尾（过度表达）**累积概率：

$$p \;=\; P(X \ge k) \;=\; \sum_{i=k}^{\min(K,n)} \frac{\binom{n}{i}\binom{N-n}{K-i}}{\binom{N}{K}}$$

代码实现（[enrich_core.py:90](enrich_core.py#L90)）：

```python
p_value = hypergeom.sf(k - 1, N, n, K)
```

对应 `scipy.stats.hypergeom` 的参数约定 `sf(x, M, n, N_draws)`：
$M=N$（背景总体）、$n=\|G(t)\|$（总体中的"成功"类）、$N_{draws}=K$（抽样数），
`sf(k-1) = P(X > k-1) = P(X ≥ k)`。
（超几何分布对称，把 query 当"成功类"、term 当抽样，$P(X\ge k)$ 数值相同。）

### 5.3 期望值与富集倍数

$$E[X] = \frac{K\,n}{N}, \qquad\quad \text{enrichment\_ratio} = \frac{k}{E[X]} = \frac{k\,N}{K\,n}$$

- $E[X]$：随机情况下查询集落在该 term 的期望基因数；
- `enrichment_ratio`（富集倍数/Fold Enrichment）：> 1 表示过度表达，代码保留 4 位小数，
  $E[X]=0$ 时记为 `inf`（[enrich_core.py:91-92](enrich_core.py#L91-L92)）。

---

## 6. 多重检验校正：Bonferroni / BH-FDR / g:SCS

同一查询要对成百上千个 term 并行检验，必须校正多重性。统一入口
`correct_pvalues`（[enrich_core.py:192-253](enrich_core.py#L192-L253)），
`method ∈ {fdr, bonferroni, g_SCS}`。设共检验 $m$ 个 term（即有交集的 term 数）。

### 6.1 Bonferroni（最保守，控制 FWER）

控制 family-wise error rate（至少一个假阳性的概率）：

$$p^{\,adj}_i = \min\!\big(1,\; m \cdot p_i\big)$$

显著判定：$p^{adj}_i < \tau$（默认 $\tau = 0.05$）。

### 6.2 BH-FDR（默认方法，Benjamini–Hochberg step-up）

控制错误发现率（FDR，显著结果中假阳性的期望比例）。把原始 p 值升序排列
$p_{(1)} \le p_{(2)} \le \dots \le p_{(m)}$，step-up 调整式为：

$$p^{adj}_{(i)} = \min_{j \,\ge\, i}\Big\{\min\big(1,\; \tfrac{m}{j}\, p_{(j)}\big)\Big\}$$

即从最大秩向最小秩取累积最小值，保证单调性。实现直接调用
`statsmodels.stats.multitest.multipletests(method="fdr_bh")`。显著判定：$p^{adj}_i < \tau$。

### 6.3 g:SCS —— 解析法（g:Profiler 专用校正的本地近似）

g:SCS 是 g:Profiler 针对富集分析特性设计的校正：它不控制 FDR 也不控制严格 FWER，
而是控制**"大小为 K 的随机基因查询至多产生 ~5% 假阳性结果集"**，对富集场景（term 间
基因高度重叠、检验统计相关）比 Bonferroni 灵敏、比 BH 更贴合"随机查询"的零假设。

本实现的解析近似（[enrich_core.py:108-144](enrich_core.py#L108-L144)）：

**第 1 步**：对给定显著性水平 $\alpha$ 与每个 term 大小 $n$，定义"随机查询在该 term 上
显著"的概率 $p_{sig}$。先找最小显著交集数：

$$k_{\min}(n, \alpha) = \min\big\{k :\ P(X \ge k) \le \alpha\big\}$$

再取：

$$p_{sig}(n, \alpha) = P\big(X \ge k_{\min}(n, \alpha)\big) \;\;\big(\le \alpha\big)$$

**第 2 步**：在"各 term 独立"的近似下，随机查询**没有任何 term 显著**的概率为：

$$P_{\text{no\_sig}}(\alpha) \;=\; \prod_{t=1}^{m}\Big(1 - p_{sig}\big(n_t,\, \alpha\big)\Big)$$

**第 3 步**：二分搜索 $\alpha \in (0,1)$（精度 $10^{-6}$），解：

$$P_{\text{no\_sig}}(\alpha^{*}) \approx 0.95 \quad\Longleftrightarrow\quad \alpha^{*} = \alpha_{scs}$$

- 若 $P_{\text{no\_sig}} > 0.95$：$\alpha$ 太严 → 向上放宽（`low = mid`）；
- 否则太松 → 收紧（`high = mid`）。

**显著判定：$p_i < \alpha_{scs}$**（对随机查询，产生任意显著结果的概率 ≈ 5%）。

### 6.4 g:SCS —— 经验法（模拟，更贴近真实相关性）

解析法的独立性假设在 term 基因高度重叠时偏严。经验法直接模拟零分布
（[enrich_core.py:147-189](enrich_core.py#L147-L189)）：

1. 重复 $B$ 次（默认 `num_simulations=2000`，`np.random.default_rng(seed)` 保证可复现）：
   从背景 $N$ 个基因中**无放回**随机抽 $K$ 个作为"随机查询"；
2. 每次模拟对全部 term 计算 $P(X_t \ge k_t)$（$k_t = 0$ 的 term 记 1），取最小值：

$$\text{minp}^{(b)} = \min_{t}\; P\big(X_t \ge k^{(b)}_t\big),\qquad b = 1,\dots,B$$

3. 取该 min-p 经验分布的 **5% 分位数**作为阈值：

$$\alpha_{scs} = \mathrm{Quantile}_{0.05}\big(\{\text{minp}^{(1)},\dots,\text{minp}^{(B)}\}\big)$$

直观含义：若真实查询与随机查询无异，其"最小 p 值"只有 5% 的机会小于 $\alpha_{scs}$。
单次模拟内对所有 term 做了向量化（布尔掩码统计交集），经验法结果按
$(N, K, \text{term 结构}, B, \text{seed})$ 哈希缓存。

### 6.5 g:SCS 的 p_adjusted 桥接公式

g:SCS 本质给出的是一个**阈值** $\alpha_{scs}$ 而非逐 term 校正 p 值。为了让下游按统一的
"p_adjusted < threshold" 逻辑消费，代码做了线性缩放桥接
（[enrich_core.py:244-249](enrich_core.py#L244-L249)）：

$$p^{adj}_i = \mathrm{clip}\!\left(\frac{p_i}{\alpha_{scs}} \cdot \tau,\; 0,\; 1\right)$$

于是 $p^{adj}_i < \tau \iff p_i < \alpha_{scs}$（边界点 $p_i = \alpha_{scs}$ 测度为零，可忽略），
且 $\alpha_{scs}$ 原值写入 `df.attrs["scs_alpha"]` 供溯源。

### 6.6 三种方法对比

| 方法 | 控制目标 | 公式核心 | 特点 |
|---|---|---|---|
| Bonferroni | FWER | $m \cdot p$ | 最严，term 数多时几乎无显著结果 |
| BH-FDR（默认） | FDR | $\frac{m}{j}p_{(j)}$ step-up | 灵敏，显著结果中假阳性比例可控 |
| g:SCS | 随机查询假阳性结果集 ≈ 5% | $\prod_t(1-p_{sig}) = 0.95$ 或 min-p 分布 5% 分位 | 与 g:Profiler 官方在线结果直接可比 |

---

## 7. 两阶段驱动术语过滤（highlight，仅 GO）

富集结果中，本体相邻 term（父子/近邻）共享大量基因，常整片显著，冗余度高。
本模块复刻 g:Profiler 2023 的 highlight 算法，识别每个冗余簇中"真正驱动信号"的
**非冗余驱动术语（driver terms）**（[enrich_core.py:344-454](enrich_core.py#L344-L454)）。
GO 结果中的 `highlighted=True` 即 driver term。

### 阶段 1：连通分量构建

把**显著 term 集**按本体父子关系（is_a + part_of）连无向边
（仅当父/子也在显著集内），用 networkx 求连通分量：

$$\text{components} = \mathrm{ConnectedComponents}\big(V = \text{sig terms},\; E = \{(t, t') : t' \in \text{Par}(t) \cup \text{Ch}(t)\}\cap V^2\big)$$

每个分量 ≈ 一片冗余的本体邻域，独立进入阶段 2。

### 阶段 2：分量内贪婪搜索

对每个分量，按校正后 p 值升序（平局按 term id，保证可复现）逐个考察。
设 $S$ 为已接受 driver 的基因并集（"已解释基因"），对候选 term $t$ **重算排除冗余后的
p 值**——把它尚未被解释的部分当作新检验：

$$N' = |B \setminus S|,\quad K' = |Q \setminus S|,\quad n' = |G(t) \setminus S|,\quad k' = |(Q \setminus S) \cap (G(t) \setminus S)|$$

$$p'(t) = P\big(X \ge k'\big) = \mathrm{hypergeom.sf}\big(k'-1,\; N',\; n',\; K'\big)$$

判定规则（[enrich_core.py:416-434](enrich_core.py#L416-L434)）：

- $p'(t) \le \alpha$（默认 0.05，取 `pval_threshold`）**或** $t$ 是该分量首个候选
  → 标记为 **driver**，并 $S \;\cup=\; G(t)$（其基因记为已解释）；
- 无论是否为 driver，考察完即排除 $t$ 自身、以及其在分量内的**全部后代与祖先**
  $$\text{excluded} \;\cup=\; \{t\} \cup \big(\mathrm{Desc}(t) \cap \text{comp}\big) \cup \big(\mathrm{Anc}(t) \cap \text{comp}\big)$$
  （后代与祖先共享同一信号，留下只会产出冗余行；`excluded` 中的 term 不再进入考察。）

**直觉**：p 值最小的 term 先"认领"自己的基因；后续 term 只有在排除这些基因后仍独立显著，
才配得上 driver 身份——即它携带了前序 term 解释不了的独立信号。

> 注意：`local_go_enrichment` 传入阶段 2 排序用的 `term_pvalues` 是 **p_adjusted** 列，
> 判定阈值 α 是用户 `pval_threshold`（[local_go_enrich.py:368-384](local_go_enrich.py#L368-L384)）。

---

## 8. KEGG 流程与通路名解析

### 8.1 富集流程

KEGG 通路是**扁平集合，无本体层级**，因此相对 GO 有两处省略
（[local_kegg_enrich.py](local_kegg_enrich.py)）：

1. **不做真实路径规则传播**：$\text{term\_to\_genes}(p) = \{\text{直接注释到通路 } p \text{ 的基因}\}$；
2. **不做 highlight/驱动术语过滤**（无父子图，连通分量恒为单点）。

其余与 GO 完全一致：同一个 `enrich()` —— 逐通路累积超几何检验 $P(X \ge k)$ →
多重校正（fdr / bonferroni / g_SCS，g_SCS 的 $\alpha_{scs}$ 按通路结构独立计算）→
显著性过滤 → 按 (p_adjusted, pathway_id) 稳定排序。

### 8.2 通路名解析（kegg_names.py）

富集结果中的通路 id（如 `ko03010`）需解析为人类可读名称。机制
（[kegg_names.py](kegg_names.py)）：

- `GET https://rest.kegg.jp/get/ko03010+ko03013+...`，纯文本响应按 `///` 分隔 entry，
  `ENTRY` 行第二 token 为 id，首个 `NAME` 行为名称；
- 每请求 ≤ 10 个 id，请求间 sleep 1s（KEGG 建议 < 3 req/s 的礼貌限速），
  失败指数退避重试（1s/2s/4s，最多 3 次）；
- 持久 JSON 缓存 `species/gokegg/cache/kegg_pathway_names.json`（物种无关全局共享），
  原子写回（tempfile + `os.replace`）；只对缓存未命中的 id 发请求；
- 任何网络/解析异常都被吞掉，拿不到名字的 id 由调用方回退为 id 本身，
  绝不打断富集流水线。

---

## 9. 输出列说明

### GO（`local_go_enrichment` 返回）

| 列 | 含义 |
|---|---|
| `go_id` | GO term id（如 GO:0006915） |
| `go_name` | term 名称（obo；alt_id 由映射补全） |
| `namespace` | biological_process / molecular_function / cellular_component |
| `p_value` | 原始累积超几何 p 值 $P(X \ge k)$ |
| `p_adjusted` | 校正 p 值；g_SCS 时为桥接缩放值，原始阈值在 `df.attrs["scs_alpha"]` |
| `term_size` | $n = \|G(t)\|$（含真实路径传播） |
| `query_size` | $K$ |
| `intersection_size` | $k$ |
| `enrichment_ratio` | $kN/(Kn)$，保留 4 位小数 |
| `highlighted` | 是否驱动术语（第 7 节两阶段过滤的 driver） |
| `intersections` | 交集基因 id，逗号拼接、排序 |
| `significant` | 显著性布尔（方法相关判定，见第 6 节） |

### KEGG（`local_kegg_enrichment` 返回）

`pathway_id, p_value, p_adjusted, term_size, query_size, intersection_size,
enrichment_ratio, intersections, significant`（同上口径，无 go_name/namespace/highlighted）。

排序契约：两套输出均按 `(p_adjusted, term_id)` 升序、`mergesort` 稳定排序，
p 值打平时以 id 裁决，保证跨进程可复现（[enrich_core.py:334-338](enrich_core.py#L334-L338)）。

---

## 10. 缓存机制

`cache/` 目录下（键均含源文件 mtime / 参数指纹，源变更自动失效）：

| 文件 | 内容 | 生产者 |
|---|---|---|
| `tp_<md5>.pkl` | 真实路径传播结果 `term → genes`（键 = 注释文件路径+mtime+父子图结构） | `_propagate_with_cache` |
| `alt_id_map.pkl` | GO alt_id → {namespace, name}（按 obo mtime 失效） | `_build_alt_id_map` |
| `<md5>.pkl`（无前缀） | g_SCS 的 $\alpha_{scs}$（键 = N, K, term 结构, 方法, 模拟数, seed） | `enrich` 的 scs_alpha_cache |
| `go_ic_<sha256>.pkl` | GO term 信息量（IC，供语义相似度等下游模块复用） | 下游模块 |
| `../species/gokegg/cache/kegg_pathway_names.json` | KEGG 通路 id → 名称全局缓存 | `kegg_names` |
| `../species/gokegg/cache/<key>_gene_go_from_gokegg.csv` / `<key>_kegg_from_gokegg.csv` | 宽表展开长表缓存（mtime 新鲜度） | `gokegg_adapter` |

---

## 11. 在线路线：g:Profiler API

[gproflier.py](gproflier.py) 直接调用官方服务，参数与本地默认保持一致，便于两条路线
结果互验：

```python
get_go_enrichment(gene, specie, pval=0.05, highlight=True, all_results=False)
# POST https://biit.cs.ut.ee/gprofiler/api/gost/profile/
```

关键 payload 字段：

| 字段 | 值 | 与本地的对应 |
|---|---|---|
| `sources` | `["GO:BP","GO:MF","GO:CC"]` | `sources` 参数（namespace 过滤） |
| `user_threshold` | `pval` | `pval_threshold` |
| `significance_threshold_method` | `"fdr"` | `significance_threshold_method`（在线另有 `"g_SCS"` 可选） |
| `domain_scope` | `"annotated"` | 背景 = 有注释基因（第 3.2 节） |
| `numeric_ns` | `"ENTREZGENE_ACC"` | 数字基因 id 按 Entrez 处理 |
| `highlight` | bool | 驱动术语标注（第 7 节） |
| `no_iea` | `False` | 保留电子注释（IEA） |

物种 → g:Profiler organism 代码的映射及可用性验证记录见
[gprofiler_species_inputs.json](gprofiler_species_inputs.json)（如 3702 → `athaliana`）。

---

## 12. 调用示例

```python
from go_enrich.local_go_enrich import local_go_enrichment
from go_enrich.local_kegg_enrich import local_kegg_enrichment

# —— GO 富集（g:SCS 经验法校正 + 驱动术语标注）——
go_df = local_go_enrichment(
    gene_list=gene_list,                        # 输入基因 id 列表
    gene_go_csv=".../4565_gene_go_from_gokegg.csv",  # [go_id, gene_id] 长表（gokegg_adapter 产物）
    sources=["GO:BP", "GO:MF", "GO:CC"],        # namespace 过滤
    pval_threshold=0.05,
    significance_threshold_method="g_SCS",      # fdr / bonferroni / g_SCS
    gscs_method="empirical",                    # analytical / empirical
    gscs_num_simulations=2000, gscs_seed=0,
    highlight=True,                             # 两阶段驱动术语过滤
    all_results=False,                          # False: 只返回显著行
)

# —— KEGG 富集（BH-FDR 默认）——
kegg_df = local_kegg_enrichment(
    gene_list=gene_list,
    kegg_pathway_csv=".../4565_kegg_from_gokegg.csv",  # [pathway_id, gene_id] 长表
    pval_threshold=0.05,
    significance_threshold_method="fdr",
)
```

直接脚本自测：`python local_go_enrich.py 4565`（从背景抽样 100 基因跑小麦 GO 富集）。

---

## 13. 参考文献

- Kolberg, L., Raudvere, U., Kuzmin, I., Vilo, J., Peterson, H. (2023).
  *g:Profiler—interoperable web service for functional enrichment analysis and
  gene identifier mapping* (Nucleic Acids Research, Web Server Issue)。
  g:SCS 校正与 highlight（驱动术语）算法的出处。
- Benjamini, Y., Hochberg, Y. (1995). *Controlling the False Discovery Rate:
  Practical and Powerful Approach to Multiple Testing*. JRSS-B.
- GO Consortium — True Path Rule 与 OBO 本体格式（`is_a` / `part_of` / `regulates` 语义）。
- KEGG REST API（`https://rest.kegg.jp/get/`）通路条目解析。
- SciPy `stats.hypergeom`（`sf` 即 survival function = 上尾累积概率）。
