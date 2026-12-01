# Rescue 流程设计方案 v4

> **适用范围:** 仅 GO。KEGG 侧不做 rescue,理由与合并方式见 §10。
> **三阶段结构:** 语义聚类界定关联域 → 条件超几何提供判据 → 贪心增量消除冗余
> **相对 v3 的变更:** 取消 p_adj 资格带;判定完全交给条件超几何。

---

## 0. 为什么取消资格带在统计上是更好的选择

v3 用 `p_adj ∈ [0.05, 0.25]` 预筛候选。取消它不是放松标准,而是**修正了筛选所用的轴**。

边缘检验与条件检验衡量的不是同一件事:

| | 比较对象 | 参照 |
|---|---|---|
| **边缘** (`p_adj`) | `\|hits(c)\| / \|A(c)\|` | `\|G\| / \|U\|` |
| **条件** (轴 A) | `\|R(c)\| / \|A'(c)\|` | `\|G'\| / \|U'\|` |

两者**不是单调相关**的:

- 一个条目若 DE 命中大量落在 `E`(已被显著条目解释的区域)内,边缘 p 会偏好它,条件 p 会拒绝它 —— 这正是"近义重述"。
- 一个条目若总命中数平平、但命中几乎全部落在残差空间,边缘 p 可能很难看,条件 p 却很强 —— **这正是本流程要找的"新机制侧面"**。

因此按 `p_adj` 预筛,有可能把条件检验专门设计来捕捉的那一类候选提前丢弃。取消资格带后,唯一的判据是"扣掉已解释部分后还剩不剩信号",逻辑上更干净,且**不再有需要向审稿人辩护的经验常数**。

**代价与对冲:**

| 代价 | 对冲手段 |
|---|---|
| 候选池膨胀,相似度矩阵 O(n²) | §2.1 的无损前置压缩(从检验本身推导,非额外门控) |
| 多重检验负担上升,置换截断被迫收紧 | 无损压缩已大幅缩小池子;剩余损失在敏感性分析中量化 |
| 失去"差一点就显著"的语义保证 | §5 强制汇报 `marginal_p_adjusted` 及其分布,并做 post-hoc 标注(仅注解,不参与判定) |

---

## 1. 流程总览

```
输入: sig_terms, nosig_terms, ontology(OBO), gene→GO 注释, DEG 列表 G, 宇宙 U
  │
  ├─ 前置:E₀ = ⋃ hits(s), s ∈ sig_terms            [全局,跨 namespace]
  │        无损压缩: 保留 |hits(c) \ E₀| ≥ min_residual 的候选
  │
  ├─ 阶段 1  关联域界定                            [每个 namespace 独立]
  │    1.1  按 namespace 分区 (BP / MF / CC)
  │    1.2  池内 Wang 相似度矩阵 (sig ∪ nosig)
  │    1.3  complete-linkage 聚类 + 标签置换标定切高
  │    1.4  输出 AnchorSet(c) = c 所在簇中的显著条目
  │         AnchorSet 为空 → 出局 (no_related_significant_term)
  │
  ├─ 阶段 2  条件超几何                            [全局残差空间]
  │    2.1  残差空间 U' = U\E, G' = G\E, A'(c) = A(c)\E, R(c) = hits(c)\E
  │    2.2  p_cond = hypergeom.sf(|R|-1, |U'|, |A'(c)|, |G'|)
  │    2.3  门控: |R| ≥ min_residual, redundancy ≤ ρ_max, p_cond ≤ p_a_cut
  │
  ├─ 阶段 3  贪心增量选择                          [全局,跨 namespace 单循环]
  │         每轮 argmax → 接受 → E |= hits(best) → 重算所有候选
  │
  └─ 输出   rescued_terms + term_evidence + candidate_statistics + summary
```

**作用域约定(实现时最易出错的一点):**

- **聚类是 namespace 局部的**(Wang 相似度跨 namespace 无定义)
- **`E` 和残差空间是全局的**(一个基因被 MF 显著条目解释过,对 BP 候选同样不是新信息)
- **贪心循环是全局的单循环**,不是三个 namespace 各跑一遍(否则 BP 接受的条目消耗的基因不会反映到 MF 候选上)

---

## 2. 前置:无损压缩

### 2.1 从检验本身推导的必要条件

阶段 2 的硬门控是 `|R(c)| = |hits(c) \ E| ≥ min_residual`。

由于贪心过程中 **`E` 单调不减**,`R(c)` 单调不增,因此:

```
若 |hits(c) \ E₀| < min_residual   (E₀ = 初始已解释集)
则 ∀ 后续轮次, |hits(c) \ E| < min_residual
```

**这类候选在任何轮次都不可能通过,提前剔除对输出零影响。**

```python
E0 = set().union(*(hits(s) for s in sig_terms))
pool_candidates = [
    c for c in nosig_terms
    if len(hits(c) - E0) >= min_residual
]
```

三点说明:

1. **这不是资格带。** 它是阶段 2 门控的必要条件,不引入任何新标准,不需要向审稿人辩护。文档措辞应为"提前求解注定失败的候选",而非"预过滤"。
2. **它自动清理无效条目。** ID 非法、无注释、注释宇宙外的条目 `hits(c) = ∅`,被同一条规则清掉,无需单独的有效性检查——这正是"让无效 term 在条件超几何这一步过滤"的落实。
3. **压缩幅度很大。** 典型 GO 注释下多数条目的 DE 命中数为 0–2,该规则通常把候选池从 10³–10⁴ 量级压到 10²–10³ 量级,使 O(n²) 相似度矩阵重新可行。

> 必须在 `candidate_statistics` 中为被压缩掉的条目记录 `rejection_reasons = ["residual_below_minimum_at_entry"]`,保持审计完整。**不要静默丢弃**——审稿人会问候选池是怎么来的。

### 2.2 规模守卫

压缩后若单个 namespace 池仍 > `max_pool_size`(默认 4000),记录 `warning = "pool_size_exceeds_guard"` 并按 `|hits(c) \ E₀|` 降序截断,同时在 summary 中汇报截断位置。距离矩阵用 `float32` + `scipy.spatial.distance.squareform` 压缩存储。

---

## 3. 阶段 1:关联域界定

### 3.1 namespace 分区

```python
NAMESPACES = ("biological_process", "molecular_function", "cellular_component")
```

> **实现警告:** OBO 解析出的 namespace 是全称,不是 `"BP"/"MF"/"CC"` 缩写。v2 代码中 `_GO_NAMESPACE_ORDER = ("BP","MF","CC")` 与 `GOOntology.from_obo` 的输出不匹配,会导致**每个候选被静默标记为不支持的 namespace 并返回空结果**。务必统一命名并加断言。

每个 namespace 内:`pool = sig_ids ∪ candidate_ids`(均取 canonical ID,去重)。若该 namespace 无显著条目 → 跳过,候选记 `no_significant_term_in_namespace`。

### 3.2 Wang 相似度矩阵

```python
sim = wang_matrix(pool_ids, ontology)     # 对称,对角为 1
```

- 复用 `GOOntology.semantic_values` 的 S 值缓存,每个条目只算一次
- 单对相似度 = 祖先集合交集上的加权求和,成本 ~ O(|ancestors|)
- 只计算上三角,`float32` 存储

### 3.3 切高标定(标签置换)

**必须替换 `max_linkage_height / 2`。** 该规则是相对阈值:随机输入下永远切得出含显著条目的簇,流程在结构上不可能返回空;且切高取决于树状图中最离群的一次合并,加入一个无关条目就会改变所有候选的命运。

```python
def calibrate_cut_height(pool_ids, sim, sig_ids, term_sizes,
                         M=200, seed=0, alpha=0.10):
    """聚类只做一次;置换的是「哪些条目是显著的」这个标签。"""
    Z = linkage(squareform(1.0 - sim, checks=False), method="complete")
    n_sig = len(sig_ids)
    strata = decile_strata(term_sizes)        # 按注释度 |A(t)| 分层

    best = {"height": 0.0, "excess": 0.0, "observed": 0, "expected": None}
    for h in candidate_heights(Z):
        labels = fcluster(Z, t=h, criterion="distance")
        observed = n_candidates_sharing_cluster(labels, sig_ids)

        rng = random.Random(seed)
        randoms = [
            n_candidates_sharing_cluster(
                labels, stratified_sample(pool_ids, n_sig, strata, rng)
            )
            for _ in range(M)
        ]
        expected = mean(randoms)

        if expected > alpha * len(pool_ids):   # 切得太粗,失去区分度
            continue
        excess = observed - expected
        if excess > best["excess"]:
            best = {"height": h, "excess": excess,
                    "observed": observed, "expected": expected,
                    "null_sd": stdev(randoms)}
    return best      # excess 处处 ≤ 0 → height = 0.0 → 该 namespace 返回空
```

四个要点:

1. **聚类只算一次**,置换只重排标签 —— M=200 的开销可忽略。
2. **分层必须按注释度 `|A(t)|`,不要按 `|hits(t)|`。** 按注释度分层控制的是"大条目靠近根、天然聚在一起"的本体位置偏倚;按命中数分层会把生物学信号本身吸收进零分布,导致过度校正。
3. **`alpha` 守卫防止退化解。** 没有它,切高会趋向把整个池子合成一个巨簇(此时 observed 最大),excess 也可能最大。
4. **`excess` 处处非正 → 切高为 0,该 namespace 不产出任何候选。** 这就是流程"能够返回空结果"的来源,也是它区别于 v2 的关键。

### 3.4 输出

```python
AnchorSet(c)     = {s ∈ sig_ids : cluster(s) == cluster(c)}
nearest_anchor(c)= argmax_{s ∈ AnchorSet(c)} sim(c, s)
max_similarity(c)= max_{s ∈ AnchorSet(c)} sim(c, s)
```

`AnchorSet(c) = ∅` → 出局,`rejection_reasons += ["no_related_significant_term"]`。

**`AnchorSet` 是阶段 1 的唯一产出,它界定作用域而不作判定。** 一个仅仅是显著条目近义重述的候选会顺利通过本阶段(它确实相关),然后在阶段 2 因残差为空而出局 —— 循环论证由此消解。

---

## 4. 阶段 2:条件超几何(唯一判据)

### 4.1 已解释基因与残差空间

```python
E = ⋃ hits(s)  for s in sig_terms  ∪  已接受的候选     # 全局,跨 namespace

U_res = U      - E        # 注释宇宙
G_res = G      - E        # 差异基因列表
A_res = A(c)   - E        # 候选的全部注释基因
R     = hits(c) - E       # 候选的残差命中
```

> **实现上最容易踩的坑:宇宙、DEG 列表、注释三者必须同时扣除 `E`。**只从 DEG 列表扣、宇宙不动,会人为压低期望比例,使所有候选都变显著。这是实现条件富集检验最常见的错误。

### 4.2 检验

```python
p_cond = hypergeom.sf(len(R) - 1, len(U_res), len(A_res), len(G_res))
```

### 4.3 门控

| 门控 | 默认 | 语义 |
|---|---|---|
| `len(R) ≥ min_residual` | **3** | 绝对量,不随条目大小放宽 |
| `redundancy(c) = len(hits(c) & E) / len(hits(c)) ≤ ρ_max` | **0.75** | 冗余上限 |
| `p_cond ≤ p_a_cut` | **置换标定**(§6) | 不写死 0.05 |

**关于 `ρ_max = 0.75`:** 目标是找**相关**条目,相关条目天然与显著条目共享较多基因,0.5 会误杀"相关且部分互补"的条目。硬约束交给绝对量 `|R| ≥ 3`。若产出仍显冗余,再收到 0.5。

**祖先/后代不自动淘汰。** 一个大父节点若带来大量显著条目未覆盖的基因,说明该分支的响应比显著条目刻画的更广,这是有价值的信息。仅在 `|R(c)| < 5` 时作为典型近义重述丢弃。

---

## 5. 阶段 3:贪心增量选择

```python
E = set().union(*(hits(s) for s in sig_terms))
scoped = [c for c in all_namespaces_scoped_candidates]   # 阶段 1 产出,全局合并
accepted, round_idx = [], 0
stopping_reason = None

while True:
    round_idx += 1

    if len(G - E) < min_residual_deg or shrink_ratio(U, E) > max_universe_shrink:
        stopping_reason = "residual_exhausted"
        break

    scored = []
    for c in scoped:
        R = hits(c) - E
        if len(R) < min_residual:                        continue
        if len(hits(c) & E) / len(hits(c)) > rho_max:    continue
        p_a = cond_hypergeom(c, E)          # 每轮重算:E 变了
        if p_a > p_a_cut:                                continue
        scored.append((score(c, R), c, p_a, len(R)))

    if not scored:
        stopping_reason = "no_candidate_passes"
        break

    _, best, p_a, n_res = max(scored)
    accepted.append({
        "term": best, "cond_p": p_a, "n_residual": n_res,
        "accepted_round": round_idx,
        "residual_universe_size": len(U - E),
    })
    E |= hits(best)                         # 消耗残差
    scoped.remove(best)
```

**评分函数**(避免总是挑最大的条目):

```python
score(c, R) = weighted_size(R) / log(max(len(A_res(c)), e))

weighted_size(R) = Σ_{g ∈ R} |sign(log2FC_g) × (-log10 p_g)|   # 若有 DE 强度
                 = len(R)                                      # 否则
```

> 你当前只有显著基因的 `log2FC` / `p` 值,这足以支持加权评分(残差基因本来就取自 DE 列表)。这与轴 B 需要**未截断全表**是两回事,不冲突。

每轮重算保证:第 k 个被接受的条目相对前 k−1 个的并集仍有增量。**冗余不再靠事后祖先归并(v1)或完全不查(v2),而是由算法结构排除。**

---

## 6. 标定 `p_a_cut`

stepwise 之后解析 BH 已经失效 —— 每轮 argmax + 重算,p 值不服从原零分布。

```
M ≥ 200 次:
  按注释度分层,抽取与 G 等大的随机"差异基因集"
  以真实 sig_terms 的注释结构重算 E₀(保持本体结构不变)
  跑完整的阶段 1→3 流程,记录每次运行的接受条目数
选使随机输入下平均接受数 ≤ 1 的 p_a_cut  →  近似 per-run FWER 控制
```

该置换有意义,因为门控全是绝对阈值 —— 随机输入下确实可能一条都通不过。这一定阈逻辑沿用 Lander & Kruglyak (1995) 为 "suggestive" 层级设定阈值的思路(取每次全基因组扫描期望偶然出现一次的水平)。

**成本提示:** 完整流程置换比 §3.3 的标签置换贵得多。可先用 §3.3 标定出的切高固定住阶段 1,只对阶段 2–3 做置换,把成本降一个数量级;需在方法中说明这是条件于已标定切高的近似。

---

## 7. 退化条件

| 条件 | 处理 |
|---|---|
| `len(G - E) < 20` 或 `len(U - E) / len(U) < 0.30` | `stopping_reason = "residual_exhausted"`。**这是合理结论不是失败** —— 说明显著条目已把信号解释完 |
| 某 namespace 无显著条目 | 跳过,候选记 `no_significant_term_in_namespace` |
| 某 namespace 标定得 `cut_height = 0` | 该 namespace 返回空,记 `no_excess_over_random` |
| 无损压缩后池为空 | `skipped_reason = "no_candidate_with_sufficient_residual"` |
| 本体不可用 | `skipped_reason = "ontology_unavailable"` |

---

## 8. 输出 Schema

```python
{
  "pipeline_version": 6,
  "rescued_terms": [ ... ],

  "term_evidence": [{
      # 阶段 1(作用域 + 元数据)
      "namespace", "cluster", "cut_height", "cut_excess",
      "anchor_set", "nearest_anchor", "max_similarity",
      # 阶段 2
      "n_hits", "n_residual", "residual_hits", "redundancy_ratio",
      "cond_p", "conditioning_mode",
      # 阶段 3
      "score", "accepted_round", "residual_universe_size_at_accept",
      # 透明性(仅注解,不参与判定)
      "marginal_p_adjusted", "rescue_class",
  }],

  "candidate_statistics": [{
      "candidate_id", "canonical_id", "namespace",
      "n_hits", "n_residual_at_entry", "cluster",
      "passed", "rejection_reasons",
  }],

  "thresholds": {
      "min_residual", "rho_max", "p_a_cut", "p_a_cut_source",
      "cut_height_by_namespace", "max_pool_size",
  },

  "summary": {
      "input_candidate_count", "pool_candidate_count",
      "scoped_candidate_count", "rescued_count",
      "residual_universe_curve": [...],        # 每轮 |U-E|
      "marginal_q_distribution": {...},        # 见下
      "permutation_null": {...},
      "stopping_reason",
      "namespace_report": {...},
  },
  "exploratory_notice": ...,
}
```

### 8.1 取消资格带后必须补的透明性汇报

既然不再按 `p_adj` 预筛,就必须让读者看到被救回条目的边缘显著性分布:

```python
"marginal_q_distribution": {
    "quartiles": [q25, q50, q75],
    "n_below_0.25": ...,      # 传统"接近显著"区间
    "n_0.25_to_0.50": ...,
    "n_above_0.50": ...,
}

"rescue_class": "near_miss"  if marginal_q <= 0.25 else
                "distant"                              # 仅注解,不作门控
```

**这是资格带的正确替代物:不预筛,但完全透明。** 审稿人问"为什么不设上界"时,回答是"边缘显著性与条件显著性不单调相关(§0),预筛会丢失目标候选;我们改为汇报边缘 q 的完整分布,并把 `rescue_class` 作为注解交给下游判断"。若 `n_above_0.50` 很大,那是真实信号需要解释,不该被参数掩盖。

### 8.2 拒绝原因的语义分层

`candidate_statistics` 是全流程最有价值的审计结构。新框架下拒绝原因可区分四类**生物学含义完全不同**的情况:

| 原因 | 含义 |
|---|---|
| `residual_below_minimum_at_entry` | DE 命中太少,注定无法检验(含无效/无注释条目) |
| `no_related_significant_term` | 与任何显著条目无语义关联 |
| `redundant_with_explained` | 相关,但基因已被解释完(近义重述) |
| `residual_insufficient_significance` | 残差够,但富集不显著 |

合并成一个 `failed` 会浪费掉这套区分能力。

### 8.3 `EXPLORATORY_NOTICE` 改写

```
Rescued terms are non-significant terms that (i) cluster with at least one
significant term under Wang semantic similarity at a permutation-calibrated
linkage height, and (ii) remain enriched in the residual annotation space
after removing all genes already explained by significant and previously
accepted terms. Selection is greedy and incremental, so each rescued term
contributes genes beyond the union of all preceding ones. Terms are not
pre-filtered on marginal adjusted p-value; marginal q-values are reported
as annotation only. These are exploratory extensions requiring independent
validation, not standalone discoveries.
```

---

## 9. 参数总表

| 参数 | 起点 | 说明 |
|---|---|---|
| `min_residual` | 3 | 绝对量;同时用于 §2.1 无损压缩 |
| `rho_max` | 0.75 | 冗余上限(严格模式 0.5) |
| `p_a_cut` | 置换标定 | **不要写死 0.05** |
| `cut_height` | 每 namespace 标定 | **不要用 max/2** |
| `cut_calibration_M` | 200 | 标签置换,按注释度分层 |
| `cut_alpha_guard` | 0.10 | 防止退化为巨簇 |
| `max_pool_size` | 4000 | 规模守卫 |
| `min_residual_deg` | 20 | 退化条件 |
| `max_universe_shrink` | 0.70 | 退化条件 |
| `null_M` | 200 | `p_a_cut` 标定 |

---

## 10. KEGG:不做 rescue(设计决策)

**本流程仅应用于 GO。KEGG 侧只使用显著通路,不做 rescue。**

这是一项主动的设计取舍,不是尚未实现的功能缺口。方法学中应明确陈述,否则审稿人会质疑为何两侧标准不一致。

### 10.1 三条理由

**① 边际收益低。** 人类 KEGG 通路总量约 350 条,显著者通常十余条,再救回三五条,对主题构建的叙事基本无影响。GO 侧动辄数千条目、可救回数十条,才谈得上"补上一个被漏掉的机制侧面"。

**② 粒度粗,救回的条目缺乏解释力。** 一条 300+ 基因的通路(如 `Pathways in cancer`、`PI3K-Akt signaling`)被救回后,在讨论中可陈述的内容近乎为零——这类结论在几乎任何转录组研究中都成立。GO 的细粒度条目(如"硫酸软骨素生物合成")被救回才具有实质信息量。

**③ 最主要的失败模式:近义通路批量召回。** KEGG 中存在成族的近义通路——`MAPK signaling` / `ErbB signaling` / `Ras signaling` / `PI3K-Akt signaling` 名称相近且基因大量重叠。任何基于语义相似度的 rescue,只要其中一条显著,必然把其余数条一并召回。

这类产出**不是补充信息,而是把同一件事重复陈述数次**;更严重的是,它们会在下游主题构建中被当作数份独立证据加权,制造虚假的一致性错觉。不做 rescue 即可完全规避该失败模式。

> 若日后确需在 KEGG 侧做 rescue,不应照搬本流程。KEGG 的独特价值在于**通路内拓扑**(KGML 编码的基因-基因关系),而非条目间层级——应转向"残差基因在通路图上是否连通"这类判据,而不是继续在语义相似度上做文章。GO 与 KEGG 的方法学不对称是数据结构差异的必然结果,应作为设计决策明确写出。

### 10.2 合并进主题构建时的两项要求

**① 保留来源标记与分组结构,避免数量级造成隐性加权。**

GO(显著 + 救回)可能有数十至上百条,KEGG 显著通常仅十余条。扁平合并会让 GO 凭数量优势主导主题描述,而 KEGG 条目往往可读性和解释力更强(通路名直接可陈述),不应被淹没。

```python
{"source": "GO",   "namespace": "biological_process",
 "evidence": "significant" | "rescued", "tier": ..., ...}

{"source": "KEGG", "brite_class": ...,
 "evidence": "significant", ...}
```

下游必须能区分这是两套**不同粒度**的证据体系,而非同质列表。

**② 合并前对 KEGG 显著集自身做一次去重。**

近义通路冗余问题不因放弃 rescue 而消失——显著集内部同样可能同时包含 `MAPK signaling` 与 `Ras signaling`。处理方式二选一,成本都很低:

- 按基因重叠做一次贪心去重(复用 §5 的逻辑,起点 `E = ∅`,仅在显著集内部运行)
- 或仅在报告层按 BRITE class 分组展示,让下游看到"这几条同属一个 BRITE 类别"

这属于显著集自身的整理,与 rescue 无关,但对主题质量影响不小。

### 10.3 一项前置核查

若 KEGG 显著通路数异常少(如仅 2–3 条),**先排查富集分析本身的参数**,不要直接接受"KEGG 无信号"的结论。

KEGG 注释覆盖的基因数远少于 GO,背景宇宙若误设为全基因组而非 KEGG 注释基因全集,会系统性压低所有通路的显著性。核查项:背景基因集是否为 `U_KEGG`;基因 ID 映射是否完整(Entrez / Symbol 转换丢失率);物种前缀是否正确。

### 10.4 方法学可用表述

> Rescue 分析仅应用于 GO。KEGG 通路数量少(约 350 条)、粒度粗且相互间基因重叠高,语义相近的通路(如 MAPK / Ras / PI3K-Akt signaling)极易被同时召回而不提供增量信息。因此 KEGG 侧仅采用显著通路,与 GO 结果(显著 + 救回)一并用于主题构建,并保留来源标记以区分证据粒度。

---

## 11. 可选扩展(不在核心路径)

以下两项**不属于你指定的流程**,列出仅供后续扩展参考:

**轴 B(排序型检验)** —— 需要**未截断的全表** `log2FC` + p 值。你目前只有显著基因数据,此时轴 B 会与轴 A 看同一批基因,退化为同一条证据,反而会虚假抬高置信度,**不应启用**。若日后拿到全表:有表达矩阵用 CAMERA(p ≤ 0.05),仅有汇总统计用 `gseapy.prerank`(无相关性校正,收紧到 p ≤ 0.01)。

**分级(Tier)** —— 分级的意义在于区分"独立机制侧面"(两轴皆过)与"补充基因覆盖"(仅轴 A)。单轴框架下所有条目同级,分级无信息量。启用轴 B 后再引入。

当前设计下,替代分级的信息载体是 `accepted_round`(越早接受,增量越大)、`n_residual` 和 `score`,下游可据此加权。

---

## 12. 与前两版的组件对照

| 组件 | 来源 | 处置 |
|---|---|---|
| `GOOntology`(OBO 解析、Wang S 值、祖先距离) | v1 | **保留**,核心复用 |
| namespace 分区聚类 | v2 | **保留**,但修正命名不匹配(§3.1) |
| complete-linkage + `1-similarity` | v2 | **保留** |
| `candidate_statistics` 审计结构 | v1 | **保留并扩展**为四类拒绝原因 |
| `_bh_adjust` / `_percentile` / `calibrate_threshold` | v1 | 保留(Youden 逻辑可复用于切高标定) |
| `hypergeom.sf(...)` | v1 | 保留形式,`N/K/n` 改为**残差版本** |
| `GOICModel`(IC/Lin/MICA) | v1 | **移出判定**,可保留为输出元数据或整体停用 |
| `max_linkage_height / 2` | v2 | **删除** → 标签置换标定 |
| `min_candidate_coverage ≥ 0.50` | v1 | **删除**(方向相反) |
| `p_adjusted ∈ [0.05, 0.25]` | v1/v3 | **删除** → §2.1 无损压缩替代 |
| 祖先归并 / 无归并 | v1 / v2 | **删除** → 贪心增量选择 |
| `_run_*_legacy`(~900 行) | v1 | **物理删除** |

---

## 13. 实施顺序

1. **`E₀` + 无损压缩 + `candidate_statistics` 骨架** —— 先把候选池和审计打通,可立即看到压缩比是否符合预期。
2. **阶段 2 条件超几何** —— 用固定 `p_a_cut = 0.05` 跑通,确认三者同时扣除 `E` 无误(可用"E 为空时应退化为普通超几何"作单元测试)。
3. **阶段 3 贪心循环** —— 全局单循环,验证 `residual_universe_curve` 单调下降。
4. **阶段 1 聚类 + 切高标定** —— 最后接入。在此之前可用"AnchorSet = 全部同 namespace 显著条目"作占位,便于对比聚类到底筛掉了什么。
5. **`p_a_cut` 置换标定** 替换固定值。
6. **敏感性分析**:`min_residual ∈ {2,3,5}`、`rho_max ∈ {0.5,0.75,0.9}`、切高 `alpha ∈ {0.05,0.10,0.20}`,报告救回数与条目重叠率。

> 第 4 步的顺序建议不是随口说的:先跑通 2→3 再加阶段 1,你才能定量回答"语义聚类这一层到底贡献了什么" —— 这也是审稿人大概率会问的下一个问题。
