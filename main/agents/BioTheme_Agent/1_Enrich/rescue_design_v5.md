# Term Rescue 设计方案 v5(两步级联)

> **目的:** 把统计上不显著、但与显著条目相关的 GO / KEGG 条目提取出来,
> 连同其基因信息一并交给下游结构化生物学主题生成。
> **定位:** 探索性上下文扩展,不作为独立的生物学发现陈述。

---

## 0. 总览

两步级联,两条**互相独立**的证据通道:

| 步骤 | 通道 | 信息来源 | 判据 |
|---|---|---|---|
| 第一步 | 语义 | 本体结构 / 文本嵌入,**完全不看基因** | GO: Wang ≥ 0.70;KEGG: MedCPT ≥ 0.844 |
| 第二步 | 基因 | 基因列表重叠,**完全不看本体** | DAVID kappa > 0.35 |

```
显著 term (sig)        不显著 term (nosig)
      │                        │
      └────────┬───────────────┘
               │
        ┌──────▼──────┐
        │  第一步:语义 │   GO   → Wang ≥ 0.70(BP/MF/CC 统一)
        │              │   KEGG → MedCPT 余弦 ≥ 0.844(随机背景 p95)
        └──────┬──────┘
               │  仅保留通过者,并记录其锚定集 AnchorSet(c)
        ┌──────▼──────┐
        │ 第二步:kappa │   κ(c, s) > 0.35,s ∈ AnchorSet(c)
        │              │   N = 差异基因列表(与 DAVID 一致)
        └──────┬──────┘
               │
        ┌──────▼──────────────────────────────────────┐
        │ 输出(gProfiler 同构 JSON 数组,共 4 个文件)  │
        │   go_rescued_terms.json                     │
        │   kegg_rescued_terms.json                   │
        │   go_merged_terms.json    = sig + rescued   │
        │   kegg_merged_terms.json  = sig + rescued   │
        └─────────────────────────────────────────────┘
```

**级联而非并联的好处:** 第二步只在第一步的少量幸存者上计算,kappa 的计算量可以忽略;同时每个候选的拒绝原因天然分层(语义不过 / 语义过但基因不过)。

---

## 1. 输入与前置

| 项 | 说明 |
|---|---|
| `sig_terms` | `go_sig_terms.json`(645 条)、`kegg_sig_terms.json`(33 条) |
| `nosig_terms` | 同一次富集分析中 `significant == false` 的条目(**不设 p 值上界**) |
| `G` | 差异基因列表(本方案中即 kappa 的全集 N) |

记录格式为 gProfiler 风格的扁平 JSON 数组,关键字段:`native`(条目 ID)、
`source`(BP/MF/CC/KEGG)、`genes`(命中的差异基因,长度 == `intersection_size`)、
`term_size`、`p_adjusted`、`significant`。
| GO 本体 | `go-basic.obo`,记录 `data-version` |
| KEGG 通路文本 | `name. description`(见 §2.2 的构造要求) |

**唯一的前置过滤:** 候选条目命中的差异基因数 `|hits(c)| ≥ 3`。少于 3 个基因的条目,kappa 缺乏统计意义(对应 DAVID 的 Similarity Term Overlap 参数),且对下游主题生成也无信息量。

```python
# genes 字段已是命中的差异基因,无需再与 G 求交
候选池 = [c for c in nosig_terms if c["intersection_size"] >= 3]
```

---

## 2. 第一步:语义筛选

### 2.1 GO — Wang 语义相似度

```
sim_wang(c, s) ≥ 0.70     BP / MF / CC 统一阈值
```

对每个候选 `c`,与全部**同 namespace** 的显著条目计算 Wang 相似度(跨 namespace 无定义)。任一显著条目达标即通过。

```python
AnchorSet(c) = {s ∈ sig_terms : namespace(s) == namespace(c)
                                and sim_wang(c, s) >= 0.70}
```

**阈值依据。**0.70 是 clusterProfiler `simplify()` 的默认冗余阈值(`measure="Wang"`),为社区事实标准。在本数据集上的随机背景标定(3084 个参与富集检验的 GO 条目,分 namespace 抽样)显示:

| namespace | 随机中位数 | 随机 p99 | 0.70 的随机通过率 |
|---|---|---|---|
| BP | 0.091 | 0.557 | **0.31%** |
| MF | 0.141 | 0.621 | **0.56%** |
| CC | 0.287 | 0.764 | **1.93%** |

BP 与 MF 的 0.70 远严于各自的随机背景 p99,属保守选择。

> **CC 需要注意:** CC 本体浅、条目间大量共享高层祖先,随机背景整体偏高(p99 = 0.764 已超过 0.70)。因此 CC 的语义门比 BP/MF 弱,**其把关主要依靠第二步的 kappa**。这是级联设计能统一使用 0.70 的前提——若只有第一步,CC 不应纳入。

### 2.2 KEGG — MedCPT 文本嵌入余弦

```
cos(c, s) ≥ 0.844          随机背景 p95
```

**阈值依据。**KEGG 无本体层级,改用 MedCPT 对通路文本嵌入。在 162 条植物 KEGG 通路上穷举全部 13,041 个配对得到:

| 统计量 | 值 |
|---|---|
| 中位数 | 0.682 |
| p95 | **0.844** |
| p99 | 0.892 |
| 随机对 > 0.70 的比例 | **41.0%** |

MedCPT 的余弦分布是中心约 0.68 的近似正态,最小值仅 0.44——生物医学文本彼此天然相似,**裸阈值离开标定没有意义**。0.70 会放进 41% 的随机配对,故取 p95 = 0.844。

**嵌入文本构造(必须遵守):**

```python
embed_text = f"{name}. {description}"        # 无 description 时用 BRITE 末级分类
```

- **必须剥除物种后缀。**KEGG 返回 `Glycolysis / Gluconeogenesis - Arabidopsis thaliana (thale cress)`,所有通路共享该后缀,不剥除会主导嵌入、使余弦整体虚高。
- **必须拼接描述。**通路名往往仅两三个词,信息量不足。
- 阈值 0.844 **绑定于此文本构造**;若更改构造方式,须重新标定。

### 2.3 第一步输出

```python
{
  "term_id", "namespace" | "source",
  "anchor_set":      [...],        # 通过语义阈值的显著条目
  "nearest_anchor":  ...,          # 相似度最高者
  "max_similarity":  ...,
  "semantic_method": "wang" | "medcpt",
}
```

无锚定集 → 出局,`rejection_reason = "no_semantic_anchor"`。

---

## 3. 第二步:DAVID kappa 基因重叠筛选

### 3.1 方法

DAVID 的 Functional Annotation Clustering 基于"相似的注释条目应有相似的基因成员"这一假设,用 kappa 统计量度量两个条目在"哪些基因被注释、哪些未被注释"上的一致程度。kappa 是**经过随机校正的一致性比例**:取值 1 为完全一致,0 为不超过随机水平。

对候选 `c` 与显著条目 `s`,在基因全集 `N` 上建 2×2 列联表:

```
a = |hits(c) ∩ hits(s)|          两边都命中
b = |hits(c)| − a                 只在 c
c'= |hits(s)| − a                 只在 s
d = N − a − b − c'                两边都未命中

Po = (a + d) / N
Pe = [(a+b)(a+c') + (c'+d)(b+d)] / N²
κ  = (Po − Pe) / (1 − Pe)
```

### 3.2 全集 N 的选择(实现上最关键的决定)

```
N = |G| = 差异基因列表大小
```

与 DAVID 一致——DAVID 在**用户提交的基因列表**上计算 kappa,而非全基因组。若误用全基因组,`d` 会极大、`Po → 1`,kappa 的数值尺度完全不同,0.35 这个阈值将失去意义。

### 3.3 判定

```python
for c in 第一步幸存者:
    kappas = [kappa(hits(c), hits(s), N) for s in AnchorSet(c)
              if len(hits(c) & hits(s)) >= 3]
    passed = max(kappas, default=0) > 0.35
```

- 只与**该候选自己的锚定集**配对(级联语义)
- 共享基因少于 3 个的配对不计算 kappa(统计功效不足)
- 取最大值:任一锚定条目达标即通过

### 3.4 为什么用 kappa 而不是重叠率 / Jaccard

kappa 会折掉"因为条目大所以本来就该重叠"的部分。实测示例(N = 636):

```
两个 300 基因的条目,共享 150 个基因
  裸重叠率 = 0.500
  kappa    = 0.054
```

两个各占全集近一半的条目共享一半基因毫无信息量,重叠率却给出 0.5。改用重叠率或 Jaccard 会系统性地把大而宽泛的条目(如 `nucleus`、`Pathways in cancer`)判为相关——这类假阳性正是本方案要避免的。

### 3.5 阈值 0.35 的依据

DAVID 文档给出的 Similarity Threshold 默认值为 0.35,并说明"根据全基因组分布研究,kappa 从 0.3 开始才有生物学意义,低于 0.3 很可能是噪声"。本方案沿用该默认值。

---

## 4. 输出

### 4.1 四个文件

输出沿用富集分析结果文件(gProfiler 风格)的记录格式,GO 与 KEGG 各两份:

| 文件 | 内容 | 记录数 |
|---|---|---|
| `go_rescued_terms.json` | 仅 GO 救回条目(`source` ∈ BP/MF/CC) | 救回数 |
| `kegg_rescued_terms.json` | 仅 KEGG 救回通路(`source` == KEGG) | 救回数 |
| `go_merged_terms.json` | `go_sig_terms.json` + GO 救回条目 | 645 + 救回数 |
| `kegg_merged_terms.json` | `kegg_sig_terms.json` + KEGG 救回通路 | 33 + 救回数 |

四个文件均为 **JSON 数组**,元素为扁平记录对象,与输入文件完全同构。

`merged` 是交给下游主题生成的主输入;`rescued` 单独留一份便于单独审查与统计。

### 4.2 记录 schema

**基础字段保持原样,不做任何改动**,以保证读取原格式的下游代码无需修改:

| 字段 | 类型 | 救回条目的取值 |
|---|---|---|
| `description` | str | 条目描述,原样 |
| `name` | str | 条目名称,原样 |
| `native` | str | 条目 ID(`GO:0009628` / `ko00940`) |
| `parents` | list | 原样(本数据集中恒为 `[]`) |
| `term_size` | int | 条目注释基因总数 |
| `p_value` | float | 原始富集 p 值 |
| `source` | str | `BP` / `MF` / `CC` / `KEGG` |
| `intersection_size` | int | 命中差异基因数,等于 `len(genes)` |
| `significant` | bool | **保持 `false`** |
| `p_adjusted` | float | 原始校正 p 值 |
| `genes` | list | 命中的差异基因(与 `intersection_size` 一致) |

> **`significant` 必须保持 `false`。** 救回条目在统计上确实不显著,改成 `true` 会让下游按显著性过滤时误收。区分二者用新增的 `rescued` 字段。

**新增两个字段**(顶层布尔 + 嵌套证据对象):

```jsonc
{
  "rescued": true,                     // 顶层开关,便于一行过滤
  "rescue": {
    "anchor_native":        "GO:0009628",
    "anchor_name":          "response to abiotic stimulus",
    "semantic_method":      "wang",    // wang | medcpt
    "semantic_similarity":  0.8145,
    "kappa":                0.4127,
    "n_shared_with_anchor": 38,
    "n_new_genes":          12,        // 显著条目未覆盖的
    "new_genes":            ["BnaA01G0023900ZS", "..."],
    "overlap_ratio":        0.7234
  }
}
```

在 `merged` 文件中,来自 `*_sig_terms.json` 的原记录一律补上 `"rescued": false`,且**不含** `rescue` 键。这样下游只需一个判断即可分流:

```python
sig     = [t for t in merged if not t.get("rescued")]
rescued = [t for t in merged if t.get("rescued")]
```

### 4.3 完整示例记录

```json
{
  "description": "response to water deprivation",
  "name": "response to water deprivation",
  "native": "GO:0009414",
  "parents": [],
  "term_size": 412,
  "p_value": 0.00312,
  "source": "BP",
  "intersection_size": 47,
  "significant": false,
  "p_adjusted": 0.0871,
  "genes": ["BnaA01G0023900ZS", "BnaA01G0039500ZS", "..."],
  "rescued": true,
  "rescue": {
    "anchor_native": "GO:0009628",
    "anchor_name": "response to abiotic stimulus",
    "semantic_method": "wang",
    "semantic_similarity": 0.8145,
    "kappa": 0.4127,
    "n_shared_with_anchor": 38,
    "n_new_genes": 12,
    "new_genes": ["BnaA03G0451200ZS", "BnaC02G0118700ZS", "..."],
    "overlap_ratio": 0.7447
  }
}
```

### 4.4 排序约定

- **`rescued` 文件**:按 `rescue.kappa` 降序,同分按 `rescue.semantic_similarity` 降序
- **`merged` 文件**:显著条目在前,**保持原文件顺序不变**;救回条目追加在后,排序同上

保持显著段原序,使 `merged` 与原文件可直接做 diff 校验。

### 4.5 `n_new_genes` 必须输出(但不参与判定)

两道门都在选“像显著条目的”——语义相似**和**基因重叠是**同向**的。级联之后,结果会明显偏向显著条目的近义重述。这对本方案的用途(上下文扩展)未必是坏事,但下游必须知情:

```python
E0 = set().union(*(t["genes"] for t in sig_terms))   # GO: 2680;KEGG: 830
new_genes = [g for g in term["genes"] if g not in E0]
```

不加这个字段,主题生成时几条近义条目会被当作**数份独立证据**加权,制造虚假的一致性。加上之后,判断权交还给下游:它能区分“这条带来了 12 个新基因”和“这条的基因全被覆盖,只是换了个说法”。

**注意 `E0` 分侧计算**:GO 侧用 GO 显著条目的基因并集,KEGG 侧用 KEGG 显著条目的并集。两个本体的注释覆盖不同,混用会让 KEGG 的 `n_new_genes` 被 GO 系统性压低。

### 4.6 拒绝原因(可选审计文件)

级联结构使拒绝原因天然可分,三者含义完全不同:

| 原因 | 含义 |
|---|---|
| `insufficient_hits` | 命中差异基因 < 3,无法评估 |
| `no_semantic_anchor` | 与任何显著条目语义不相关(第一步) |
| `kappa_below_threshold` | 语义相关,但基因层面重叠不足(第二步) |

若需保留审计能力,可额外写 `{go,kegg}_rescue_audit.json`,逐候选记录 `native` / `source` / `n_hits` / `max_similarity` / `kappa` / `rejection_reasons` 及各级漏斗计数。该文件不属于四个主输出,下游不读取。

## 5. 参数总表

| 参数 | 值 | 依据 |
|---|---|---|
| `min_hits` | 3 | kappa 统计功效下限(对应 DAVID Similarity Term Overlap) |
| `min_shared` | 3 | 同上,配对级 |
| GO `sim_cut` | **0.70** | clusterProfiler `simplify()` 冗余阈值;严于 BP/MF 随机 p99 |
| KEGG `cos_cut` | **0.844** | MedCPT 随机背景 p95(162 通路穷举 13,041 对) |
| `kappa_cut` | **0.35** | DAVID Similarity Threshold 默认值 |
| kappa 全集 `N` | `\|G\|` | 与 DAVID 一致(用户基因列表,非全基因组) |
| 候选 p 值上界 | 无 | 不预筛边缘显著性,原始 q 值仅作记录 |

---

## 6. 验证与回退

上线前跑一遍,确认三件事:

**① 各步通过量。** 记录 `候选池 → 过语义 → 过 kappa` 的漏斗。若最终为 0,问题几乎一定在 kappa 这一步(见下)。

**② kappa 阈值是否适配你的 N。** DAVID 的 0.35 是在**全基因组注释**尺度上标定的;本方案的 N 是差异基因数(数百量级),kappa 的数值分布可能与之相差较大。若 0.35 导致零产出,用随机条目对在你自己数据上标定一次,取 p95 作为替代,并在方法中注明。反之若产出过多(比如过半候选都通过),说明 0.35 偏松,可提到 0.5。

**③ `n_new_genes` 的分布。** 特别关注 `n_new_genes == 0` 的条目占比。比例很高不需要改门控,但必须确保该字段传到了下游。

**④ 输出文件自检。** 三条断言应恒成立:

```python
len(go_merged)   == 645 + len(go_rescued)
len(kegg_merged) ==  33 + len(kegg_rescued)
all(len(t["genes"]) == t["intersection_size"] for t in merged)
all(t["significant"] is False for t in rescued)      # 救回条目不改显著性
```

---

## 7. 实现要点

| 坑 | 处理 |
|---|---|
| GO namespace 命名 | OBO 解析出的是 `biological_process` 全称,不是 `BP`;两边混用会导致**静默返回空结果** |
| Wang 跨 namespace | 无定义,必须先分区再计算 |
| KEGG 物种后缀 | 嵌入前必须剥除,否则余弦整体虚高 |
| kappa 的 N | 用 DEG 列表,不是全基因组 |
| 多物种 KEGG | 按 map 编号去重,`ath00010` 与 `osa00010` 是同一条通路 |
| KEGG ID 前缀 | 结果文件用 `ko00940`(KO 直系同源通路);查 MedCPT 文本时需映射为 `map00940`,末 5 位数字相同 |
| `source` 字段 | GO 侧取值是 `BP`/`MF`/`CC`(**不是** `biological_process`),Wang 分区直接用它;KEGG 侧恒为 `KEGG` |
| `genes` 的语义 | 已经是命中的差异基因(hits),不要再与全注释基因混淆;`term_size` 才是条目的注释总数 |
| 阈值绑定 | 三个阈值均绑定于当前本体版本 / 嵌入模型 / 文本构造;更换任一项须重新标定 |

---

## 8. 方法学表述

> 对统计上不显著的富集条目执行两步级联筛选。第一步基于语义相似度:GO 条目采用 Wang 方法(Wang et al., *Bioinformatics* 2007;GOSemSim 实现)在各 namespace 内计算,保留与任一显著条目相似度 ≥ 0.70 者,该阈值取自 clusterProfiler `simplify()` 的默认冗余阈值;KEGG 通路无本体层级,改用 MedCPT 对通路名称与描述的文本嵌入计算余弦相似度,阈值取本物种通路全配对随机背景分布的 95 分位(0.844),因该嵌入空间的余弦分布高度压缩(随机对中位数 0.682),固定阈值离开标定不具可比性。第二步基于基因层面一致性:对第一步保留的条目,采用 DAVID Functional Annotation Clustering 所用的 kappa 统计量(Huang et al., *Genome Biol* 2007),在差异基因列表上计算候选条目与其语义锚定显著条目之间的染色一致度,保留 κ > 0.35 者(DAVID 默认阈值)。kappa 相对裸重叠率的优势在于对随机一致性做了校正,可避免大而宽泛的条目因体量而被误判为相关。被保留的条目连同其命中基因、以及未被显著条目覆盖的基因子集一并输出,后者作为下游主题构建的加权依据,不参与筛选判定。上述条目为对已有主题的探索性延伸,需独立验证,不作为独立发现陈述。

**参考文献**

| 用途 | 出处 |
|---|---|
| Wang 语义相似度 | Wang JZ, et al. *Bioinformatics* 2007;23(10):1274–81 |
| GOSemSim 实现 | Yu G, et al. *Bioinformatics* 2010;26(7):976–78 |
| 0.70 冗余阈值 | clusterProfiler `simplify()`(Yu G, et al. *OMICS* 2012) |
| 随机背景标定思路 | Supek F, et al. *PLOS ONE* 2011;6(7):e21800(REVIGO) |
| kappa 聚类方法 | Huang DW, et al. *Genome Biol* 2007;8(9):R183(DAVID) |
| MedCPT | Jin Q, et al. *Bioinformatics* 2023(检索型生物医学文本编码器) |
