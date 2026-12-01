# GO + KEGG 富集结果的模块化与主题命名流程

输入：`go_sig_merged.json` + `kegg_sig_merged.json`（g:Profiler 输出，含 significant 与 rescued 两类 term）
物种：*Brassica napus*

```
322 term ──标注──> 272 参与聚类 ──kappa+Louvain──> 30 簇 ──递归细分──> 33 模块
                                                        ──去冗余──> 72 核心 term ──LLM──> 33 主题
          └─────> 50 不参与聚类 ─────────────────────────────────> 并入 M00_unassigned
```

**322 个 term 全部保留**，无任何丢弃。

运行顺序（必须按序，后一步读前一步的输出）。三种入口任选其一。

### 方式 A · 单独跑三步（默认工作区 `Evidencemap/res/thememiner_agent`）

```bash
python3 step1_kappa_clustering.py
python3 step2_core_terms.py
python3 step3_llm_theme.py          # LLM 命名；GLM 配置见下
```

### 方式 B · `run_thememiner.py`（pipeline 集成入口，工作区 = `<output_name>/thememiner_agent`）

```bash
python3 main/run_thememiner.py \
  --output_name out/canola/SSR/DEG__MNU_vs_CK_intersection_genes \
  --input_genes  input/.../genes.csv \
  [--api_url ... --api_key ... --model glm-5.2]   # 覆盖 main/.env
```

### 方式 C · 整条 pipeline（自动按序，透传 thememiner 参数）

```bash
python3 main/run_pipeline.py --tag canola_SSR ... --tm_resolution 1.5 --tm_kappa_redundant 0.6
```

### 可调参数（默认值）

| 参数 | step | 模块常量 | 默认 | 说明 |
|---|---|---|---|---|
| `resolution` | 1 | `RESOLUTION` | 1.0 | Louvain 分辨率，越大模块越多 |
| `kappa_edge` | 1 | `KAPPA_EDGE` | 0.30 | kappa 建边阈值 |
| `q_split_threshold` | 1 | `Q_SPLIT_THRESHOLD` | 0.35 | 递归细分子图模块度阈值，超过才拆 |
| `min_intersection` | 1 | `MIN_INTERSECTION` | 3 | term 命中基因数下限 |
| `max_term_size` | 1 | `MAX_TERM_SIZE` | 2000 | term 背景大小上限（剔除超宽泛 term） |
| `kappa_redundant` | 2 | `KAPPA_REDUNDANT` | 0.50 | 模块内判定冗余的 kappa 阈值 |
| `n_core_max` | 2 | `N_CORE_MAX` | 5 | 每模块核心 term 上限 |

各入口传参方式：
- **方式 A**：直接改脚本顶部的 CONFIG 常量；或在代码里调用 `step1.run(outdir=..., resolution=..., kappa_edge=...)` / `step2.run(outdir=..., kappa_redundant=..., n_core_max=...)`（这些 `run()` 是给 pipeline 用的参数化入口）。
- **方式 B**：`run_thememiner.py --resolution 1.5 --kappa_edge 0.35 ...`（完整列表见 `--help`）。
- **方式 C**：加 `--tm_` 前缀，如 `--tm_resolution 1.5`、`--tm_kappa_redundant 0.6`、`--tm_n_core_max 4`。

> 改任一参数都会使 `run_thememiner.py` 的输入签名变化 → thememiner 缓存失效 → step1→2→3 重算，下游（evidence/geneprioritizer/mechanism）自动用新结果。

### LLM 配置（step3 主题命名）

step3 从 `main/.env` 读 `GLM_BASE_URL` / `GLM_API_KEY` / `GLM_MODEL_NAME`（默认模型 `glm-5.2`），
真实环境变量可覆盖；`run_thememiner.py`/pipeline 传的 `--api_url/--api_key/--model` 优先级最高。
无 key 时 step3 只写出 `03_llm_prompt.txt` 并退出；把模型返回的 JSON 存为
`03_module_themes_manual.json` 后重跑即可。

---

## Step 1 — kappa 聚类（方案 1A）

显著与 rescued term **全部参与聚类**：非显著 term 提供桥接结构，让分散的显著
term 连成模块；但它们在 step2 不能当核心 term。

| 环节 | 做法 | 结果 |
|---|---|---|
| 标注 | `n_gene>=3` 且 `term_size<=2000` 者参与聚类 | 272 参与 / 50 不参与 |
| 相似度 | Cohen's kappa，背景 N=基因并集 | kappa≥0.30 的 term 对占 2.5% |
| 建图 | kappa≥0.30 建边 | 262 节点 / 921 边，10 个孤立 term 入 M00 |
| 社区发现 | Louvain，resolution=1.0 | 30 簇，**Q=0.870** |
| 递归细分 | Q_sub≥0.35 的社区再切 | 5 次拆分 → **33 模块** |

**为什么用 kappa 而不是语义相似度**：kappa 只看基因重叠、不依赖 GO DAG，所以
GO 与 KEGG 能放进同一个矩阵直接聚类。语义相似度做不到跨本体。

**为什么用 Louvain 而不是轮廓系数定 k**：稀疏 kappa 图上 silhouette 随 k 单调递增
（实测 k=80 仍在涨），给不出拐点。Louvain 由图结构自行决定粒度，且分辨率
0.6–2.0 之间稳定在 21–25 个模块（见 `01_resolution_scan.csv`）。

**超宽泛 term 不参与聚类，但不丢弃**：`binding`(33289)、`cellular anatomical
structure`(44186)、`Metabolic pathways`(9381) 这类 term 与几乎所有 term 高重叠，
留在图里会把整张图连成一坨；`n_gene<3` 的 term kappa 极不稳定。两类共 50 个
**在聚类结束后统一归入 `M00_unassigned`**，保留全部富集统计量，只是不参与模块
划分与主题命名。它们中有 17 个是显著的（`response to stimulus` p=1.8e-24、
`Metabolic pathways` p=1.2e-17），属于真实结果，不应从表里消失。

### 递归细分（解决大而稀疏模块混装多股信号）

Louvain 用同一个 resolution 对待所有社区，对密度不同的模块并不公平：紧实的小
模块被切碎时，大而稀疏的模块仍然拆不开。改用**局部判据**——对每个社区单独重跑
Louvain，若子图模块度 `Q_sub` 仍高，说明内部是几股独立信号被并在一起。

`Q_sub` 把模块干净地分成两类，阈值 0.35 处有明显间隔：

| 该拆 | Q_sub | | 已内聚 | Q_sub |
|---|---|---|---|---|
| M11(旧) | 0.534 | | M12 | 0.156 |
| M01(旧) | 0.433 | | M03 | 0.110 |
| M14(旧) | 0.428 | | M09 | 0.089 |
| M16(旧) | 0.394 | | M17(旧) | 0.000 |

碎片（<3 个 term）不丢弃，按平均 kappa 归入最近的子簇。

**效果**：模块内平均 kappa 中位数 0.489，仅 3/33 个模块低于 0.30。

```
旧 M14 (n=36, kappa=0.153)  ->  M14 苯丙烷/UV响应    n=10  kappa=0.400
                                M19 脂肪酸α-氧化     n=10  kappa=0.780
                                M25 茉莉酸合成       n= 9  kappa=0.326
                                M28 谷氨酸受体       n= 3  kappa=0.482
                                M29 内质网蛋白折叠   n= 4  kappa=0.725

旧 M11 (n=20, kappa=0.148)  ->  M11 谷氨酸/氮同化    n= 4  kappa=0.518
                                M17 核苷酸糖         n= 6  kappa=0.503
                                M22 莽草酸途径       n= 6  kappa=0.474
                                M26 谷氨酸脱羧       n= 4  kappa=0.687
```

M03(n=25, Q_sub=0.110) 未被拆分——它虽大但内聚，细分只动该动的模块。

## Step 2 — 模块内去冗余（方案 2A）

按分数降序遍历，与已入选核心 term kappa>0.50 则跳过。这保证**核心集内两两
kappa 都低于阈值**——`clusterProfiler::simplify()` 的局部邻居判定做不到（链式
A–B–C 会同时留下 A 和 C）。

- **核心 term 必须显著**。rescued term 支撑聚类结构，但不能代表模块去命名主题，
  否则统计上站不住的 term 会被写进结论。仅 M23 无显著 term，已降级并标记。
- **复合打分** `-log10(padj) × log2(1+相对富集倍数)`。只按 padj 排会偏向基因多的
  宽泛 term，只按富集倍数排又会偏向 3 个基因的小 term。
- **两级阈值**：kappa≥0.30 进同一模块，kappa>0.50 才算"同一件事"。同模块 ≠ 同义。
- 每模块上限 5 个；含显著 KEGG 但未入选时补一个非冗余的（`ENSURE_KEGG`）。

结果：272 → 66 核心 term（24.3%）。冗余去除 52、不显著剔除 135、超上限 19，
全部记录在 `02_redundancy_dropped.csv`，可追溯到代表 term 与 kappa 值。

## Step 3 — LLM 主题命名（方案 3A）

**只送 term 的 description + 本体来源**，不送基因、不送 p 值：喂 p 值会诱导模型写
"显著富集于…"这类空话，喂 Bna 基因号对非模式物种没有语义价值，只挤占注意力。

- 一次性提交全部 14 个模块，而非逐个调用——逐个调用时模型看不到其他模块，
  极易产出近义标签。
- 强制 JSON 输出，含 `coherent` 出口。
- 只有 ≥2 个核心 term 的模块送 LLM；9 个单核心模块直接沿用 term 描述。

---

## 结果概览

33 个模块，全部 `coherent=true`（细分前 M14 为 false）。斜体为单核心 term 模块，
直接沿用 term 描述。

| 模块 | 压缩 | 主题 |
|---|---|---|
| M01 | 4->2 | 谷胱甘肽S-转移酶偶联 |
| M02 | 9->3 | 苯丙烷与糖苷分解代谢 |
| M03 | 25->5 | 色氨酸衍生的生长素与硫苷合成 |
| M04 | 7->4 | 细胞色素P450次生代谢 |
| M05 | 10->3 | 碳水化合物活性与几丁质结合蛋白 |
| M06 | 3->2 | 硫酸盐活化生成PAPS |
| M07 | 15->1 | *positive regulation of cellular defense response* |
| M08 | 9->4 | 茉莉酸信号与系统获得抗性 |
| M09 | 14->3 | PAPS与有机磷酸酯转运 |
| M10 | 8->1 | *gamma-glutamyl-peptidase activity* |
| M11 | 4->2 | 谷氨酸代谢与氮同化 |
| M12 | 11->3 | 叶片衰老与叶绿素降解 |
| M13 | 3->1 | *proline dehydrogenase activity* |
| M14 | 10->3 | UV-B响应与苯丙氨酸解氨酶诱导 |
| M15 | 5->1 | *phosphocholine phosphatase activity* |
| M16 | 5->2 | 蛋白质谷胱甘肽化修饰 |
| M17 | 6->2 | 核苷酸糖互变代谢 |
| M18 | 12->1 | *telomeric 3' overhang formation* |
| M19 | 10->1 | *fatty acid alpha-oxidation* |
| M20 | 6->2 | 异生物质与重金属外排 |
| M21 | 3->1 | *negative regulation of response to water deprivation* |
| M22 | 6->3 | 莽草酸途径芳香族合成 |
| M23 | 7->1 | *monoatomic anion transport* |
| M24 | 4->1 | *S-methyltransferase activity* |
| M25 | 9->3 | 亚麻酸来源的茉莉酸合成 |
| M26 | 4->1 | *glutamate decarboxylase activity* |
| M27 | 9->2 | 铜与磷酸根离子稳态 |
| M28 | 3->1 | *glutamate receptor activity* |
| M29 | 4->1 | *protein folding in endoplasmic reticulum* |
| M30 | 13->1 | *myosin filament disassembly* |
| M31 | 3->1 | *plant organ senescence* |
| M32 | 3->1 | *pectin catabolic process* |
| M33 | 4->3 | 果胶介导的细胞壁重塑 |

## 复核要点

1. **M00 共 74 个 term**（24 个基因重叠孤立 + 50 个未参与聚类），其中 31 个显著。
   未参与聚类的部分多为 root 附近的宽泛 term，通常只作为"整体功能倾向"在正文
   一笔带过；24 个孤立 term 中若有关注的功能，需人工判断是否单列。
2. **M33 无显著 term**，主题仅由 rescued term 支撑，不宜写进正文结论。
3. **M09 中 photoprotection 是离群项**，另两个 term 描述同一转运体家族；LLM 已在
   rationale 中标注。
4. **M01/M16 与 M08/M25 是有意分开的近义模块**：前者为谷胱甘肽偶联 vs 蛋白质谷胱
   甘肽化，后者为茉莉酸信号 vs 茉莉酸合成。若正文不需要这层区分可手动合并。
5. 模块划分随参数变化，写文章时应报告 `KAPPA_EDGE`、`RESOLUTION`、
   `Q_SPLIT_THRESHOLD`、`KAPPA_REDUNDANT`，并把 `01_term_table.csv` 作为补充材料。
6. 最终结论应落在核心 term 与基因上，主题名只用于分组表头与叙述。

## 输出文件

| 文件 | 内容 |
|---|---|
| `01_term_table.csv` | **全部 322 个** term 的元信息 + 模块归属 + `clustering_eligible` 标记 |
| `01_module_summary.csv` | 模块汇总（term 数、显著数、来源构成、模块内平均 kappa） |
| `01_kappa_matrix.csv.gz` | 272×272 kappa 矩阵 |
| `01_not_clustered_terms.csv` | 未参与聚类的 50 个 term 及原因（已归入 M00） |
| `01_resolution_scan.csv` | Louvain 分辨率稳定性 |
| `01_split_log.csv` | 每次细分决策：Q_sub、子簇数、是否接受 |
| `01_kappa_heatmap.png` | 按模块排序的 kappa 热图 |
| `02_core_terms.csv` | 66 个核心 term（含打分、富集倍数、基因） |
| `02_module_core_summary.csv` | 模块 → 核心 term 一行式汇总 |
| `02_redundancy_dropped.csv` | 被去掉的 term、代表 term、kappa、原因 |
| `03_llm_payload.json` / `03_llm_prompt.txt` | 送给 LLM 的输入与完整 prompt |
| `03_module_themes.csv` | 模块主题（中英标签、依据、coherent） |
| `03_final_annotated.csv` | 核心 term + 主题的最终合并表 |
