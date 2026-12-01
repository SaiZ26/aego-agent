# Mechanism_Agent 基于排序的机制生成修改计划（修订版）

## 1. 背景与目标

### 1.1 当前逻辑分析

当前 [`mechanism_generator_auditor.py`](../Mechanism_Agent/mechanism_generator_auditor.py:1) 的基因选择逻辑（`build_gene_universe` 函数，第1674行）：

1. **优先级顺序**：
   - `gene_ids`（显式基因列表，最高优先级）
   - `input_genes`（CSV文件）
   - `top_families`（前N个基因家族）
   - `top_n`（按 RRA rank 或 final_score 排序的前N个基因）
   - 默认：RRA rank 前 20 个基因

2. **数据来源**：
   - 排序：`GenePrioritizer_Agent/3_Gene_Rank/stage2_final_ranking.csv`（RRA名次）
   - 打分：`GenePrioritizer_Agent/2_Gene_evidence/gene_rank.json`（final_score）
   - PPI：`GenePrioritizer_Agent/1_Gene_PPI/theme_*/ppi_edges.tsv`

3. **问题**：
   - 当前逻辑只使用排序结果选择基因，但**没有将排序信息传递给 LLM**
   - LLM 生成的调控网络是"从头开始"的，没有利用已有的基因优先级信息
   - 网络生成与基因排序结果是脱节的
   - 高排名基因（如 rank 1-5 的 WRKY40、ERF96、WRKY33）在网络中没有体现出核心地位

### 1.2 修改目标（用户确认）

以 `out/test/GenePrioritizer_Agent` 结果中的基因排序为基础，让 LLM：
1. **高排名基因强制更多连接** - 在网络构建阶段就保证高排名基因有更多边
2. **以 PPI 和 evidence 信息为主** - 不采用分层阈值，让数据本身驱动网络结构
3. **生成机制解释** - 围绕排序结果解释基因如何协同调控表型

## 2. 输入数据分析

### 2.1 排序数据（3个来源）

#### 来源1：RRA 排序（3_Gene_Rank）
```csv
rank,gene_id,display_id,rra_p,rra_rho,rra_best_k,mean_leg_rank,rank_evidence,rank_network,rank_expression,evidence_raw,network_degree,expression_raw,in_network,has_de
1,BnaC06G0246700ZS,BnaWRKY40.C06,0.000112,3.721e-05,2,674.33,8.0,6.0,2009.0,0.768125,176.0,2.027547,1,1
```

**关键列**：
- `rank`: RRA 综合排名（越小越重要）
- `rank_evidence`: 基于 evidence 的排名
- `rank_network`: 基于网络（PPI）的排名
- `rank_expression`: 基于表达（DEG）的排名
- `network_degree`: 网络度数（连接数）

#### 来源2：Evidence 打分（2_Gene_evidence）
```json
{
  "gene_id": "BnaC01G0240100ZS",
  "final_score": 0.737128,
  "relevance_score": 0.751203,
  "theme_evidence_score": 0.723053,
  "evidence_category": "function_go",
  "themes": [...]
}
```

#### 来源3：PPI 网络（1_Gene_PPI）
```tsv
theme_id	theme_name	gene1	gene2	protein1	protein2	score
M10	Sulfate assimilation metabolism	BnaA01G0120900ZS	BnaA03G0463700ZS	BnaA01T0120900ZS	BnaA03T0463700ZS	0.737768
```

### 2.2 数据关系

```
RRA Rank (3_Gene_Rank)
    ├── rank_evidence ←── 2_Gene_evidence (final_score)
    ├── rank_network  ←── 1_Gene_PPI (network_degree)
    └── rank_expression ←── DEG 数据
```

## 3. 修改方案设计（用户确认版）

### 3.1 核心思路

**排序感知的网络生成（Rank-Aware Network Generation）**

不采用固定的分层阈值，而是让排序信息贯穿整个网络构建流程：

1. **证据图构建阶段**：高排名基因获得更多边（PPI + 共主题）
2. **Generator 阶段**：LLM 显式看到每个基因的排序信息
3. **网络组装阶段**：高排名基因之间的边优先保留

### 3.2 具体修改点

#### 修改1：增强证据图构建（`build_evidence_graph`）

在构建证据图时，用排序信息加权：

```python
def build_evidence_graph_rank_aware(
    universe: List[str],
    annotations: Dict[str, dict],
    ppi_pairs: Dict[Tuple[str, str], float],
    shared: Dict[Tuple[str, str], List[str]],
    expr_index: Dict[str, dict],
    scores: Dict[str, float],
    categories: Dict[str, str],
    rank_info: Dict[str, dict],  # 新增：排序信息
) -> dict:
    """排序感知的证据图构建
    
    高排名基因获得更多边：
    - rank 越小（越重要），PPI 阈值越低
    - rank 越小，共主题置信度阈值越低
    """
    # 根据排名动态调整阈值
    # rank 1-5: ppi_min = 0.3, theme_conf_min = 0.5
    # rank 6-10: ppi_min = 0.4, theme_conf_min = 0.6
    # rank 11-20: ppi_min = 0.5, theme_conf_min = 0.75 (默认)
    # rank 20+: ppi_min = 0.6, theme_conf_min = 0.8
    
    # ... 构建逻辑
```

#### 修改2：修改 `build_pair_graph` 函数

```python
def build_pair_graph_rank_aware(
    genes: List[str],
    ppi_edges: Dict[Tuple[str, str], float],
    mappings: Dict[str, Dict[str, dict]],
    rank_info: Dict[str, dict],  # 新增
    base_ppi_min: float = 0.5,
    base_conf_min: float = 0.75,
) -> Tuple[Dict[str, set], Dict[Tuple[str, str], float], Dict[Tuple[str, str], List[str]]]:
    """排序感知的 pair graph 构建
    
    高排名基因（rank 小）使用更低的阈值，从而获得更多边
    """
    gene_set = set(genes)
    adj: Dict[str, set] = {g: set() for g in genes}
    ppi_pairs: Dict[Tuple[str, str], float] = {}
    
    # 根据排名动态调整每个基因的阈值
    def get_ppi_threshold(gene_id: str) -> float:
        rank = rank_info.get(gene_id, {}).get("rank", 999)
        if rank <= 5:
            return max(0.3, base_ppi_min - 0.2)  # rank 1-5: 0.3
        elif rank <= 10:
            return max(0.4, base_ppi_min - 0.1)  # rank 6-10: 0.4
        else:
            return base_ppi_min  # 其他: 默认 0.5
    
    def get_theme_threshold(gene_id: str) -> float:
        rank = rank_info.get(gene_id, {}).get("rank", 999)
        if rank <= 5:
            return max(0.5, base_conf_min - 0.25)
        elif rank <= 10:
            return max(0.6, base_conf_min - 0.15)
        else:
            return base_conf_min
    
    # PPI 边：任一端的阈值满足即可
    for (a, b), score in ppi_edges.items():
        if a not in gene_set or b not in gene_set:
            continue
        threshold_a = get_ppi_threshold(a)
        threshold_b = get_ppi_threshold(b)
        if score >= min(threshold_a, threshold_b):  # 取较低阈值
            adj[a].add(b)
            adj[b].add(a)
            ppi_pairs[normalize_relation_key(a, b)] = score
    
    # 共主题边：任一端的阈值满足即可
    strong: Dict[str, set] = {}
    for g in genes:
        conf_threshold = get_theme_threshold(g)
        strong[g] = {theme for theme, m in mappings.get(g, {}).items() 
                     if m["confidence"] >= conf_threshold}
    
    shared: Dict[Tuple[str, str], List[str]] = {}
    for i, a in enumerate(genes):
        for b in genes[i + 1:]:
            common = strong[a] & strong[b]
            if common:
                adj[a].add(b)
                adj[b].add(a)
                shared[normalize_relation_key(a, b)] = sorted(common, key=theme_sort_key)
    
    return adj, ppi_pairs, shared
```

#### 修改3：增强 Generator Prompt

```python
GENERATOR_SYSTEM_RANK_AWARE = """You are a plant molecular biology regulatory-network builder.

You receive an experimental background and, for a set of genes:
- **PRIORITY RANKING**: each gene's RRA rank (1 = highest priority) and evidence scores
- the function of each gene and its mapped theme;
- the qualitative expression direction of each gene (up/down);
- the local evidence graph: predicted PPI pairs and shared-theme pairs;
- mined directional clues (CLUE-...).

**CRITICAL: HIGH-RANK GENES MUST HAVE MORE CONNECTIONS**
- Genes with better ranks (lower numbers) are MORE IMPORTANT
- High-rank genes should be network HUBS with many connections
- Prioritize edges BETWEEN high-rank genes
- High-rank genes should connect to lower-rank genes (regulatory cascade)

Hard constraints:
- Every edge connects two genes from the supplied set
- A DIRECTIONAL edge is allowed ONLY for pairs with independent=true clues
- Every edge MUST cite at least one valid evidence ID
- For activate/repress edges, expression directions must be consistent
- PPI edges are computational predictions: never call them experimental

Return ONLY valid JSON with EXACTLY these keys:
{"edges": [...], "draft_passage": "..."}
"""
```

#### 修改4：修改 `build_generator_payload`

```python
def build_generator_payload(batch, background, produce_relations, themes, mappings, 
                           rank_info=None, pair_evidence_max=DEFAULT_PAIR_EVIDENCE_MAX):
    """加入排序信息的 Generator payload"""
    gene_entries = []
    for gid in batch["gene_ids"]:
        rank_data = rank_info.get(gid, {}) if rank_info else {}
        
        entry = {
            "gene_id": gid,
            "function_annotation": batch["_annotations"][gid],
            "mapped_themes": mapped,
            "expression_change": {...},
            # 新增：排序信息
            "priority_rank": {
                "rra_rank": rank_data.get("rank"),
                "evidence_score": rank_data.get("evidence_raw"),
                "network_degree": rank_data.get("network_degree"),
                "is_high_priority": rank_data.get("rank", 999) <= 10,
            }
        }
        gene_entries.append(entry)
    
    # 按排序分组（用于 prompt 提示）
    high_rank = [g for g in batch["gene_ids"] 
                 if rank_info.get(g, {}).get("rank", 999) <= 5]
    mid_rank = [g for g in batch["gene_ids"] 
                if 5 < rank_info.get(g, {}).get("rank", 999) <= 15]
    
    return {
        "batch_id": batch["batch_id"],
        "experiment_background": background,
        "rank_guidance": {
            "high_priority_genes": high_rank,
            "medium_priority_genes": mid_rank,
            "instruction": "Ensure high-priority genes have the most connections in the network"
        },
        "genes": gene_entries,
        "evidence_pairs": evidence_pairs,
        "directional_clues": clue_payload_rows(...),
    }
```

#### 修改5：修改 `prepare_batches` 加载排序数据

```python
def prepare_batches(output_base, background, config):
    # ... 现有代码 ...
    
    # 新增：加载 RRA 排序数据
    rank_csv = resolve_input(output_base, "rank_csv", "stage2_final_ranking.csv")
    rank_info = {}
    if rank_csv.is_file():
        with rank_csv.open(newline="", encoding="utf-8-sig") as fh:
            for row in csv.DictReader(fh):
                gid = clean_text(row.get("gene_id"))
                if gid:
                    rank_info[gid] = {
                        "rank": int(float(row.get("rank", 999))),
                        "rank_evidence": float(row.get("rank_evidence", 999)),
                        "rank_network": float(row.get("rank_network", 999)),
                        "rank_expression": float(row.get("rank_expression", 999)),
                        "evidence_raw": float(row.get("evidence_raw", 0)),
                        "network_degree": int(float(row.get("network_degree", 0))),
                    }
    
    config["_rank_info"] = rank_info
    
    # ... 现有代码 ...
    
    # 使用排序感知的 pair graph 构建
    adj, ppi_pairs, shared = build_pair_graph_rank_aware(
        universe, ppi_pairs_all, mappings, rank_info,
        float(config["ppi_edge_min"]), float(config.get("shared_theme_conf_min", 0.75))
    )
    
    # ... 现有代码 ...
    
    for batch in batches:
        # ... 现有代码 ...
        batch["_rank_info"] = {gid: rank_info.get(gid, {}) for gid in batch["gene_ids"]}
    
    return batches
```

#### 修改6：增强 Narrator Prompt

```python
NARRATOR_SYSTEM_RANK_AWARE = """You are a plant molecular biology mechanism writer. 
You receive the FINAL audited regulatory network for one module of genes, plus 
each gene's PRIORITY RANK from the GenePrioritizer pipeline.

**RANK-AWARE NARRATION**:
- Identify the highest-ranked genes (best ranks) in this module
- Explain how these key regulators coordinate the regulatory cascade
- Describe the flow from high-rank regulators to their targets
- Emphasize why these top-ranked genes are critical for the phenotype

Hard constraints:
- Every directional statement must correspond to a supplied edge
- Mention ONLY gene IDs from the supplied module
- Keep phenotype causation hypothetical

Return ONLY valid JSON: {"module_passage": "<your passage>"}
"""
```

### 3.3 新增 CLI 参数

```python
parser.add_argument("--rank-aware", action="store_true",
                    help="Enable rank-aware network generation: high-rank genes get more connections")
parser.add_argument("--rank-boost-top", type=int, default=5,
                    help="Top N genes get maximum connection boost (default: 5)")
parser.add_argument("--rank-boost-mid", type=int, default=10,
                    help="Top N genes get medium connection boost (default: 10)")
```

## 4. 实现步骤

### 步骤1：数据加载层
- [ ] 在 `prepare_batches` 中加载 `stage2_final_ranking.csv`
- [ ] 构建 `rank_info` 字典
- [ ] 将 `rank_info` 附加到每个批次

### 步骤2：证据图构建
- [ ] 实现 `build_pair_graph_rank_aware` 函数
- [ ] 高排名基因使用更低的 PPI/主题阈值

### 步骤3：Prompt 增强
- [ ] 创建 `GENERATOR_SYSTEM_RANK_AWARE`
- [ ] 修改 `build_generator_payload` 加入排序信息
- [ ] 创建 `NARRATOR_SYSTEM_RANK_AWARE`

### 步骤4：网络组装
- [ ] 在 `assemble_network` 中优先保留高排名基因之间的边（可选）

### 步骤5：输出增强
- [ ] 在 `network_summary.json` 中加入排序分布统计
- [ ] 在 `overview.md` 中加入高排名基因连接数统计

### 步骤6：测试验证
- [ ] 使用 `out/test` 数据测试新逻辑
- [ ] 对比有无排序信息的网络差异（高排名基因连接数）

## 5. 预期效果

修改后的机制生成将具有以下特点：

1. **高排名基因有更多连接**：rank 1-5 的基因（如 WRKY40、ERF96、WRKY33）在网络中度数更高
2. **数据驱动**：不采用固定分层，而是让 PPI 和 evidence 数据本身决定网络结构
3. **可解释性**：机制解释围绕"为什么这些基因排名高"展开
4. **一致性**：网络结构与基因排序结果一致

## 6. 验证指标

| 指标 | 当前 | 目标 |
|------|------|------|
| rank 1-5 基因平均度数 | ~3 | ~6 |
| rank 1-5 基因之间边数 | ~2 | ~5 |
| rank 1-10 基因连接比例 | ~30% | ~50% |

## 7. 测试与可视化

### 7.1 测试输出
- 测试结果保存到 `out/test/test_mechanism/`
- 包含完整的 Mechanism_Agent 输出（00_evidence/01_generator/02_review/03_final/04_global/）

### 7.2 可视化
- 使用 `out/test/plot/plot_network.R` 进行可视化
- 可视化图片保存到 `out/test/plot/`
- 需要修改 R 脚本路径指向新的测试结果

## 8. 文件修改清单

| 文件 | 修改内容 |
|------|---------|
| `mechanism_generator_auditor.py` | 新增排序加载、排序感知 pair graph、增强 prompt、修改 payload |
| `run_Mechanism_Agent.py` | 新增 `--rank-aware` CLI 参数 |
| `test_mechanism/` | 新增测试脚本 |
| `out/test/plot/plot_network.R` | 修改路径指向 test_mechanism 结果 |

## 9. 风险与缓解

| 风险 | 缓解措施 |
|------|---------|
| 高排名基因过度连接导致网络过于密集 | 设置最大边数限制；保留 Reviewer 审核 |
| 排序偏差导致网络结构偏差 | 保留本地五规则硬校验；证据引用仍必须 |
| LLM 忽视排序指导 | 在 prompt 中明确强调；可添加排序一致性校验 |
