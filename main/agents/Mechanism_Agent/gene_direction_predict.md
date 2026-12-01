# gene_direction_predict.py 详细文档

> 基因表型方向预测（直接判定版 v4.1，重写自 v4 规则引擎）
> 脚本路径：`main/agents/Mechanism_Agent/gene_direction_predict.py`（约 1934 行）
> 版本常量：`SCRIPT_VERSION = 4.1.0`，`PROMPT_VERSION = 1`，`LLM_CACHE_VERSION = 8`
> 依赖：`requests`（标准库之外的唯一第三方依赖）、`ThreadPoolExecutor` 并行判定

## 一、概述与目标

本脚本判断每个候选基因对目标表型（默认：甘蓝型油菜 *Brassica napus* 对核盘菌
*Sclerotinia sclerotiorum* 的抗性，即菌核病抗性 SSR）的**作用方向**：

| direction | 含义 |
|---|---|
| `positive` | 基因功能或表达增强 → 抗性增强（抗病） |
| `negative` | 基因功能或表达增强 → 抗性减弱 / 感病性增强 |
| `unknown` | 证据不足 / 证据冲突 / 跨物种不确定（正常结论，不强行判定） |

设计原则：**程序做硬过滤，LLM 做软判定，三层校验防幻觉**。程序先以确定性规则
剔除无关文献，LLM 只阅读幸存文献并输出可验证的结构化结论（quote 必须逐字
摘自原文），缓存与一致性复核进一步保证可复现性。

## 二、端到端流程

```mermaid
flowchart TD
    A[解析参数 / 自测] --> B[加载 9 类输入]
    B --> C[构建 universe 与 symbol/别名]
    C --> D[同源组分组 at_gene_id / symbol 基名]
    D --> E[文献收集 collect_papers + homolog_papers_for]
    E --> F[四步过滤]
    F -->|无文献| G1[unknown/no_literature]
    F -->|主语不命中| G2[unknown/subject_filtered]
    F -->|无表型语境| G3[unknown/phenotype_filtered]
    F -->|通过| H[build_gene_bundle + prompt 预算]
    H --> I[渲染 prompt 写 prompts.jsonl]
    I --> J{LLM 可用?}
    J -->|否| K[unknown/llm_disabled]
    J -->|是| L[ThreadPool 并行 judge_gene + 缓存]
    L --> M[validate_judgement 校验 / 反馈重试]
    M --> N{一致性复核?}
    N -->|unstable| O[改写 unknown + flag unstable]
    N -->|stable/未启用| P[组装 CSV/JSON 输出 + 统计]
```

### 四步过滤详解（L1734–1800）

1. **文献有无过滤**：基因自身与同源组均无任何检索文献 → 剔除
   （`filter_stage = no_literature`）
2. **主语过滤**（`paper_subject_match`）：每篇文献做完整词匹配——
   - 本基因别名命中 → `self`
   - 同源组成员别名命中 → `homolog`
   - relation = direct 兜底 → `self`
   - 否则 → `none`（剔除；全部剔除 → `subject_filtered`）
3. **表型过滤**（`paper_phenotype_ctx`）：按 profile 词表检测语境，
   优先级 `unrelated > target > related > general > unknown`；
   仅保留 target/related/general，全部剔除 → `phenotype_filtered`
4. **Agent 判定**：幸存文献 + 程序预标注 + 基因辅助信息交给 LLM，
   不划分证据等级，直接输出 direction

### 同源组分组规则（L1702–1711）

- 有 `at_gene_id` → 组键 `at:<At 基因>`
- 否则取 symbol 基名（去掉数字后缀）→ 组键 `sym:<基名小写>`
- 兜底 `gene:<gene_id>`；同组其它成员的文献以 `H1、H2…` 编号借入本基因档案

## 三、输入数据源

| 来源 Agent | 路径（相对 `--output_name`） | 用途 | 必需 |
|---|---|---|---|
| GenePrioritizer | `GenePrioritizer_Agent/3_Gene_Rank/stage2_final_ranking.csv` | RRA 排名 | ✅ |
| GenePrioritizer | `GenePrioritizer_Agent/2_Gene_evidence/gene_rank.json` | 综合分/功能/别名/主题 | ✅ |
| BioTheme | `BioTheme_Agent/3_Gene_annotate/GeneProfiler.json` | Function/Family/Domains/GO/KEGG/亚细胞定位 | ✅ |
| BioTheme | `BioTheme_Agent/2_Themebuild/03_module_themes.csv` | 共表达主题标签 | ✅ |
| Mechanism | `Mechanism_Agent/00_literature/literature_summary.json` | 文献标题/结论句/结论 | 可选 |
| Mechanism | `Mechanism_Agent/lit_phenotype_relation_report.json` | 基因-文献 direct/indirect 关系 | 可选 |
| Mechanism | `Mechanism_Agent/03_final/gene_pass_revise_evidence.csv` | regulator flags | 可选 |
| 根目录 | `top20.csv` | 同源信息、引文串 | 可选 |
| 根目录 | `zs11_gene_info_addSymbol_Did.txt` | ZS11/At 同源映射（TSV） | 可选 |
| DE 表 | `--deg_table` 或自动寻找 `Traceviz_Agent/merged_DE_results_final_DEG.csv` | log2FC / baseMean | 可选 |

**Symbol 解析优先级**（`resolve_symbols`，L324–338）：
stage2 `display_id` > top20 `gene_symbol` > gene_rank `gene_names` > zs11 At `Name[0]`。

## 四、输出

目录：`<output_name>/Mechanism_Agent/04_global/`，文件名后缀默认 `_direct`
（`--out_suffix` 可改）。

| 文件 | 内容 |
|---|---|
| `gene_direction_prediction.csv` | 主结果表（见 §六字段说明） |
| `gene_direction_details.json` | 逐基因：filter_stage、各阶段文献计数、幸存文献（pmid/relation/预标注/语境/供体基因）、LLM 原始输出、validation_status、consistency |
| `gene_direction_prompts.jsonl` | 每个送审基因渲染后的完整 user prompt（含字符数） |
| `gene_direction_llm_raw.jsonl` | 每次 LLM 调用的原始响应、attempts、phase、violations |
| `gene_direction_llm_cache.json` | 结果缓存，键 = sha256(模型\|system\|user) |
| `gene_direction_system_prompt.txt` | 本次运行的 system prompt 全文 |

## 五、模块地图（按行号）

### 1. 基础设施（L58–114）
`log` / `load_json` / `write_json` / `clean_text` / `read_csv_rows` / `read_tsv_rows`
/ `load_env_file`——从 `aego-agent/main/.env` 读取 `GLM_BASE_URL`、`GLM_API_KEY`、
`GLM_MODEL_NAME`（已存在的环境变量优先）。

### 2. 输入 loader（L120–338）
每个数据源一个专用 loader；`build_universe` = stage2 ∪ gene_rank ∪ profiler；
`resolve_symbols` 见 §三。

### 3. 表型 profile（L344–535）
- `DEFAULT_PROFILE`：内置 SSR 菌核病 profile，含 `trait`（中英文名、物种、
  positive/negative 含义、context_notes_zh）、`context` 词表
  （target/related/unrelated 语境词）、GO 分类词表、主题正负词表
- `build_profile`：支持 `--phenotype_profile` JSON 深度合并覆盖、
  `--phenotype` / `--species` 快速覆盖、`--write_profile_template` 导出模板
- `normalize_profile`：校验各 section 存在且正则可编译

### 4. 正则工具与预标注（L541–700）
- 扰动词检测：敲除类 / 过表达类
- 物种检测：target / other / unknown
- 语境检测：`unrelated > target > related > general > unknown`
- `derive_aliases`：从 gene_id / symbol / at_symbol / gene_names 派生别名与基名
- `alias_hits_in` / `other_gene_tokens_in`：**完整词匹配**（`\b` 词边界），
  避免子串误命中（如 JAZ 不误命中 AZ）

### 5. 文献收集（L706–833）
- `collect_papers`：三来源（literature_summary + lit_relations + top20 引文串）
  按 PMID/标题去重合并为「篇」，relation=direct 优先
- `homolog_papers_for`：同源组其它基因的文献（按 paper key 去重，编号 H1、H2…）
- 每篇附 `preann` 预标注：别名命中、其它基因 token、物种、语境词命中、扰动词

### 6. 过滤与档案组装（L839–987）
- `paper_subject_match` / `paper_phenotype_ctx`：见 §二
- `classify_go_term`：GO 辅助分类——A 显式调控（带方向倾向）/ B 表型相关参与 /
  C 无方向 / D 其它 / EXCLUDED 共生相关；仅影响展示，不直接决定方向
- `build_gene_bundle`：组装送审档案（基因身份 + 幸存文献 + 辅助信息 + DE + 排名）

### 7. Prompt 渲染（L993–1185）
- **system prompt** 六节：①表型与方向定义（unknown 是正常结论）②信息边界
  （只用档案内容、预标注可能有误以原文为准、辅助信息不能单独定方向）③逐篇
  阅读方法（主语/物种/表型语境/遗传扰动逻辑：方向 = 扰动 × 表型变化；表达诱导
  只算相关性；被否定陈述不算证据）④判定规则（证据优先级：本基因目标物种 >
  同物种同源拷贝 > 跨物种同源；跨物种需多物种一致+机制清晰；冲突 → unknown）
  ⑤表型背景知识 ⑥输出 JSON schema 与约束
- **user prompt** 四节：§0 任务 / §1 基因身份（ID、别名、At 同源、同源组、
  家族/结构域、regulator flags）/ §2 幸存文献（每篇含编号、PMID、关系、标题、
  结论句、入选理由、程序预标注行）/ §3 辅助信息（Function、GO A/B、KEGG、
  主题、DE、RRA 排名）/ §4 输出要求；支持 `shuffle_seed` 打乱文献顺序
- `apply_prompt_budget`：文献 direct 优先最多 12 篇、每篇结论句最多 6 条、
  Function 截 400 字、GO/KEGG/主题各截若干条

### 8. 输出校验与 LLM 传输（L1191–1286）
`validate_judgement` 三级校验：
- **V1 结构/枚举**：direction 合法；unknown 时 `unknown_reason` 必须是枚举值且
  `decision_basis` 为空列表；非 unknown 时 `unknown_reason` 空串、`decision_basis`
  非空且每条是 `{id, quote}` 对象；`reasoning_zh` 非空
- **V2 引用编号**：id（P1/H1…）必须存在于档案 §2
- **V3 原文核对**：quote 空白折叠（`\s+→空格`、lower）后必须是该文献全文的
  归一化子串；长度限制 ≤30 英文单词或 60 汉字（实际按 40 词/80 汉字上限报错）

`_post_chat`：OpenAI 兼容 `POST {api_url}/chat/completions`，
`temperature=0`、`response_format=json_object`、`max_tokens=4000`、超时 300s；
DeepSeek 主机 → `extra_body.thinking.disabled`；bigmodel/GLM 主机 →
`thinking.disabled`。空响应抛错。

`extract_json`：剥 ``` 代码围栏；整体解析失败则截取首个 `{` 到最后 `}` 重试。

### 9. LLM 判定 `judge_gene`（L1289–1367）
- **缓存优先**：键 = sha256(模型|system|user)，命中返回深拷贝（计 cache_hit）
- **重试**：最多 6 次尝试；网络错误指数退避；429 限流更长退避；401/403 直接抛错
- **反馈重试**：校验失败将 violations 清单追加到 prompt 尾部重试；
  连续 3 次内容校验失败 → `validation_status = failed`
- `_load_cache`（L1370–1385）：缓存版本/模型/prompt 版本不匹配时，旧缓存备份
  为 `.bak` 后从空开始

### 10. 输出组装（L1391–1539）
`build_row` 按 filter_stage / validation_status 组装行；LLM 禁用 → `llm_disabled`；
校验失败 → `validation_failed`。`compute_stats` / `print_stats` 输出
direction / unknown_reason / filter_stage / validation / consistency / review_flags
六维统计。

### 11. 自测 `run_self_tests`（L1545–1645）
覆盖：主语过滤、表型过滤、`validate_judgement`（合法输出 / 编造 quote /
缺 reasoning / 未知引用编号 / unknown 约束）、GO 分类。`--run_self_tests` 运行
后退出（0=通过）。

### 12. CLI 与 main（L1651–1934）
参数解析 → 输入检查 → 各 loader → profile → universe/别名/同源组 →
`collect_papers` 全集 → 逐基因四步过滤 → prompt 渲染并写 prompts.jsonl →
按 RRA 名次排序（`--llm_max_genes` 截断）→ ThreadPoolExecutor（默认 6 线程）
并行 `judge_gene`，每 20 个打进度日志（calls/cache_hits/failures/retries）→
可选一致性复核（对 positive/negative 基因以 `shuffle_seed=gene_id` 打乱文献
顺序重判；不一致 → direction 改写 unknown、reason=insufficient_evidence、
flag=unstable；复核失败 → not_checked）→ 写 5 类输出文件 → 打印统计。

## 六、CSV 字段说明

```
gene_id, symbol, at_gene_id, at_symbol, phenotype_id, direction, unknown_reason,
reasoning_zh, decision_basis, filter_stage, n_papers_raw, n_papers_subject_ok,
n_papers_pheno_ok, n_homolog_papers, review_flags, validation_status,
consistency, rra_rank, final_score, de_log2fc, de_basemean, regulator_flags,
prompt_chars
```

| 字段组 | 字段 | 说明 |
|---|---|---|
| 身份 | `gene_id/symbol/at_gene_id/at_symbol/phenotype_id` | 基因与表型标识 |
| 结论 | `direction/unknown_reason/reasoning_zh/decision_basis` | decision_basis 为 `{id, quote}` 序列化文本 |
| 过滤 | `filter_stage` | `passed / no_literature / subject_filtered / phenotype_filtered` |
| 计数 | `n_papers_raw / n_papers_subject_ok / n_papers_pheno_ok / n_homolog_papers` | 各阶段幸存文献数 |
| 质量 | `review_flags / validation_status / consistency` | 见下方枚举 |
| 辅助 | `rra_rank / final_score / de_log2fc / de_basemean / regulator_flags / prompt_chars` | 排名/表达/调控标记/prompt 规模 |

- `unknown_reason`：`insufficient_evidence / evidence_conflict /
  cross_species_uncertain / no_literature / subject_filtered /
  phenotype_filtered / llm_disabled / validation_failed`
- `validation_status`：`valid / valid_after_retry / failed / skipped`
- `consistency`：`not_checked / stable / unstable`
- `review_flags` 常见：`retried`、`unstable`、`via_homolog`

## 七、用法

```bash
# 标准运行（凭据读 aego-agent/main/.env）
python main/agents/Mechanism_Agent/gene_direction_predict.py --output_name out/bnapus

# 常用参数
--deg_table PATH            差异表达 CSV（默认自动寻找）
--phenotype_profile PATH    表型 profile JSON 深度合并覆盖
--phenotype NAME / --species NAME   快速覆盖目标表型/物种
--write_profile_template    导出 profile 模板后退出
--llm_max_genes N           最多送审基因数（0=不限，按 RRA 名次截断）
--llm_workers N             并行 LLM 线程数（默认 6）
--prompt_max_chars N        prompt 字符预算（默认 12000）
--consistency_check         打乱文献顺序重判，不一致 -> unknown(unstable)
--no_llm                    不调用 LLM（全部走程序过滤 -> llm_disabled）
--out_suffix STR            输出文件名后缀（默认 _direct）
--api_url / --api_key / --model  LLM 连接配置（默认取 .env）
--run_self_tests            运行内置自测后退出
```

## 八、注意事项与运维要点

- **凭据**：`GLM_BASE_URL / GLM_API_KEY / GLM_MODEL_NAME` 不完整时 LLM 自动
  禁用（打 WARNING），通过过滤的基因标 `llm_disabled`；不要硬编码凭据
- **缓存**：键含模型 + 两个 prompt 全文，任何 prompt 逻辑改动自动失效旧缓存；
  `LLM_CACHE_VERSION` 变更时旧缓存备份为 `.bak`；重跑同配置只花缓存命中
- **DE 解读**：输入集合全为显著上调基因时，正 log2FC 只表示受侵染诱导、
  不携带方向信息（`de_note` 会写入 prompt §3）
- **一致性复核代价**：对每个已定向基因额外多一次 LLM 调用（有独立缓存）
- **跨物种推断**：system prompt 明确要求跨物种结论必须在 reasoning_zh 中声明，
  单一物种/机制不明时判 `cross_species_uncertain`
