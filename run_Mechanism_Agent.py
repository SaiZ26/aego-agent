#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""Run the Mechanism Agent (机制调控网络 + 机制解释文本) independently.

调用重组后的 main/agents/Mechanism_Agent/mechanism_generator_rank_aware.py，
在 GenePrioritizer_Agent 排序结果的基础上生成有向、逐边挂证据的机制调控
网络与机制解释文本 (网络先立、文本叙述网络)。

输入 (镜像 main/agents/ 的当前布局, 旧目录名自动回退):
    <output>/BioTheme_Agent/2_Themebuild/Thememiner.json            主题定义
    <output>/BioTheme_Agent/4_Evidence_map/                          注释/映射
    <output>/GenePrioritizer_Agent/1_Gene_PPI/                       PPI 边 (可选)
    <output>/GenePrioritizer_Agent/2_Gene_evidence/gene_rank.json    打分
    <output>/GenePrioritizer_Agent/3_Gene_Rank/
        stage2_final_ranking.csv                                     RRA 排名 (top-N 来源)

输出:
    <output>/Mechanism_Agent/
        00_literature/  文献检索 + LLM 筛选/摘要缓存 (每基因一 JSON + 合并摘要;
                        重跑/清空输出时自动保留, 免重检索; --no_literature 关闭)
        00_evidence/  证据图与方向线索 (可离线回查; 含 EV-LIT-<gene> 文献证据)
        01_generator/ 02_review/  生成/审计中间产物
        03_final/     directed_network.tsv + network_summary.json + 机制文本
        04_global/    (--global_synthesis 时的全局叙事; 基因表型方向预测
                      gene_direction_prediction_direct.csv 等产物)

分析流程: 先运行 mechanism_generator_rank_aware.py 生成机制调控网络与机制文本,
再运行 gene_direction_predict.py 做基因表型方向预测 (positive/negative/unknown,
结果写入 <output>/Mechanism_Agent/04_global/); --no_direction_predict 可关闭
方向预测步骤。

分析范围 (优先级从高到低, 三选一):
    --gene_ids G1,G2      显式基因清单
    --input_genes a.csv   单列基因 ID CSV (自动判断首行是否列名并跳过)
    --top_n N             stage2_final_ranking.csv 的 RRA 排名前 N (默认 20)

用法 (默认即本项目当前任务):
    python run_Mechanism_Agent.py                    # RRA 排名 top-20
    python run_Mechanism_Agent.py --top_n 50
    python run_Mechanism_Agent.py --input_genes my_genes.csv
    python run_Mechanism_Agent.py --gene_ids BnaC04G0050900ZS,BnaC01G0240100ZS
    python run_Mechanism_Agent.py --dry_run          # 0 LLM 调用, 只验证分批
    python run_Mechanism_Agent.py --no_literature    # 关闭文献检索/摘要扩展
    python run_Mechanism_Agent.py --no_direction_predict  # 关闭基因表型方向预测

文献扩展 (默认开启): 逐基因两条检索池——gene id/symbol 阶梯池 + 裸 symbol 池
(去物种约束并集去重, Europe PMC / PubMed / OpenAlex / Crossref 四源; 同 PMID/DOI
跨源归并 + 预印本->正式版合并, 同一工作只留一条), LLM 七布尔
筛选 (注释/同源 + GO+KEGG + 表型条件规则; 综述与主线表型无关论文一票否决;
表型证据分 direct=直接研究目标表型 / indirect=同类表型如其它真菌病害 /
                  none=纯机制或不同类表型, 一律不入选)
后总结成 EV-LIT-<gene> 可引用证据
(只支撑无向关联与 rationale; 方向边仍需管线内部独立线索)。基因 symbol 由
317 物种解析链给出 (本地 gene-info/ZS11 表 -> mygene/UniProt/KEGG 在线 GET 链,
严格校验拒收 locus 回显; --no_symbol_online 可关在线)。需外网可达上述 API。

前置条件: <output_name> 下需已有 BioTheme_Agent 与 GenePrioritizer_Agent 的
结果 (可先运行 run_BioTheme_Agent.py + run_GenePrioritizer_Agent.py)。

LLM 配置从 main/.env 读取 (GLM_* / BASE_URL / API_KEY / MODEL)，可用
--api_url / --api_key / --model 覆盖。表达方向扩展: run_pipeline 调度时自动
转发 InputParse_Agent 派生的 DE 表 (规范列名 gene/logFC/padj/baseMean);
独立运行时未指定 --deg_table → 自动发现 <output>/InputParse_Agent/ manifest
中的 DE 表, 无则关闭; --deg_table 传入 CSV 路径可显式启用, 传空串 "" 强制关闭。
"""

from __future__ import annotations

import argparse
import importlib.util
import json
import os
import subprocess
import sys
import time
from pathlib import Path
from typing import Any

# 避免 numpy(MKL)+torch 的 OpenMP duplicate-lib 崩溃；须在 import torch 之前设置。
os.environ.setdefault("KMP_DUPLICATE_LIB_OK", "TRUE")

ROOT_DIR = Path(__file__).resolve().parent
MAIN_DIR = ROOT_DIR / "main"
AGENT_SCRIPT = MAIN_DIR / "agents" / "Mechanism_Agent" / "mechanism_generator_rank_aware.py"
PREDICT_SCRIPT = MAIN_DIR / "agents" / "Mechanism_Agent" / "gene_direction_predict.py"

# Windows 控制台默认 GBK，中文/emoji 打印会触发 UnicodeEncodeError；统一成 UTF-8。
for _stream in (sys.stdout, sys.stderr):
    try:
        _stream.reconfigure(encoding="utf-8")
    except (AttributeError, ValueError):
        pass

from dotenv import load_dotenv

load_dotenv(MAIN_DIR / ".env")


def _load_agent_module():
    """按路径加载 agent 模块 (main/agents 非包, 且模块自带 .env 加载与默认值解析)。"""
    if not AGENT_SCRIPT.exists():
        raise FileNotFoundError(f"Mechanism Agent 脚本不存在: {AGENT_SCRIPT}")
    spec = importlib.util.spec_from_file_location("mechanism_generator_rank_aware", AGENT_SCRIPT)
    module = importlib.util.module_from_spec(spec)
    # 先注册再 exec: 模块顶层即读 .env / 建 DEFAULT_* 常量
    sys.modules["mechanism_generator_rank_aware"] = module
    spec.loader.exec_module(module)
    return module


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="独立运行 Mechanism Agent (机制调控网络 + 机制解释文本)"
    )
    # --- 基本参数 (默认值即本项目当前任务) ---
    parser.add_argument("--output_name", default="out/new",
                        help="分析输出根目录 (需已含 BioTheme/GenePrioritizer 结果)")
    parser.add_argument("--background", default="input/background.yaml",
                        help="实验背景 YAML/文本")
    parser.add_argument("--mechanism_dir", default="Mechanism_Agent",
                        help="本 agent 输出子目录 (默认 Mechanism_Agent, 镜像 main/agents/)")
    parser.add_argument("--no_clear_output", action="store_true",
                        help="保留 mechanism_dir 旧内容 (默认运行前清空, 保证单次运行一致)")
    # --- 分析范围 (优先级: gene_ids > input_genes > top_n/默认) ---
    parser.add_argument("--gene_ids", default=None,
                        help="逗号分隔的显式基因清单 (最高优先级)")
    parser.add_argument("--input_genes", default=None,
                        help="单列基因 ID CSV (自动判断首行是否列名并跳过)")
    parser.add_argument("--top_n", type=int, default=None,
                        help="取 RRA 排名 (stage2_final_ranking.csv) 前 N 个基因; 默认 20")
    parser.add_argument("--top_families", type=int, default=None,
                        help="取前 N 个基因家族的全部基因 (家族排名 = 家族内 final_score 总和)")
    # --- 分批与网络构建 ---
    parser.add_argument("--batch_size", type=int, default=15, help="每 LLM 批基因数")
    parser.add_argument("--batch_overlap", type=int, default=3, help="大连通分量的滑窗重叠")
    parser.add_argument("--max_genes", type=int, default=300, help="universe 基因数上限")
    parser.add_argument("--ppi_edge_min", type=float, default=0.5, help="PPI 建边分数阈值")
    parser.add_argument("--shared_theme_conf_min", type=float, default=0.75,
                        help="共主题建边的映射置信度阈值")
    parser.add_argument("--relation_mode", choices=["both", "pairs_only", "effects_only"],
                        default="both")
    parser.add_argument("--pair_evidence_max", type=int, default=None,
                        help="每 payload 基因对证据上限 (默认 agent 内置值)")
    parser.add_argument("--no_reduce_top_theme", action="store_true",
                        help="保留每基因全部主题 (默认只留最高置信度主题)")
    # --- 表达方向扩展 (DEG 表) ---
    parser.add_argument("--deg_table", default=None,
                        help="DEG 表 CSV (基因列+logFC 列, 启用表达方向扩展); "
                             "默认自动发现 InputParse_Agent 派生 DE 表 (无则关闭); "
                             "传空串 \"\" 强制关闭")
    parser.add_argument("--deg_label", action="append", default=None,
                        help="每份 DEG 表的标签 (默认 rep1/rep2/...)")
    parser.add_argument("--gene_id_col", default="gene", help="DEG 表基因列名 (默认 gene)")
    parser.add_argument("--logfc_col", default="combined_logFC",
                        help="logFC 列名 (默认 combined_logFC)")
    parser.add_argument("--padj_col", default="padj",
                        help="padj 列名 (列缺失时自动跳过显著性过滤)")
    parser.add_argument("--padj_max", type=float, default=0.05)
    parser.add_argument("--logfc_min", type=float, default=1.0,
                        help="低于此值的基因 expr_status 降级为 weak")
    parser.add_argument("--basemean_col", default="baseMean", help="表达量列名")
    # --- LLM 凭证与并发 ---
    parser.add_argument("--api_url", default=None, help="覆盖 main/.env BASE_URL")
    parser.add_argument("--api_key", default=None, help="覆盖 main/.env API_KEY")
    parser.add_argument("--model", default=None, help="覆盖 main/.env MODEL")
    parser.add_argument("--generator_api_url", default=None)
    parser.add_argument("--generator_api_key", default=None)
    parser.add_argument("--generator_model", default=None)
    parser.add_argument("--reviewer_api_url", default=None)
    parser.add_argument("--reviewer_api_key", default=None)
    parser.add_argument("--reviewer_model", default=None)
    parser.add_argument("--generator_workers", type=int, default=8)
    parser.add_argument("--reviewer_workers", type=int, default=8)
    parser.add_argument("--no_review", action="store_true", help="跳过独立审计")
    parser.add_argument("--thinking", action="store_true",
                        help="开启模型思维链 (默认关闭以保证确定性 JSON)")
    # --- 基因表型方向预测 (gene_direction_predict.py, 输出 04_global/) ---
    parser.add_argument("--no_direction_predict", action="store_true",
                        help="关闭基因表型方向预测步骤 (默认在机制网络生成后运行, "
                             "结果写入 <output>/Mechanism_Agent/04_global/)")
    parser.add_argument("--direction_llm_workers", type=int, default=6,
                        help="方向预测 LLM 并发线程数 (默认 6)")
    parser.add_argument("--direction_consistency_check", action="store_true",
                        help="方向预测: 打乱文献顺序重判一次, 方向不一致 -> unknown")
    parser.add_argument("--direction_model", default=None,
                        help="方向预测用的模型 (默认同 main/.env 的 GLM_MODEL_NAME)")
    # --- 其它 ---
    parser.add_argument("--dry_run", action="store_true",
                        help="只准备分批并打印计划 (0 LLM 调用)")
    parser.add_argument("--global_synthesis", action="store_true",
                        help="Pass 2: 跨模块全局叙事 (需 >=2 个模块)")
    parser.add_argument("--synthesis_model", default=None, help="全局综合模型 (默认同 --model)")
    # --- 文献扩展 (Europe PMC / PubMed / OpenAlex / Crossref 四源检索 + LLM 筛选/总结) ---
    parser.add_argument("--no_literature", action="store_false", dest="literature_enabled",
                        help="关闭文献检索/总结扩展 (默认开启; 关闭后行为与扩展前一致)")
    parser.add_argument("--literature_model", default=None,
                        help="文献总结用的模型 (默认同 --model)")
    parser.add_argument("--ncbi_api_key", default=None,
                        help="可选 NCBI api_key (E-utilities 限速 3/s -> 10/s)")
    parser.add_argument("--no_symbol_online", action="store_false", dest="symbol_online",
                        help="关闭基因 symbol 在线解析 (mygene/UniProt/KEGG GET 链; "
                             "默认开启, 仅本地 gene-info/ZS11 表无法定符号时才联网)")
    parser.add_argument("--lit_workers", type=int, default=4,
                        help="文献检索 + 总结的并发线程数 (默认 4)")
    return parser


# =========================================================
# 步骤级计时: 包装 stdout, 按 agent 的阶段标记行记录时间点
# =========================================================
# 行子串 -> 段起点名 (相邻时间点之差即该段耗时; --no_review 等缺段自动跳过)
_MECH_MARKS = {
    "Generator phase:": "1_generator",
    "Reviewer phase:": "2_reviewer",
    "Narrator phase:": "3_narrator_final",
}


class _StageTimingStdout:
    """透传 stdout; 行级匹配阶段标记行, 记录各段起点时间 (perf_counter)。"""

    def __init__(self, wrapped, marks: dict[str, str]):
        self._wrapped = wrapped
        self._marks = marks
        self._buf = ""
        self.events: dict[str, float] = {}  # 段名 -> 时间点

    def write(self, s):
        self._buf += s
        while "\n" in self._buf:
            line, self._buf = self._buf.split("\n", 1)
            for mark, name in self._marks.items():
                if mark in line and name not in self.events:
                    self.events[name] = time.perf_counter()
        return self._wrapped.write(s)

    def flush(self):
        return self._wrapped.flush()

    def __getattr__(self, item):  # encoding 等其余属性透传
        return getattr(self._wrapped, item)


def _emit_stage_timings(agent_dir: str, points: list[tuple[str, float]]) -> None:
    """points = [(段名, 段起点时间)] 按发生顺序; 相邻差为段时长, 末段到当前。"""
    now = time.perf_counter()
    for i, (name, t0) in enumerate(points):
        t1 = points[i + 1][1] if i + 1 < len(points) else now
        if t1 > t0:
            print(f"[timing] {agent_dir}/{name}\t{t1 - t0:.1f}")


def _run_direction_predict(args: argparse.Namespace, output_name: str,
                           deg_table: str | None = None) -> bool:
    """运行 gene_direction_predict.py 子进程 (结果写入 <output>/Mechanism_Agent/04_global/)。

    返回 True 表示成功运行/跳过, False 表示失败。"""
    if not PREDICT_SCRIPT.exists():
        print(f"[Mechanism_Agent] 方向预测脚本不存在, 跳过: {PREDICT_SCRIPT}")
        return True
    cmd = [
        sys.executable, str(PREDICT_SCRIPT),
        "--output_name", output_name,
        "--llm_workers", str(args.direction_llm_workers),
    ]
    if deg_table:
        cmd += ["--deg_table", deg_table]
    if args.direction_model:
        cmd += ["--model", args.direction_model]
    if args.direction_consistency_check:
        cmd.append("--consistency_check")
    print(f"\n[Mechanism_Agent] 运行基因表型方向预测: {' '.join(cmd)}", flush=True)
    t0 = time.perf_counter()
    proc = subprocess.run(cmd)
    elapsed = time.perf_counter() - t0
    if proc.returncode != 0:
        print(f"[Mechanism_Agent] 方向预测失败 (rc={proc.returncode}, "
              f"用时 {elapsed:.0f}s)", flush=True)
        return False
    print(f"[Mechanism_Agent] 方向预测完成, 用时 {elapsed:.0f}s "
          f"(结果: {Path(output_name) / 'Mechanism_Agent' / '04_global'})", flush=True)
    return True


def _manifest_de_table(output_name: str) -> Path | None:
    """从 InputParse_Agent manifest 发现派生的 DE 表 (expression 表不消费)。"""
    manifest = Path(output_name) / "InputParse_Agent" / "input_profile.json"
    if not manifest.is_file():
        return None
    try:
        obj = json.loads(manifest.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
        return None
    rel = (obj.get("outputs") or {}).get("de_table")
    path = Path(rel) if rel else None
    if path is not None and path.is_file():
        print(f"[Mechanism_Agent] 使用 InputParse_Agent 派生 DE 表: {path}")
        return path
    return None


def main() -> None:
    args = build_parser().parse_args()
    ag = _load_agent_module()

    # DEG 表: --deg_table 显式指定 (空串 "" 强制关闭) > 未指定时自动发现
    # InputParse 派生 DE 表; 只接 DE 表, 不消费表达量表 (表达水平不参与方向判断)。
    deg_tables: list[str] = []
    derived_de = None
    if args.deg_table is not None:
        if args.deg_table:
            deg_path = Path(args.deg_table)
            if deg_path.is_file():
                deg_tables.append(str(deg_path))
            else:
                print(f"[Mechanism_Agent] DEG 表不存在, 表达方向扩展停用: {args.deg_table}")
    else:
        derived_de = _manifest_de_table(args.output_name)
        if derived_de is not None:
            deg_tables.append(str(derived_de))

    # InputParse 派生表的规范列名: gene / logFC / padj / baseMean
    gene_id_col = "gene" if derived_de is not None else args.gene_id_col
    logfc_col = "logFC" if derived_de is not None else args.logfc_col
    padj_col = "padj" if derived_de is not None else args.padj_col
    basemean_col = "baseMean" if derived_de is not None else args.basemean_col

    config: dict[str, Any] = {
        "output_name": args.output_name,
        "background": args.background,
        "gene_ids": args.gene_ids,
        "input_genes": args.input_genes,
        "top_n": args.top_n,
        "top_families": args.top_families,
        "mechanism_dir": args.mechanism_dir,
        "clear_output": not args.no_clear_output,
        "batch_size": args.batch_size, "batch_overlap": args.batch_overlap,
        "ppi_edge_min": args.ppi_edge_min,
        "max_genes": args.max_genes,
        "relation_mode": args.relation_mode,
        "shared_theme_conf_min": args.shared_theme_conf_min,
        "pair_evidence_max": (args.pair_evidence_max
                              if args.pair_evidence_max is not None else ag.DEFAULT_PAIR_EVIDENCE_MAX),
        "reduce_top_theme": not args.no_reduce_top_theme,
        "evidence_top_k": None,
        "api_url": args.api_url, "api_key": args.api_key, "model": args.model,
        "generator_api_url": args.generator_api_url,
        "generator_api_key": args.generator_api_key,
        "generator_model": args.generator_model,
        "reviewer_api_url": args.reviewer_api_url,
        "reviewer_api_key": args.reviewer_api_key,
        "reviewer_model": args.reviewer_model,
        "generator_workers": args.generator_workers,
        "reviewer_workers": args.reviewer_workers,
        "no_review": args.no_review,
        "thinking_enabled": args.thinking,
        "deg_tables": deg_tables,
        "deg_labels": args.deg_label,
        "gene_id_col": gene_id_col,
        "logfc_col": logfc_col,
        "padj_col": padj_col,
        "padj_max": args.padj_max,
        "logfc_min": args.logfc_min,
        "basemean_col": basemean_col,
        "dry_run": args.dry_run,
        "global_synthesis": args.global_synthesis,
        "synthesis_model": args.synthesis_model,
        "literature_enabled": args.literature_enabled,
        "lit_workers": args.lit_workers,
        "literature_model": args.literature_model,
        "ncbi_api_key": args.ncbi_api_key,
        "symbol_online": args.symbol_online,
    }

    # agent 同进程运行, 其阶段行直接 print —— 换 stdout 收集时间点计各段耗时
    t_start = time.perf_counter()
    marker = _StageTimingStdout(sys.stdout, _MECH_MARKS)
    sys.stdout = marker
    try:
        result = ag.run_mechanism_gene_centric(config)
    finally:
        sys.stdout = marker._wrapped
    _emit_stage_timings(
        "Mechanism_Agent",
        [("0_prepare", t_start)] + [(n, marker.events[n]) for n in sorted(marker.events)],
    )

    print(f"\n[Mechanism_Agent] 完成 (output_base={config['output_name']})")
    mech = Path(config["output_name"]) / config["mechanism_dir"]
    final_dir = mech / "03_final"
    if result.get("dry_run"):
        print(f"  (dry-run: {result['n_batches']} batches, 0 LLM 调用; 记录在 {mech / 'batches'})")
        return
    print(f"  机制网络/文本 : {final_dir}")
    if final_dir.is_dir():
        for p in sorted(final_dir.iterdir()):
            print(f"    - {p.name}")
    print(f"  审计统计      : pass={result.get('n_pass')}, revise={result.get('n_revise')}, "
          f"edge claims={result.get('n_claims')}")

    # 第二步: 基因表型方向预测 (默认开启; --dry_run 或 --no_direction_predict 跳过)
    if args.dry_run:
        return
    if args.no_direction_predict:
        print("[Mechanism_Agent] 已跳过基因表型方向预测 (--no_direction_predict)")
        return
    if not _run_direction_predict(
            args, config["output_name"],
            deg_tables[0] if deg_tables else None):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
