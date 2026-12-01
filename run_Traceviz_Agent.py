#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""Run the Traceviz Agent (基因溯源可解释网络 HTML) independently.

调用重组后的 main/agents/Traceviz_Agent/build_trace_network.py，从一次 pipeline
运行的产物构建单个自包含离线 HTML 的基因溯源网络 (Gene Provenance Network)：
以 RRA 排名基因为起点，把 final_score 分量、主题 (theme)、GO/KEGG 条目组、
GeneProfiler 证据、PPI 伙伴、Mechanism 机制边与 LLM 解释组织成可交互的
ECharts 网络 (file:// 直接打开、无任何外链)。

输入 (新布局优先, 旧编号/扁平旧名自动回退; 由 data_loading.resolve 处理):
    <output>/BioTheme_Agent/{1_Enrich,2_Themebuild,3_Gene_annotate,4_Evidence_map}/
    <output>/GenePrioritizer_Agent/2_Gene_evidence/gene_rank.json    网络骨架起点
    <output>/GenePrioritizer_Agent/3_Gene_Rank/stage2_final_ranking.csv  RRA 排名
    <output>/GenePrioritizer_Agent/1_Gene_PPI/                       PPI 边 (可选)
    <output>/Mechanism_Agent/03_final/                               机制边 (可选)

输出:
    <output>/Traceviz_Agent/
        trace_network.html   数据 + ECharts + LLM 解释全内嵌 (典型 1~10 MB)
        llm_cache.json       LLM 解释缓存 (内容哈希, 重跑只增量补算)
        build_meta.json      构建元信息 (含 provenance 审计段)

用法 (默认即本项目当前任务):
    python run_Traceviz_Agent.py                     # out/new, Top-20, LLM 解释前 20 基因
    python run_Traceviz_Agent.py --top 50 --llm_genes 50
    python run_Traceviz_Agent.py --no_llm            # 纯确定性构建 (0 LLM 调用)
    python run_Traceviz_Agent.py --llm_cache_only    # 只回放已有缓存, 不发起调用

前置条件: <output_name> 下需已有 BioTheme_Agent 与 GenePrioritizer_Agent 的结果
(可先运行 run_BioTheme_Agent.py + run_GenePrioritizer_Agent.py; Mechanism_Agent
输出可选, 缺失时机制边不并入溯源网络)。

LLM 配置从 main/.env 读取 (GLM_BASE_URL / GLM_API_KEY / GLM_MODEL_NAME;
旧键 BASE_URL / API_KEY / MODEL 回退)，GLM_THINKING 控制思维链。缺 key 时
LLM 阶段自动跳过 (不报错), 仍产出确定性网络。
"""

from __future__ import annotations

import argparse
import importlib.util
import os
import sys
import time
from pathlib import Path

# 避免 numpy(MKL)+torch 的 OpenMP duplicate-lib 崩溃；须在 import torch 之前设置。
os.environ.setdefault("KMP_DUPLICATE_LIB_OK", "TRUE")

ROOT_DIR = Path(__file__).resolve().parent
MAIN_DIR = ROOT_DIR / "main"
AGENT_DIR = MAIN_DIR / "agents" / "Traceviz_Agent"
AGENT_SCRIPT = AGENT_DIR / "build_trace_network.py"

# build_trace_network.py 以平级模块名导入同目录模块 (from data_loading import ...)，
# 故须先把 agent 目录插入 sys.path 才能按路径加载。
sys.path.insert(0, str(AGENT_DIR))

# Windows 控制台默认 GBK，中文/emoji 打印会触发 UnicodeEncodeError；统一成 UTF-8。
for _stream in (sys.stdout, sys.stderr):
    try:
        _stream.reconfigure(encoding="utf-8")
    except (AttributeError, ValueError):
        pass

from dotenv import load_dotenv

load_dotenv(MAIN_DIR / ".env")


def _load_agent_module():
    """按路径加载 agent 模块并注册进 sys.modules (agent 目录已在 sys.path 中)。"""
    if not AGENT_SCRIPT.exists():
        raise FileNotFoundError(f"Traceviz Agent 脚本不存在: {AGENT_SCRIPT}")
    spec = importlib.util.spec_from_file_location("build_trace_network", AGENT_SCRIPT)
    module = importlib.util.module_from_spec(spec)
    # 先注册再 exec: 模块顶层即以平级模块名 import 同目录模块
    sys.modules["build_trace_network"] = module
    spec.loader.exec_module(module)
    return module


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="独立运行 Traceviz Agent (基因溯源可解释网络 HTML)"
    )
    # --- 基本参数 (默认值即本项目当前任务) ---
    parser.add_argument("--output_name", default="out/new",
                        help="分析输出根目录 (需已含 BioTheme/GenePrioritizer 结果)")
    parser.add_argument("--top", type=int, default=20,
                        help="HTML 默认 Top-N 基因数 (可选 10/20/50/-1 全部)")
    # --- LLM 解释 (阶段 3) ---
    parser.add_argument("--no_llm", action="store_true",
                        help="跳过 LLM 解释阶段 (不动缓存)")
    parser.add_argument("--llm_cache_only", action="store_true",
                        help="只回放已有 llm_cache, 不发起任何 LLM 调用")
    parser.add_argument("--llm_genes", type=int, default=20,
                        help="基因级 LLM 解释数量 (按 RRA 排名, 默认 20)")
    # --- 构建选项 ---
    parser.add_argument("--skip_checks", action="store_true",
                        help="跳过 verify_bundle 自检")
    parser.add_argument("--refresh_echarts", action="store_true",
                        help="强制重新下载 echarts.min.js (默认用 vendor/ 缓存)")
    parser.add_argument("--open", action="store_true",
                        help="构建完成后用浏览器打开 HTML")
    parser.add_argument("--mechanism_dir", default=None,
                        help="机制结果目录名 (相对数据集根, 默认 Mechanism_Agent; "
                             "可指向 mechanism_new 等另一份机制输出)")
    parser.add_argument("--out_dir", default=None,
                        help="输出目录 (默认 <output_name>/Traceviz_Agent; "
                             "可指向另一份结果目录)")
    return parser


def build_agent_argv(args: argparse.Namespace) -> list[str]:
    """把 runner 参数翻译成 build_trace_network.py 的 CLI argv。"""
    argv = [
        str(AGENT_SCRIPT),
        "--dataset", args.output_name,
        "--top", str(args.top),
        "--llm-genes", str(args.llm_genes),
    ]
    if args.no_llm:
        argv.append("--no-llm")
    if args.llm_cache_only:
        argv.append("--llm-cache-only")
    if args.skip_checks:
        argv.append("--skip-checks")
    if args.refresh_echarts:
        argv.append("--refresh-echarts")
    if args.open:
        argv.append("--open")
    if args.mechanism_dir:
        argv += ["--mechanism-dir", args.mechanism_dir]
    if args.out_dir:
        argv += ["--out-dir", args.out_dir]
    return argv


# =========================================================
# 步骤级计时: 包装 stdout, 按 agent 的阶段标记行记录时间点
# =========================================================
# 行子串 -> 段起点名 (相邻时间点之差即该段耗时; --no_llm 等缺段自动跳过)
# 说明: 标记行均在对应阶段「结束后」打印, 故值取下一段的起点名,
# 使 0_load_dataset → 1_build_graph → 2_llm_explain → 3_checks_render 各自的
# 时间窗正好覆盖对应工作。
_TRACE_MARKS = {
    "加载完成": "1_build_graph",
    "图构建": "2_llm_explain",
    "LLM: ": "3_checks_render",       # 命中 "[traceviz] LLM: 新生成/缓存复用 ..."
    "跳过 LLM 阶段": "3_checks_render",  # 命中 "--no-llm：跳过 LLM 阶段"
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


def main() -> None:
    args = build_parser().parse_args()
    ag = _load_agent_module()

    argv = build_agent_argv(args)
    print(f"[Traceviz_Agent] 调用 build_trace_network.main(): {' '.join(argv)}")

    # agent 同进程运行, 其阶段行直接 print —— 换 stdout 收集时间点计各段耗时
    t_start = time.perf_counter()
    marker = _StageTimingStdout(sys.stdout, _TRACE_MARKS)
    sys.stdout = marker
    old_argv = sys.argv
    sys.argv = argv
    try:
        ag.main()
    finally:
        sys.argv = old_argv
        sys.stdout = marker._wrapped
    _emit_stage_timings(
        "Traceviz_Agent",
        [("0_load_dataset", t_start)] + [(n, marker.events[n]) for n in sorted(marker.events)],
    )

    out_dir = Path(args.out_dir) if args.out_dir else Path(args.output_name) / "Traceviz_Agent"
    html = out_dir / "trace_network.html"
    print(f"\n[Traceviz_Agent] 完成 (output={args.output_name})")
    print(f"  溯源网络 HTML : {html}")
    if html.is_file():
        print(f"  大小          : {html.stat().st_size / 1e6:.2f} MB")
    for extra in ("build_meta.json", "llm_cache.json"):
        p = out_dir / extra
        if p.is_file():
            print(f"  {extra:<13}: {p}")


if __name__ == "__main__":
    main()
