#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""Run the BioTheme Agent (= 1_Enrich + 2_Themebuild + 3_Gene_annotate
+ 4_Evidence_map) independently.

四个阶段的编排+缓存驱动与分析函数同在 main/agents/BioTheme_Agent/ 下：
    1_Enrich/enrich_driver.py        编排: 主富集 + 定量 rescue (含两层缓存签名)
    1_Enrich/enrich.py               分析: Enrich 类
    2_Themebuild/thememiner_driver.py 编排: 签名缓存 + step1→2→3 串联
    2_Themebuild/step{1,2,3}_*.py    分析: kappa 聚类 / 核心 term / LLM 主题命名
    3_Gene_annotate/geneprofiler_driver.py 编排: 基因 ID 解析 + 功能注释
    3_Gene_annotate/gene_annotation.py     分析: GeneProfiler 类
    4_Evidence_map/evidence_map.py   分析: 三阶段基因-主题证据映射

数字开头的目录名无法用 import 语句书写，本脚本统一走 importlib
绝对点路径加载两个 driver，无需任何 sys.modules 别名。

用法（默认即本项目当前任务）:
    python run_BioTheme_Agent.py
    # 等价于
    python run_BioTheme_Agent.py \
      --input_genes input-clean-new/DEG__M_N_intersection_genes.csv \
      --output_name out/new \
      --species_id 3708 --genome_token ZS11.v0

输出布局 (镜像 main/agents/{BioTheme_Agent,GenePrioritizer_Agent}/ 的 <步骤> 目录):
    <output_name>/BioTheme_Agent/1_Enrich/        gokegg/ 主富集结果 + rescue_filter/
    <output_name>/BioTheme_Agent/2_Themebuild/    Thememiner.json (主题列表, evidence 兼容)
                                              + 01_term_table.csv / 02_core_terms.csv 等
    <output_name>/BioTheme_Agent/3_Gene_annotate/ GeneProfiler.json + ID 转换表
    <output_name>/BioTheme_Agent/4_Evidence_map/  三阶段基因-主题映射结果
agent 代码内部仍按旧目录名 (enrich_agent/ 等) 读写，运行期先 _adopt_legacy_layout
搬回旧名落盘，结束后 _publish_agent_layout 统一发布到新布局。

LLM 配置从 main/.env 读取 (BASE_URL / API_KEY / MODEL)，可用
--api_url / --api_key / --model 覆盖；无 key 时 step3 只写 prompt 并跳过命名。
"""

from __future__ import annotations

import argparse
import importlib
import os
import sys
import time
from pathlib import Path
from typing import Any

# 避免 numpy(MKL)+torch 的 OpenMP duplicate-lib 崩溃；须在 import torch 之前设置。
os.environ.setdefault("KMP_DUPLICATE_LIB_OK", "TRUE")

ROOT_DIR = Path(__file__).resolve().parent
MAIN_DIR = ROOT_DIR / "main"
# enrich.py 依赖 main/ 下的 go_enrich / agents 包;
# genome_resolver.py 现位于 main/utils/ (顶层 `from genome_resolver import ...` 兼容)
sys.path.insert(0, str(MAIN_DIR))
sys.path.insert(0, str(MAIN_DIR / "utils"))

# Windows 控制台默认 GBK，中文/emoji 打印会触发 UnicodeEncodeError；统一成 UTF-8。
for _stream in (sys.stdout, sys.stderr):
    try:
        _stream.reconfigure(encoding="utf-8")
    except (AttributeError, ValueError):
        pass

from dotenv import load_dotenv

load_dotenv(MAIN_DIR / ".env")


# =========================================================
# 输出目录布局: 旧目录名 <-> 镜像 main/agents/ 的新布局
# =========================================================
# 各驱动/分析脚本内部写死旧目录名 (enrich_agent/ 等)，且步骤间按旧名互相
# 衔接读取，不改动它们: 运行期先用旧名落盘，结束后统一搬进新布局，
# 下次运行前再搬回。
_STEP_DIR_MAP: list[tuple[str, str]] = [
    # (旧相对路径,            新相对路径)
    ("enrich_agent", "BioTheme_Agent/1_Enrich"),
    ("thememiner_agent", "BioTheme_Agent/2_Themebuild"),
    ("geneprofiler_agent", "BioTheme_Agent/3_Gene_annotate"),
    ("evidence_agent", "BioTheme_Agent/4_Evidence_map"),
    # ppi_api 属下游 GenePrioritizer 阶段的产物；列在此处仅为 standalone
    # 重跑时能把崩溃残留搬回/归位 (publish 按路径层数降序, ppi_api 先移出)。
    ("evidence_agent/ppi_api", "GenePrioritizer_Agent/1_Gene_PPI"),
]


def _move_merge(src: Path, dst: Path) -> None:
    """把 src 移到 dst; dst 已存在则逐项合并, 同名以 src (新结果) 为准。"""
    if not dst.exists():
        dst.parent.mkdir(parents=True, exist_ok=True)
        src.rename(dst)
        return
    if src.is_dir():
        dst.mkdir(parents=True, exist_ok=True)
        for child in list(src.iterdir()):
            _move_merge(child, dst / child.name)
        src.rmdir()
    else:
        src.replace(dst)


def _adopt_legacy_layout(output_base: Path) -> None:
    """运行前: 新布局已有结果而旧名缺失时搬回旧名 (驱动只认旧名, 供缓存续跑)。

    外层目录先恢复 (evidence_agent 先于其内的 ppi_api)，故按路径层数升序。"""
    for legacy_rel, new_rel in sorted(_STEP_DIR_MAP, key=lambda p: p[0].count("/")):
        legacy, new = output_base / legacy_rel, output_base / new_rel
        if new.is_dir() and not legacy.exists():
            _move_merge(new, legacy)
            print(f"[layout] 收编 {new_rel} -> {legacy_rel} (运行期兼容旧目录名)")


def _publish_agent_layout(output_base: Path) -> None:
    """运行后: 把旧名结果发布到镜像 main/agents/ 的新布局。

    嵌套的 ppi_api 先移出再移外层 evidence_agent，故按路径层数降序。"""
    for legacy_rel, new_rel in sorted(_STEP_DIR_MAP, key=lambda p: -p[0].count("/")):
        legacy = output_base / legacy_rel
        if legacy.exists():
            _move_merge(legacy, output_base / new_rel)
            print(f"[layout] 发布 {legacy_rel} -> {new_rel}")


def step3_gene_annotate(config: dict[str, Any]) -> dict[str, Any]:
    """3_Gene_annotate 驱动 (geneprofiler_driver.py)：基因 ID 解析 + 功能注释，
    产出 GeneProfiler.json 与 gene_id_conversion_map.csv (旧布局目录名
    geneprofiler_agent/, 运行后统一发布到新布局)。"""
    driver = importlib.import_module(
        "agents.BioTheme_Agent.3_Gene_annotate.geneprofiler_driver")
    return driver.run_geneprofiler(config)


def step4_evidence_map(config: dict[str, Any]) -> dict[str, Any]:
    """4_Evidence_map：三阶段基因-主题证据映射 (evidence_map.py)。

    其 main() 用 argparse 解析并改写模块级全局变量 (SIM_THRESHOLD /
    THEME_TEXT_MODE / ...)，故经 sys.argv 驱动；落盘旧布局目录名
    evidence_agent/, 运行后统一发布到新布局。"""
    output_base = config["output_name"]
    ag = importlib.import_module("agents.BioTheme_Agent.4_Evidence_map.evidence_map")

    argv: list[str] = ["evidence_map.py", "--output_dir", str(output_base)]
    # term_table 默认在 enrich_agent/ 下，而新流程写在 thememiner_agent/ —— 自动回退
    # (含发布后的新布局路径, 兼容未经 _adopt_legacy_layout 的直接调用)
    term_table = config.get("term_table")
    if not term_table:
        for sub in ("thememiner_agent", "BioTheme_Agent/2_Themebuild",
                    "enrich_agent", "BioTheme_Agent/1_Enrich"):
            candidate = Path(output_base) / sub / "01_term_table.csv"
            if candidate.is_file():
                term_table = str(candidate)
                break
    if term_table:
        argv += ["--term_table", term_table]
    if config.get("skip_planteome"):
        argv += ["--skip_planteome"]
    for opt, key in (
        ("--sim_threshold", "sim_threshold"),
        ("--theme_text_mode", "theme_text_mode"),
        ("--theme_conf_mode", "theme_conf_mode"),
        ("--experiment_context", "experiment_context"),
        ("--context_weight", "context_weight"),
        ("--encoder", "encoder"),
        ("--api_url", "api_url"),
        ("--api_key", "api_key"),
        ("--model", "model"),
    ):
        value = config.get(key)
        if value is not None:
            argv += [opt, str(value)]

    print(f"[4_Evidence_map] 调用 evidence_map.main(): {' '.join(argv)}")
    old_argv = sys.argv
    sys.argv = argv
    try:
        result = ag.main()
    finally:
        sys.argv = old_argv

    result = dict(result or {})
    result["output_base"] = str(output_base)
    result["evidence_dir"] = str(Path(output_base) / "evidence_agent")
    return result


def run_biotheme_agent(config: dict[str, Any]) -> dict[str, Any]:
    """顺序执行 1_Enrich → 2_Themebuild → 3_Gene_annotate → 4_Evidence_map，
    返回四个阶段的合并结果。"""
    # 数字开头目录无法用 import 语句书写，统一走 importlib 绝对点路径
    # (main/ 已在 sys.path)。enrich_driver 内部惰性导入 Enrich (torch)。
    enrich_driver = importlib.import_module("agents.BioTheme_Agent.1_Enrich.enrich_driver")
    thememiner_driver = importlib.import_module("agents.BioTheme_Agent.2_Themebuild.thememiner_driver")

    # --- 阶段 1: 1_Enrich (主富集 + 定量 rescue, 产出 go/kegg_sig_merged.json) ---
    t0 = time.perf_counter()
    enrich_result = enrich_driver.run_enrich(config)
    print(f"[timing] BioTheme_Agent/1_Enrich\t{time.perf_counter() - t0:.1f}")

    # --- 阶段 2: 2_Themebuild (默认直接读取 <output_name>/enrich_agent/rescue_filter/) ---
    t0 = time.perf_counter()
    theme_result = thememiner_driver.run_thememiner(config)
    print(f"[timing] BioTheme_Agent/2_Themebuild\t{time.perf_counter() - t0:.1f}")

    # --- 阶段 3: 3_Gene_annotate (基因 ID 解析 + 功能注释, 产出 GeneProfiler.json) ---
    t0 = time.perf_counter()
    annotate_result = step3_gene_annotate(config)
    print(f"[timing] BioTheme_Agent/3_Gene_annotate\t{time.perf_counter() - t0:.1f}")

    # --- 阶段 4: 4_Evidence_map (三阶段基因-主题证据映射, 消费主题+注释结果) ---
    t0 = time.perf_counter()
    evidence_result = step4_evidence_map(config)
    print(f"[timing] BioTheme_Agent/4_Evidence_map\t{time.perf_counter() - t0:.1f}")

    return {**enrich_result, **theme_result, **annotate_result, **evidence_result}


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="独立运行 BioTheme Agent (1_Enrich + 2_Themebuild)"
    )
    # --- 基本参数 (默认值即本项目当前任务) ---
    parser.add_argument(
        "--input_genes",
        default="input-clean-new/DEG__M_N_intersection_genes.csv",
        help="输入基因 CSV（单列，允许 gene 表头）",
    )
    parser.add_argument("--output_name", default="out/new", help="输出根目录")
    parser.add_argument("--species", default="bnapus")
    parser.add_argument("--species_id", default="3708")
    parser.add_argument(
        "--genome_token", default="ZS11.v0", help="参考基因组 token，例如 ZS11.v0 或 NCBI"
    )
    parser.add_argument(
        "--medcpt", default=str(MAIN_DIR / "embedding_model" / "medcpt")
    )
    # --- 1_Enrich: 富集后端 ---
    parser.add_argument("--gene_go_csv", default=None)
    parser.add_argument("--gene_id_csv", default=None)
    parser.add_argument("--kegg_pathway_csv", default=None)
    parser.add_argument("--use_local_go_db", choices=["true", "false"], default="true")
    parser.add_argument("--use_local_kegg_db", choices=["true", "false"], default=None)
    parser.add_argument(
        "--significance_threshold_method",
        choices=["fdr", "bonferroni", "g_SCS"],
        default="fdr",
    )
    parser.add_argument("--pval_threshold", type=float, default=0.05)
    # --- 1_Enrich: 定量 rescue 校准 ---
    parser.add_argument("--rescue_min_positive", type=int, default=8)
    parser.add_argument("--rescue_min_negative", type=int, default=8)
    parser.add_argument("--null_permutations", type=int, default=200)
    parser.add_argument("--rescue_random_seed", type=int, default=0)
    parser.add_argument("--rescue_q_threshold", type=float, default=0.05)
    parser.add_argument("--go_rescue_p_adjusted_min", type=float, default=0.05)
    parser.add_argument("--go_rescue_p_adjusted_max", type=float, default=0.25)
    parser.add_argument("--go_rescue_mica_ic_percentile", type=float, default=0.75)
    parser.add_argument("--go_rescue_min_lin_similarity", type=float, default=0.70)
    parser.add_argument("--go_rescue_min_shared_deg", type=int, default=3)
    parser.add_argument("--go_rescue_min_candidate_coverage", type=float, default=0.50)
    parser.add_argument("--go_rescue_overlap_q_threshold", type=float, default=0.05)
    # --- 2_Themebuild: 输入覆盖与 LLM 凭证 ---
    parser.add_argument("--go_terms", default=None, help="go_sig_merged.json 路径（默认自动衔接阶段 1）")
    parser.add_argument("--kegg_terms", default=None, help="kegg_sig_merged.json 路径")
    parser.add_argument("--n_input_genes", type=int, default=None, help="显式指定输入基因数")
    parser.add_argument("--api_url", default=None, help="覆盖 main/.env BASE_URL")
    parser.add_argument("--api_key", default=None, help="覆盖 main/.env API_KEY")
    parser.add_argument("--model", default=None, help="覆盖 main/.env MODEL")
    # --- 2_Themebuild: step1 kappa 聚类 ---
    parser.add_argument("--resolution", type=float, default=1.0,
                        help="step1 Louvain 分辨率，越大模块越多 (默认 1.0)")
    parser.add_argument("--kappa_edge", type=float, default=0.30,
                        help="step1 kappa 建边阈值 (默认 0.30)")
    parser.add_argument("--q_split_threshold", type=float, default=0.35,
                        help="step1 递归细分子图模块度阈值，超过才拆 (默认 0.35)")
    parser.add_argument("--min_intersection", type=int, default=3,
                        help="step1 term 命中基因数下限 (默认 3)")
    parser.add_argument("--max_term_size", type=int, default=2000,
                        help="step1 term 背景大小上限，剔除超宽泛 term (默认 2000)")
    # --- 2_Themebuild: step2 核心 term 去冗余 ---
    parser.add_argument("--kappa_redundant", type=float, default=0.50,
                        help="step2 模块内判定冗余的 kappa 阈值 (默认 0.50)")
    parser.add_argument("--n_core_max", type=int, default=5,
                        help="step2 每模块保留的核心 term 上限 (默认 5)")
    # --- 2_Themebuild: step3 LLM 主题命名分批并发 (None = agent 内置默认) ---
    parser.add_argument("--llm_batch_min_modules", type=int, default=None)
    parser.add_argument("--llm_batch_size", type=int, default=None)
    parser.add_argument("--llm_batch_workers", type=int, default=None)
    parser.add_argument("--llm_dedup_max_rounds", type=int, default=None)
    # --- 3_Gene_annotate: 注释数据目录 ---
    parser.add_argument("--gokegg_dir", default=str(MAIN_DIR / "species" / "gokegg"))
    parser.add_argument("--gene_info_dir", default=str(MAIN_DIR / "species" / "gene-info"))
    parser.add_argument("--id_xref_dir", default=str(MAIN_DIR / "species" / "id_xref"))
    parser.add_argument("--species_ref_csv",
                        default=str(MAIN_DIR / "species" / "species_reference_genomes.csv"))
    # --- 4_Evidence_map 可调参数 ---
    parser.add_argument("--skip_planteome", action="store_true",
                        help="4_Evidence_map 跳过 Planteome API 查询")
    parser.add_argument("--term_table", default=None,
                        help="01_term_table.csv 路径（默认自动找 thememiner_agent/）")
    parser.add_argument("--sim_threshold", type=float, default=None, help="Stage2 语义阈值")
    parser.add_argument("--theme_text_mode", choices=["name", "anchors", "both"], default=None,
                        help="主题锚点文本来源（默认 anchors）")
    parser.add_argument("--theme_conf_mode", choices=["mean", "context"], default=None,
                        help="主题置信度算法（默认 mean; 给 --experiment_context 时默认 context）")
    parser.add_argument("--experiment_context", default=None, help="实验背景描述（启用 context 置信度）")
    parser.add_argument("--context_weight", type=float, default=None)
    parser.add_argument("--encoder", choices=["auto", "medcpt", "lexical"], default=None)
    return parser


def main() -> None:
    config = vars(build_parser().parse_args())
    # 与 enrich_driver.main 相同的布尔归一化
    config["use_local_go_db"] = config["use_local_go_db"] == "true"
    if config["use_local_kegg_db"] is not None:
        config["use_local_kegg_db"] = config["use_local_kegg_db"] == "true"

    output_base = Path(config["output_name"])

    # 运行期兼容: 驱动内部只认旧目录名, 先把新布局结果搬回旧名
    _adopt_legacy_layout(output_base)

    result = run_biotheme_agent(config)

    # 统一发布到镜像 main/agents/BioTheme_Agent/ 的新布局
    _publish_agent_layout(output_base)

    print(f"[BioTheme_Agent] 完成 (output_base={result.get('output_base', output_base)})")
    bt_out = output_base / "BioTheme_Agent"
    print(f"  1_Enrich       : {bt_out / '1_Enrich'}")
    theme_note = "" if result.get("thememiner_path") else "  (skipped: no GO/KEGG terms)"
    print(f"  2_Themebuild   : {bt_out / '2_Themebuild'}{theme_note}")
    print(f"  3_Gene_annotate: {bt_out / '3_Gene_annotate'}")
    print(f"  4_Evidence_map : {bt_out / '4_Evidence_map'}")


if __name__ == "__main__":
    main()
