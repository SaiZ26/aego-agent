#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""Run the GenePrioritizer Agent (3 ordered steps) independently.

运行重组后的 main/agents/GenePrioritizer_Agent/ 下按序编号的 3 个步骤子目录
（各步骤的编排驱动与分析函数同目录存放，如 1_Gene_PPI/run_theme_ppi.py +
build_ppi_features.py；基因注释与证据映射两步已并入 BioTheme_Agent，由
run_BioTheme_Agent.py 编排）：

    1_Gene_PPI        外部 PPI API 全对全预测 + 特征压缩
    2_Gene_evidence   确定性两因子打分 (原 Geneprioritizer)
    3_Gene_Rank       RRA 多信号排序 (DE 表/网络边表缺失时自动降级为可用信号子集)

用法（默认即本项目当前任务）:
    python run_GenePrioritizer_Agent.py
    # 等价于
    python run_GenePrioritizer_Agent.py \
      --background input-clean-new/background.yaml \
      --output_name out/new \
      --species_id 3708 --genome_token ZS11.v0 --species bnapus

输出布局 (镜像 main/agents/ 的 <Agent>/<步骤> 目录):
    <output_name>/BioTheme_Agent/{1_Enrich, 2_Themebuild, 3_Gene_annotate,
        4_Evidence_map}/                              (run_BioTheme_Agent.py 产出)
    <output_name>/GenePrioritizer_Agent/{1_Gene_PPI, 2_Gene_evidence,
        3_Gene_Rank}/
agent 代码内部仍按旧目录名 (evidence_agent/ 等) 读写且互相衔接，故运行期
先 _adopt_legacy_layout 搬回旧名落盘，结束后 _publish_agent_layout 统一发布。

前置条件: <output_name> 下需已有 BioTheme_Agent 的输出 (新布局 BioTheme_Agent/
或旧名 thememiner_agent/ + enrich_agent/ 皆可，运行前会自动归位)，可先运行
run_BioTheme_Agent.py 生成。

LLM 配置从 main/.env 读取 (GLM_* / BASE_URL / API_KEY / MODEL)，
可用 --api_url / --api_key / --model 覆盖。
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
AGENT_DIR = MAIN_DIR / "agents" / "GenePrioritizer_Agent"
# 步骤模块依赖 main/ 下的 go_enrich 等;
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


def _env(key: str, default: str = "") -> str:
    """读取 main/.env 配置项（兼容带引号/首尾空白）。"""
    val = os.environ.get(key)
    return val.strip().strip('"').strip("'") if val else default


def _load_step_module(step_dir: str, filename: str, module_name: str):
    """按路径加载步骤模块（目录名以数字开头，无法用 import 语句书写）。"""
    path = AGENT_DIR / step_dir / filename
    if not path.exists():
        raise FileNotFoundError(f"GenePrioritizer Agent 步骤模块不存在: {path}")
    spec = importlib.util.spec_from_file_location(module_name, path)
    module = importlib.util.module_from_spec(spec)
    # 先注册再 exec: 模块体内 dataclass 等机制会经 sys.modules[__name__] 解析注解
    sys.modules[module_name] = module
    spec.loader.exec_module(module)
    return module


# =========================================================
# 输出目录布局: 旧目录名 <-> 镜像 main/agents/ 的 <Agent>/<步骤> 新布局
# =========================================================
# agent 代码内部写死旧目录名 (evidence_agent/ 等) 且跨步骤按旧名互相衔接读取，
# 不改动它们: 运行期先用旧名落盘，结束后统一搬进新布局，下次运行前再搬回。
# BioTheme 各步 (enrich/thememiner/geneprofiler/evidence) 的映射也列在此处:
# 本 agent 读取其产物时需先收编回旧名。
_STEP_DIR_MAP: list[tuple[str, str]] = [
    # (旧相对路径,                        新相对路径)
    ("enrich_agent", "BioTheme_Agent/1_Enrich"),
    ("thememiner_agent", "BioTheme_Agent/2_Themebuild"),
    ("evidence_agent", "BioTheme_Agent/4_Evidence_map"),
    ("evidence_agent/ppi_api", "GenePrioritizer_Agent/1_Gene_PPI"),
    ("geneprioritizer_agent", "GenePrioritizer_Agent/2_Gene_evidence"),
    ("gene_rank_agent", "GenePrioritizer_Agent/3_Gene_Rank"),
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
    """运行前: 新布局已有结果而旧名缺失时搬回旧名 (agent 只认旧名, 供续跑/衔接)。

    外层目录先恢复 (evidence_agent 先于其内的 ppi_api)，故按路径层数升序。"""
    for legacy_rel, new_rel in sorted(_STEP_DIR_MAP, key=lambda p: p[0].count("/")):
        legacy, new = output_base / legacy_rel, output_base / new_rel
        if new.is_dir() and not legacy.exists():
            _move_merge(new, legacy)
            print(f"[layout] 收编 {new_rel} -> {legacy_rel} (运行期兼容旧目录名)")


def _publish_agent_layout(output_base: Path) -> None:
    """运行后: 把旧名结果发布到镜像 main/agents/ 的 <Agent>/<步骤> 新布局。

    嵌套的 ppi_api 先移出再移外层 evidence_agent，故按路径层数降序。"""
    for legacy_rel, new_rel in sorted(_STEP_DIR_MAP, key=lambda p: -p[0].count("/")):
        legacy = output_base / legacy_rel
        if legacy.exists():
            _move_merge(legacy, output_base / new_rel)
            print(f"[layout] 发布 {legacy_rel} -> {new_rel}")


# =========================================================
# Step 1: 1_Gene_PPI — 外部 PPI API 预测 + 每基因特征压缩
# =========================================================
def step1_gene_ppi(config: dict[str, Any]) -> dict[str, Any]:
    """run_theme_ppi.py 对每个主题的 mapped gene 全对全预测（脚本自带
    checkpoint 续跑），build_ppi_features.py 把边表压缩为 ppi_gene_features.json。
    走外部 PPI API，主题多时耗时以小时计，可用 --skip_ppi 跳过。"""
    output_base = config["output_name"]
    ppi_scripts = AGENT_DIR / "1_Gene_PPI"

    cmd = [
        sys.executable, str(ppi_scripts / "run_theme_ppi.py"),
        "--output-base", str(output_base), "--all-themes",
        "--species", str(config.get("ppi_species", "bnapus")),
        "--version", str(config.get("ppi_version", "ZS11.v0")),
        "--large-request-mode", str(config.get("ppi_large_request_mode", "async")),
        "--max-wait", str(config.get("ppi_max_wait", 7200)),
    ]
    if config.get("ppi_dry_run"):
        cmd.append("--dry-run")
    print(f"[1_Gene_PPI] {' '.join(cmd)}")
    subprocess.run(cmd, check=True, cwd=str(ROOT_DIR))

    if config.get("ppi_dry_run"):
        return {"ppi_dir": str(Path(output_base) / "evidence_agent" / "ppi_api"),
                "dry_run": True}

    build_cmd = [
        sys.executable, str(ppi_scripts / "build_ppi_features.py"),
        "--output-dir", str(output_base),
    ]
    print(f"[1_Gene_PPI] {' '.join(build_cmd)}")
    subprocess.run(build_cmd, check=True, cwd=str(ROOT_DIR))
    return {
        "ppi_dir": str(Path(output_base) / "evidence_agent" / "ppi_api"),
        "ppi_features": str(Path(output_base) / "geneprioritizer_agent" / "ppi_gene_features.json"),
    }


# =========================================================
# Step 2: 2_Gene_evidence — 确定性两因子打分
# =========================================================
def _check_background(config: dict[str, Any]) -> Path | None:
    """前置检查: 表型背景文件是否存在。

    存在 → 两因子打分 (gene_relevance + theme_evidence);
    缺失 → 不传 --background, agent 降级为只生成 theme_evidence 打分。"""
    background = config.get("background")
    if background and Path(background).is_file():
        return Path(background)
    print(f"[2_Gene_evidence] 前置检查: 背景表型文件不存在 ({background or '未指定'})")
    print("                   → 降级模式: 只生成 theme 打分 (theme_evidence), "
          "gene_relevance 不参与")
    return None


def step2_gene_evidence(config: dict[str, Any]) -> dict[str, Any]:
    """复用 agent 自身 argparse + run()（与原 run_geneprioritizer.py 同款）。
    默认 --no_reason（纯确定性排名）；--reason 开启需 LLM 凭证。"""
    output_base = config["output_name"]
    ag = _load_step_module("2_Gene_evidence", "evidence_score.py", "evidence_score_impl")

    argv = [
        "--output_dir", str(output_base),
        "--medcpt", str(config.get("medcpt") or MAIN_DIR / "embedding_model" / "medcpt"),
        "--top_k", str(config.get("top_k", 50)),
    ]
    background = _check_background(config)
    if background is not None:
        argv += ["--background", str(background)]
    # 基因注释 embedding 缓存: 命中即跳过 MedCPT 编码 (不改打分)
    cache_dir = MAIN_DIR / "species" / "gene_rank_embedding_cache"
    gene_emb_cache = config.get("gene_emb_cache")
    if not gene_emb_cache:
        for token in (config.get("genome_token"), None):
            candidate = cache_dir / f"{config.get('species_id')}{f'_{token}' if token else ''}.npz"
            if candidate.is_file():
                gene_emb_cache = candidate
                break
    if gene_emb_cache:
        argv += ["--gene_emb_cache", str(gene_emb_cache)]

    # LLM 推荐理由: 默认跳过; --reason 开启时凭证走 CLI > main/.env 的 GLM_*
    if config.get("reason"):
        api_url = config.get("api_url") or _env("GLM_BASE_URL") or _env("BASE_URL")
        api_key = config.get("api_key") or _env("GLM_API_KEY") or _env("API_KEY")
        reason_model = config.get("reason_model") or _env("GLM_MODEL_NAME") or _env("MODEL")
        if not (api_url and api_key and reason_model):
            raise RuntimeError("开启 --reason 需配置 LLM 凭证，请在 main/.env 设置 GLM_* 变量")
        argv += ["--api_url", api_url, "--api_key", api_key, "--reason_model", reason_model]
    else:
        argv.append("--no_reason")

    args = ag.parse_args(argv)
    result = ag.run(args) or {}
    result.setdefault("output_base", str(output_base))
    result.setdefault("gp_dir", str(Path(output_base) / "geneprioritizer_agent"))
    return result


# =========================================================
# Step 3: 3_Gene_Rank — RRA 多信号排序 (scheme 3)
# =========================================================
def _manifest_signal_tables(output_base: Path) -> tuple[Path | None, Path | None]:
    """读取 InputParse_Agent manifest (新/旧布局), 返回 (de_table, expression_table)。

    runner 独立运行时由 run_pipeline 把 manifest 副本发布到
    <output_name>/InputParse_Agent/input_profile.json; 直接调用时也可指向
    输入目录下的 <stem>.parsed/input_profile.json (从 manifest 的 genes_csv 定位)。
    """
    candidates = [Path(output_base) / "InputParse_Agent" / "input_profile.json"]
    genes_csv = Path(output_base) / "InputParse_Agent" / "genes.csv"
    if genes_csv.is_file():
        candidates.append(genes_csv.parent / "input_profile.json")
    for manifest in candidates:
        if not manifest.is_file():
            continue
        try:
            obj = json.loads(manifest.read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError):
            continue
        out = obj.get("outputs", {})
        de = Path(out["de_table"]) if out.get("de_table") else None
        expr = Path(out["expression_table"]) if out.get("expression_table") else None
        return (de if de and de.is_file() else None,
                expr if expr and expr.is_file() else None)
    return None, None


def _resolve_de_table(config: dict[str, Any], output_base: Path) -> Path | None:
    """前置检查: DE 差异基因分析结果 (含 logFC) / InputParse 表达量表。

    查找顺序: --de_table 显式指定 (不存在视同缺失) > InputParse_Agent manifest
    的 de_table > 其 expression_table (无 logFC, 按 expression 列排名) >
    项目默认 input-clean-new/merged_DE_results_final_DEG.csv > 旧布局候选。
    缺失 → expression 腿不参与 RRA。"""
    if config.get("de_table") is not None:
        # 显式指定: 非空用该路径; 空串 "" 表示显式禁用表达腿
        path = Path(config["de_table"])
        return path if path.is_file() else None
    de_from_manifest, expr_from_manifest = _manifest_signal_tables(output_base)
    if de_from_manifest is not None:
        return de_from_manifest
    if expr_from_manifest is not None:
        print("[3_Gene_Rank] InputParse_Agent 提供表达量表 (无 logFC, "
              "按 expression 列排名) → expression 腿参与 RRA")
        return expr_from_manifest
    candidates = [ROOT_DIR / "input-clean-new" / "merged_DE_results_final_DEG.csv"]
    for rel in ("merged_DE_results_final_DEG.csv", "merged_M_N_vs_CK_final_DEG.csv"):
        candidates += [base / rel for base in (output_base, *output_base.parents[:3])]
    return next((c for c in candidates if c.is_file()), None)


def _resolve_network(config: dict[str, Any], output_base: Path) -> Path | None:
    """前置检查: 网络边表 (network 腿来源, 优先用 step1 的 PPI 边表)。

    查找顺序: --network 显式指定 > step1 PPI 聚合边表 (all_themes) >
    旧布局 directed_network*.tsv 候选。缺失 → network 腿不参与 RRA。"""
    if config.get("network"):
        path = Path(config["network"])
        return path if path.is_file() else None
    ppi_candidates = [
        output_base / "evidence_agent" / "ppi_api" / "all_themes" / "all_themes_ppi_edges.tsv",
        output_base / "GenePrioritizer_Agent" / "1_Gene_PPI" / "all_themes" / "all_themes_ppi_edges.tsv",
    ]
    ppi_all = next((p for p in ppi_candidates if p.is_file()), None)
    if ppi_all is not None:
        return ppi_all
    for rel in ("old-plot/directed_network.tsv", "directed_network.tsv",
                "directed_network_all.tsv"):
        hit = next((base / rel for base in (output_base, *output_base.parents[:3])
                    if (base / rel).is_file()), None)
        if hit is not None:
            return hit
    return None


def step3_gene_rank(config: dict[str, Any]) -> dict[str, Any]:
    """网络度排序 + 证据/网络/表达 RRA 聚合 (可用腿动态组合)。

    前置检查: gene_rank.json (step2 产物) 必需; DE 差异表缺失 → 只用
    ppi(network)+evidence 打分; 网络边表也缺失 → 仅 evidence 腿。"""
    output_base = Path(config["output_name"])
    rank_json = output_base / "geneprioritizer_agent" / "gene_rank.json"
    if not rank_json.is_file():
        # 直接调用 step3 (未经 main 的 _adopt_legacy_layout) 时从新布局取回
        new_json = output_base / "GenePrioritizer_Agent" / "2_Gene_evidence" / "gene_rank.json"
        if new_json.is_file():
            rank_json.parent.mkdir(parents=True, exist_ok=True)
            new_json.rename(rank_json)
        else:
            print(f"[3_Gene_Rank] 跳过 —— 缺少 {rank_json} (请先运行 step 2)")
            return {"skipped_reason": "no_gene_rank"}

    # --- 前置检查: DE 表与网络边表 ---
    de_table = _resolve_de_table(config, output_base)
    network = _resolve_network(config, output_base)
    legs = ["evidence"] + (["ppi(network)"] if network else []) \
        + (["expression"] if de_table else [])
    print(f"[3_Gene_Rank] 前置检查: 参与聚合的打分腿 -> {' + '.join(legs)}")
    if de_table is None:
        print("               DE 差异表 (含 logFC) 缺失 → 只用 ppi + evidence 打分, "
              "expression 腿不参与 (rank_expression 列留空)")
    if network is None:
        print("               网络边表缺失 (未跑 PPI 且无 directed_network*.tsv) → "
              "network 腿不参与; 可先运行 step1 或用 --network 指定")

    # gene_rank.py 仍按旧名 v2f_io 导入同目录工具模块（重组时已改名 utils.py），
    # 先加载 utils.py 并注册为 v2f_io，使 import 命中 sys.modules 缓存。
    utils_mod = _load_step_module("3_Gene_Rank", "utils.py", "v2f_io")
    sys.modules["v2f_io"] = utils_mod
    ag = _load_step_module("3_Gene_Rank", "gene_rank.py", "gene_rank_impl")
    out_dir = output_base / "gene_rank_agent"
    argv = ["gene_rank.py", "--data-root", str(output_base), "--output-dir", str(out_dir)]
    if de_table is not None:
        argv += ["--de-table", str(de_table)]
    if network is not None:
        argv += ["--network", str(network)]
    if config.get("gene_rank_directed"):
        argv.append("--directed")
    if config.get("gene_rank_top_n") is not None:
        argv += ["--top-n", str(config["gene_rank_top_n"])]

    print(f"[3_Gene_Rank] 调用 gene_rank.main(): {' '.join(argv)}")
    old_argv = sys.argv
    sys.argv = argv
    try:
        ag.main()
    finally:
        sys.argv = old_argv
    return {
        "scheme3_dir": str(out_dir),
        "stage2_ranking": str(out_dir / "stage2_final_ranking.csv"),
        "legs": legs,
        "de_table": str(de_table) if de_table else None,
        "network": str(network) if network else None,
    }


# =========================================================
# 主流程
# =========================================================
def run_geneprioritizer_agent(config: dict[str, Any]) -> dict[str, Any]:
    """按子目录序号顺序执行 3 个步骤，返回各步结果合并。

    每步打印 `[timing] <Agent>/<步骤> <秒>` 标记行, 供 run_pipeline.py 汇总。"""
    results: dict[str, Any] = {"output_base": config["output_name"]}

    def _timed(step_dir: str, fn, key: str):
        print(f"\n===== [{step_dir}] =====")
        t0 = time.perf_counter()
        results[key] = fn(config)
        print(f"[timing] GenePrioritizer_Agent/{step_dir}\t{time.perf_counter() - t0:.1f}")

    if config.get("skip_ppi"):
        print("\n===== [1_Gene_PPI] 跳过 (--skip_ppi) =====")
        results["step1"] = {"skipped_reason": "skip_ppi"}
    else:
        _timed("1_Gene_PPI", step1_gene_ppi, "step1")

    _timed("2_Gene_evidence", step2_gene_evidence, "step2")
    _timed("3_Gene_Rank", step3_gene_rank, "step3")
    return results


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="独立运行 GenePrioritizer Agent (1_PPI → 2_evidence → 3_rank)"
    )
    # --- 基本参数 (默认值即本项目当前任务) ---
    parser.add_argument("--background", default="input-clean-new/background.yaml",
                        help="背景表型 YAML/文本（step2 打分用; 缺失则降级为仅 theme_evidence）")
    parser.add_argument("--output_name", default="out/new",
                        help="输出根目录（需已含 BioTheme_Agent 的主题/注释/映射结果）")
    parser.add_argument("--species", default="bnapus", help="物种名（PPI API 用）")
    parser.add_argument("--species_id", default="3708", help="物种 NCBI Taxonomy ID")
    parser.add_argument("--genome_token", default="ZS11.v0",
                        help="参考基因组 token，例如 ZS11.v0 或 NCBI")
    parser.add_argument("--medcpt", default=str(MAIN_DIR / "embedding_model" / "medcpt"))
    # --- 步骤选择 ---
    parser.add_argument("--skip_ppi", action="store_true",
                        help="跳过 step1 (外部 PPI API，主题多时耗时以小时计)")
    # --- step1 PPI 参数 ---
    parser.add_argument("--ppi_species", default=None, help="PPI API 物种（默认 --species）")
    parser.add_argument("--ppi_version", default=None, help="PPI API 参考基因组版本（默认 --genome_token）")
    parser.add_argument("--ppi_large_request_mode", choices=["async", "batched"], default="async")
    parser.add_argument("--ppi_max_wait", type=float, default=7200,
                        help="step1 每主题异步任务最长等待秒数 (默认 7200)")
    parser.add_argument("--ppi_dry_run", action="store_true",
                        help="step1 只打印请求计划不调 API（也不写特征文件）")
    # --- step2 打分参数 ---
    parser.add_argument("--top_k", type=int, default=50, help="step2 Top-N 输出")
    parser.add_argument("--reason", action="store_true",
                        help="step2 生成 LLM Top-50 推荐理由（默认跳过，纯确定性排名）")
    parser.add_argument("--reason_model", default=None, help="覆盖 main/.env GLM_MODEL_NAME")
    parser.add_argument("--gene_emb_cache", default=None,
                        help="基因注释 embedding 缓存 npz（默认自动解析 main/species/gene_rank_embedding_cache/）")
    # --- step3 参数 ---
    parser.add_argument("--de_table", default=None,
                        help="DE 差异基因结果 CSV（含 logFC; 默认优先 InputParse_Agent "
                             "派生的 DE/表达量表, 其次找 "
                             "input-clean-new/merged_DE_results_final_DEG.csv, 缺失则 "
                             "expression 腿不参与 RRA）")
    parser.add_argument("--network", default=None,
                        help="网络边表 TSV（默认用 step1 的 PPI 聚合边表, 其次旧 "
                             "directed_network*.tsv; 都缺失则 network 腿不参与）")
    parser.add_argument("--gene_rank_directed", action="store_true",
                        help="step3 网络度只计出边（默认对称化总连接度）")
    parser.add_argument("--gene_rank_top_n", type=int, default=None,
                        help="step3 截断候选池 (默认全部基因)")
    # --- LLM 凭证覆盖 (step2 推荐理由) ---
    parser.add_argument("--api_url", default=None, help="覆盖 main/.env BASE_URL")
    parser.add_argument("--api_key", default=None, help="覆盖 main/.env API_KEY")
    parser.add_argument("--model", default=None, help="覆盖 main/.env MODEL")
    return parser


def main() -> None:
    args = build_parser().parse_args()
    config = vars(args)
    # PPI 参数默认继承基本参数
    config["ppi_species"] = config.get("ppi_species") or config["species"]
    config["ppi_version"] = config.get("ppi_version") or config["genome_token"]

    output_base = Path(config["output_name"])

    # 运行期兼容: agent 内部只认旧目录名, 先把新布局结果搬回旧名
    _adopt_legacy_layout(output_base)

    # 前置检查: 主题与基因-主题映射结果必须已在（否则 step1/step2 无输入）。
    # term_table/Thememiner.json 由 BioTheme 2_Themebuild 产出,
    # theme_mappings_result.json 由 BioTheme 4_Evidence_map 产出 (PPI 的直接输入)。
    themes_path = output_base / "thememiner_agent" / "Thememiner.json"
    alt_themes = output_base / "BioTheme_Agent" / "2_Themebuild" / "Thememiner.json"
    mapping_path = output_base / "evidence_agent" / "theme_mappings_result.json"
    alt_mapping = output_base / "BioTheme_Agent" / "4_Evidence_map" / "theme_mappings_result.json"
    for p, alt, hint in (
        (themes_path, alt_themes, "run_BioTheme_Agent.py 生成主题"),
        (mapping_path, alt_mapping, "run_BioTheme_Agent.py 生成基因-主题映射"),
    ):
        if not (p.is_file() or alt.is_file()):
            raise FileNotFoundError(
                f"{p} 与 {alt} 均不存在 —— 请先{hint}后重试"
            )

    result = run_geneprioritizer_agent(config)

    # 统一发布到镜像 main/agents/ 的新布局 (读取过的 BioTheme 结果一并归位)
    _publish_agent_layout(output_base)

    print(f"\n[GenePrioritizer_Agent] 完成 (output_base={result['output_base']})")
    agent_out = output_base / "GenePrioritizer_Agent"
    step1 = result["step1"]
    ppi_note = "  (跳过 --skip_ppi)" if step1.get("skipped_reason") else ""
    print(f"  1_Gene_PPI      : {agent_out / '1_Gene_PPI'}{ppi_note}")
    print(f"  2_Gene_evidence : {agent_out / '2_Gene_evidence'}")
    step3 = result["step3"]
    if step3.get("scheme3_dir"):
        print(f"  3_Gene_Rank     : {agent_out / '3_Gene_Rank'}  (聚合腿: {' + '.join(step3['legs'])})")
    else:
        print(f"  3_Gene_Rank     : 跳过 ({step3.get('skipped_reason', '')})")


if __name__ == "__main__":
    main()
