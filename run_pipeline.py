#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""run_pipeline.py — 全流程管线 (InputParse → BioTheme → GenePrioritizer → Mechanism → Traceviz)

前置步骤 InputParse_Agent 始终先运行: 识别输入 CSV 类型 (gene_only/de/expression),
拆分出单列 genes.csv (去重保序) 与派生的 DE / 表达量表 (缓存于输入文件同目录
<stem>.parsed/), 后续 BioTheme 消费 genes.csv, GenePrioritizer 消费
DE/表达量表 (expression 腿), Mechanism 只消费 DE 表 (方向判断)。

按顺序串联根目录的 5 个 runner (inputparse 为前置, 后 4 个为分析阶段), 任一分析阶段失败立即中止:

    0. run_InputParse_Agent.py        前置: 识别输入 CSV 类型 + 拆分基因/DE/表达量表 (缓存)
    1. run_BioTheme_Agent.py        1_Enrich → 2_Themebuild → 3_Gene_annotate
                                    → 4_Evidence_map (富集 + 主题构建 + 基因注释
                                    + 基因-主题证据映射, LLM 命名)
    2. run_GenePrioritizer_Agent.py  1_PPI → 2_evidence → 3_rank
    3. run_Mechanism_Agent.py        机制调控网络 + 机制解释文本 (LLM Generator/Reviewer;
                                    默认开启文献扩展: 四源检索 + LLM 筛选/摘要 -> EV-LIT 证据;
                                    网络生成后再跑基因表型方向预测 -> 04_global/)
    4. run_Traceviz_Agent.py         基因溯源可解释网络 HTML (ECharts + LLM 解释)

各 runner 是薄 CLI 入口, 编排驱动与分析函数同在 main/agents/<Agent>/<步骤>/
目录下 (如 BioTheme_Agent/1_Enrich/enrich_driver.py + enrich.py,
BioTheme_Agent/3_Gene_annotate/geneprofiler_driver.py + gene_annotation.py,
GenePrioritizer_Agent/3_Gene_Rank/gene_rank.py); main/ 下已无任何旧驱动脚本。

每阶段独立子进程 (sys.executable, cwd=仓库根), stdout/stderr 实时 tee 到
<output_name>/pipeline.log, 同时打印到终端。阶段间产物经各 runner 的
adopt/publish 机制统一为新布局 (BioTheme_Agent/1_Enrich 等镜像 main/agents/)。

用法示例 (拟南芥 CB-ER stress 数据集):
    python run_pipeline.py \
        --input_genes "input/DEG__cb-12-28-60.csv" \
        --background  "input/background.yaml" \
        --species athaliana --species_id 3702 --genome_token NCBI \
        --ppi_species athaliana --ppi_version TAIR10.1.NCBI \
        --deg_table "" \
        --output_name out/DEG__cb-12-28-60

断点续跑 / 单阶段调试 (各 agent 内部有缓存签名, 已完成的计算会命中跳过):
    python run_pipeline.py ... --from_stage mechanism     # 跳到 Mechanism 阶段
    python run_pipeline.py ... --only traceviz            # 只跑 Traceviz (inputparse 前置仍执行)

    注: --from_stage/--only/--to_stage 只作用于 4 个分析阶段; inputparse 前置始终执行

说明:
  * --species/--species_id/--genome_token 必须与输入基因匹配 (物种参考基因组
    解析用, 见 main/species/species_reference_genomes.csv; NCBI 聚合记录 token="NCBI")。
  * --ppi_species/--ppi_version 是外部 PPI API 的物种名/版本。端点与 key 在
    main/agents/GenePrioritizer_Agent/1_Gene_PPI/.api_keys 里按行配对
    ("<base_url> <key>"), 支持 $PPI_API_URL 覆盖; 支持列表可查
    GET <端点>/species。请求前 run_theme_ppi 会自动预检物种/版本是否受支持,
    不支持时报出可用版本及其他部署提示。
  * --de_table: 未指定 → 自动使用 InputParse_Agent 派生的 DE 表 / 表达量表;
    显式给出且非空 → 转发给 GenePrioritizer (--de_table) 与 Mechanism
    (--deg_table), 启用 expression RRA 腿 / 表达方向扩展;
    传空串 "" → Mechanism 显式禁用 DEG, GenePrioritizer 不转发、其表达腿依赖
    基因匹配 (无匹配记录自动降级)。
  * --skip_ppi 跳过外部 PPI API 阶段 (主题多时耗时以小时计); 此时
    GenePrioritizer 的 network 腿与 Mechanism 的 PPI 建边会自动降级。
  * --no_literature 关闭 Mechanism 的文献扩展 (默认开启: gene id 阶梯池 + 裸
    symbol 池并集检索 Europe PMC / PubMed / OpenAlex / Crossref, LLM 七布尔筛选
    (综述/无关性状/表型不同类一票否决; 表型证据分 direct/indirect, none 不入选)/总结 ->
    EV-LIT-<gene> 证据, 需外网; 文献缓存 <output>/Mechanism_Agent/
    00_literature/ 跨运行复用; --no_symbol_online 可单独关 symbol 在线解析)。
  * --no_direction_predict 关闭 Mechanism 第二步的基因表型方向预测 (默认开启:
    机制网络生成后运行 gene_direction_predict.py, 输出 positive/negative/unknown
    到 <output>/Mechanism_Agent/04_global/; --direction_llm_workers/
    --direction_consistency_check/--direction_model 控制其行为)。
"""

from __future__ import annotations

import argparse
import json
import os
import re
import subprocess
import sys
import time
from pathlib import Path

ROOT_DIR = Path(__file__).resolve().parent

# Windows 控制台默认 GBK; 统一 UTF-8 防中文打印报错
for _stream in (sys.stdout, sys.stderr):
    try:
        _stream.reconfigure(encoding="utf-8")
    except (AttributeError, ValueError):
        pass

STAGES = ["biotheme", "geneprioritizer", "mechanism", "traceviz"]
INPUT_STAGE = "inputparse"

# 各阶段对应的根 runner (与本文件同目录)
RUNNERS = {
    INPUT_STAGE: "run_InputParse_Agent.py",
    "biotheme": "run_BioTheme_Agent.py",
    "geneprioritizer": "run_GenePrioritizer_Agent.py",
    "mechanism": "run_Mechanism_Agent.py",
    "traceviz": "run_Traceviz_Agent.py",
}


# =========================================================
# 阶段 argv 拼装
# =========================================================
def _argv_inputparse(p: dict) -> list[str]:
    """前置输入解析: 始终执行 (缓存命中时秒级跳过), manifest 由 runner 发布。"""
    argv = [
        "--input_genes", p["input_genes"],
        "--output_name", p["output_name"],
    ]
    for key, flag in (("input_type", "--input_type"), ("gene_col", "--gene_col"),
                      ("logfc_col", "--logfc_col"), ("padj_col", "--padj_col"),
                      ("expr_cols", "--expr_cols")):
        if p.get(key):
            argv += [flag, p[key]]
    if p.get("no_input_llm"):
        argv.append("--no_llm")
    if p.get("force_inputparse"):
        argv.append("--force")
    return argv


def _argv_biotheme(p: dict) -> list[str]:
    return [
        "--input_genes", p["input_genes"],
        "--output_name", p["output_name"],
        "--species", p["species"],
        "--species_id", p["species_id"],
        "--genome_token", p["genome_token"],
    ]


def _argv_geneprioritizer(p: dict) -> list[str]:
    # 基因注释/证据映射已并入 biotheme 阶段, 本阶段只消费其产物, 不再需要输入基因表
    argv = [
        "--background", p["background"],
        "--output_name", p["output_name"],
        "--species", p["ppi_species"],
        "--species_id", p["species_id"],
        "--genome_token", p["genome_token"],
        "--ppi_species", p["ppi_species"],
        "--ppi_version", p["ppi_version"],
    ]
    if p.get("skip_ppi"):
        argv.append("--skip_ppi")
    # DE 表: 非空 → 转发; 空串 "" → 显式禁用 (传 --de_table '' 阻止 manifest 自动发现)
    if p.get("de_table"):
        argv += ["--de_table", p["de_table"]]
    elif p.get("de_table") is not None:
        argv += ["--de_table", ""]
    return argv


def _argv_mechanism(p: dict) -> list[str]:
    argv = [
        "--output_name", p["output_name"],
        "--background", p["background"],
    ]
    # 仅显式指定 --de_table 时才转发: 空串禁用表达方向扩展,
    # 非空用该表; 未指定 → Mechanism 自行发现 InputParse 派生 DE 表 (无则关闭)
    if p.get("de_table") is not None:
        argv += ["--deg_table", p["de_table"]]
        # 仅 InputParse_Agent 派生表用规范列名; 用户 --de_table 保持原样
        if p.get("de_table") == p.get("_derived_de_table"):
            argv += ["--gene_id_col", "gene", "--logfc_col", "logFC",
                     "--padj_col", "padj", "--basemean_col", "baseMean"]
    if p.get("top_n") is not None:
        argv += ["--top_n", str(p["top_n"])]
    # 文献扩展默认开启 (Mechanism 内置); --no_literature 显式关闭时转发
    if p.get("no_literature"):
        argv.append("--no_literature")
    # symbol 在线解析默认开启 (mygene/UniProt/KEGG GET 链); 显式关闭时转发
    if p.get("no_symbol_online"):
        argv.append("--no_symbol_online")
    # 基因表型方向预测默认开启 (机制网络生成后运行 gene_direction_predict.py,
    # 输出 04_global/); 显式关闭时转发, 行为参数有值时也转发
    if p.get("no_direction_predict"):
        argv.append("--no_direction_predict")
    if p.get("direction_llm_workers") is not None:
        argv += ["--direction_llm_workers", str(p["direction_llm_workers"])]
    if p.get("direction_consistency_check"):
        argv.append("--direction_consistency_check")
    if p.get("direction_model"):
        argv += ["--direction_model", p["direction_model"]]
    return argv


def _argv_traceviz(p: dict) -> list[str]:
    argv = [
        "--output_name", p["output_name"],
        "--top", str(p.get("top_n") or 20),
    ]
    if p.get("no_llm"):
        argv.append("--no_llm")
    return argv


ARGV_FNS = {
    INPUT_STAGE: _argv_inputparse,
    "biotheme": _argv_biotheme,
    "geneprioritizer": _argv_geneprioritizer,
    "mechanism": _argv_mechanism,
    "traceviz": _argv_traceviz,
}


# =========================================================
# 子进程执行 (stdout/stderr 实时 tee 到 pipeline.log + 终端)
# =========================================================
# 各 runner 打印 `[timing] <Agent>/<步骤> <秒>` 标记行, 逐行捕获
_TIMING_RE = re.compile(r"^\[timing\] (\S+)\s+([0-9.]+)\s*$")


def run_stage(stage: str, argv: list[str], log_path: Path,
              step_timings: list[tuple[str, str, float]]) -> float:
    """执行一个 runner 子进程。

    返回该阶段 (runner 进程) 总耗时; 途中捕获的 `[timing]` 步骤耗时以
    (stage, 步骤名, 秒) 追加进 step_timings。"""
    cmd = [sys.executable, str(ROOT_DIR / RUNNERS[stage]), *argv]
    t0 = time.time()
    print(f"\n{'=' * 64}\n[{stage}] 开始: {' '.join(cmd)}\n{'=' * 64}", flush=True)
    with open(log_path, "a", encoding="utf-8", buffering=1) as log:
        log.write(f"\n===== [{stage}] {time.strftime('%F %T')} {' '.join(cmd)}\n")
        proc = subprocess.Popen(
            cmd, cwd=str(ROOT_DIR),
            stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
            text=True, bufsize=1,
            env={**os.environ, "PYTHONUTF8": "1", "PYTHONUNBUFFERED": "1"},
        )
        assert proc.stdout is not None
        for line in proc.stdout:
            log.write(line)
            m = _TIMING_RE.match(line.strip())
            if m:
                step_timings.append((stage, m.group(1), float(m.group(2))))
            print(line, end="", flush=True)
        rc = proc.wait()
        elapsed = time.time() - t0
        log.write(f"===== [{stage}] rc={rc} 用时 {elapsed:.0f}s\n")
    if rc != 0:
        print(f"\n[pipeline] 阶段 {stage} 失败 (rc={rc}), 已中止。日志: {log_path}", flush=True)
        sys.exit(rc)
    print(f"\n[{stage}] 完成, 用时 {elapsed:.0f}s", flush=True)
    return elapsed


# =========================================================
# 运行时间汇总 -> <output_name>/timing_summary.{json,md}
# =========================================================
def write_timing_summary(
    output_base: Path, dataset: str, stages: list[str],
    stage_secs: dict[str, float], step_timings: list[tuple[str, str, float]],
    total_sec: float,
) -> Path:
    """把 stage (runner 进程) 与 step (agent 分析步骤) 两级耗时写成 JSON + Markdown。"""
    by_stage: dict[str, list[dict]] = {s: [] for s in stages}
    for stage, name, sec in step_timings:
        by_stage.setdefault(stage, []).append({"name": name, "seconds": round(sec, 1)})

    payload = {
        "generated_at": time.strftime("%Y-%m-%dT%H:%M:%S"),
        "dataset": dataset,
        "output_name": str(output_base),
        "total_seconds": round(total_sec, 1),
        "stages": [
            {"stage": s, "runner_seconds": round(stage_secs[s], 1), "steps": by_stage.get(s, [])}
            for s in stages
        ],
    }
    json_path = output_base / "timing_summary.json"
    json_path.write_text(json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8")

    def _pct(sec: float) -> str:
        return f"{sec / total_sec * 100:.1f}%" if total_sec > 0 else "-"

    lines = [
        "# 运行时间统计 — 各 Agent 分析步骤",
        "",
        f"- 数据集: `{dataset}`",
        f"- 输出目录: `{output_base}`",
        f"- 总用时: **{total_sec / 60:.1f} min** ({total_sec:.0f} s, 含阶段间 Python 启动等开销)",
        f"- 生成时间: {time.strftime('%Y-%m-%d %H:%M:%S')}",
        "",
        "| Agent / 分析步骤 | 用时 (s) | 用时 (min) | 占比 |",
        "|---|---:|---:|---:|",
        f"| **全部 (pipeline 总计)** | {total_sec:.0f} | {total_sec / 60:.1f} | 100.0% |",
    ]
    for s in stages:
        sec = stage_secs[s]
        lines.append(f"| **{s}** (runner 进程) | {sec:.0f} | {sec / 60:.1f} | {_pct(sec)} |")
        for step in by_stage.get(s, []):
            sc = step["seconds"]
            lines.append(f"| &nbsp;&nbsp;{step['name']} | {sc:.0f} | {sc / 60:.1f} | {_pct(sc)} |")
    lines += ["", "> 步骤耗时来自各 runner 打印的 `[timing]` 标记行；",
              "> stage 行为 runner 子进程总耗时 (含导入/启动)，略大于其步骤之和。", ""]
    md_path = output_base / "timing_summary.md"
    md_path.write_text("\n".join(lines), encoding="utf-8")
    return md_path


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="全流程管线: BioTheme → GenePrioritizer → Mechanism → Traceviz"
    )
    # --- 输入 / 输出 ---
    parser.add_argument("--input_genes", required=True,
                        help="输入基因 CSV/TSV (单列、DE 表或表达量表均可; "
                             "由 InputParse_Agent 自动识别并拆分)")
    # --- 输入解析 (InputParse_Agent) ---
    parser.add_argument("--no_input_llm", action="store_true",
                        help="InputParse 关闭 LLM 判断 (仅代码规则; 快路径本就不调 LLM)")
    parser.add_argument("--force_inputparse", action="store_true",
                        help="InputParse 忽略缓存强制重算")
    parser.add_argument("--input_type", choices=["gene_only", "de", "expression"],
                        default=None, help="手动指定输入类型 (默认自动判定)")
    parser.add_argument("--gene_col", default=None, help="手动指定基因列名")
    parser.add_argument("--logfc_col", default=None, help="手动指定 logFC 列名")
    parser.add_argument("--padj_col", default=None, help="手动指定 padj/FDR 列名")
    parser.add_argument("--expr_cols", default=None,
                        help="手动指定表达量列名 (逗号分隔, 强制进入完整通道)")
    parser.add_argument("--background", default="input/background.yaml",
                        help="背景表型 YAML (GenePrioritizer 打分 / Mechanism 用); "
                             "传空串 \"\" 不使用背景 → GenePrioritizer 降级为仅 theme_evidence 打分")
    parser.add_argument("--output_name", default=None,
                        help="输出根目录 (默认 out/<输入文件名去扩展名>)")
    # --- 物种 (参考基因组解析 + PPI API) ---
    parser.add_argument("--species", default="athaliana", help="物种名")
    parser.add_argument("--species_id", default="3702", help="NCBI Taxonomy ID")
    parser.add_argument("--genome_token", default="NCBI",
                        help="参考基因组 token (如 ZS11.v0 / NCBI)")
    parser.add_argument("--ppi_species", default=None,
                        help="PPI API 物种 (默认取 --species)")
    parser.add_argument("--ppi_version", default=None,
                        help="PPI API 基因组版本 (默认取 --genome_token)")
    # --- 阶段控制 ---
    parser.add_argument("--from_stage", dest="from_stage",
                        choices=STAGES, default=STAGES[0],
                        help="从该阶段开始 (默认 biotheme)")
    parser.add_argument("--only", choices=STAGES, default=None,
                        help="只跑该阶段")
    parser.add_argument("--to_stage", choices=STAGES, default=None,
                        help="跑到该阶段为止 (含); 与 --from_stage 组合截取区间, "
                             "如 --from_stage biotheme --to_stage geneprioritizer")
    parser.add_argument("--skip_ppi", action="store_true",
                        help="GenePrioritizer 跳过外部 PPI API 阶段")
    # --- 数据选项 ---
    parser.add_argument("--de_table", default=None,
                        help='DE 结果 CSV (含 logFC); 传空串 "" 禁用表达方向')
    parser.add_argument("--top_n", type=int, default=None,
                        help="Mechanism 取排名前 N 基因 (默认 agent 内置 20); 同时作 Traceviz --top")
    parser.add_argument("--no_llm", action="store_true",
                        help="Traceviz 跳过 LLM 解释阶段 (其余阶段的 LLM 仍按各自默认)")
    parser.add_argument("--no_literature", action="store_true",
                        help="Mechanism 关闭文献检索/摘要扩展 (默认开启: 四源检索 + "
                             "LLM 筛选/总结 -> EV-LIT 证据; 需外网可达文献 API)")
    parser.add_argument("--no_symbol_online", action="store_true",
                        help="Mechanism 关闭基因 symbol 在线解析 (默认开启: 本地 "
                             "gene-info 表未命中才走 mygene/UniProt/KEGG GET 链)")
    parser.add_argument("--no_direction_predict", action="store_true",
                        help="Mechanism 关闭基因表型方向预测 (默认开启: 机制网络生成后 "
                             "运行 gene_direction_predict.py, 结果写入 "
                             "Mechanism_Agent/04_global/)")
    parser.add_argument("--direction_llm_workers", type=int, default=None,
                        help="方向预测 LLM 并发线程数 (默认 6, 由 Mechanism runner 内置)")
    parser.add_argument("--direction_consistency_check", action="store_true",
                        help="方向预测: 打乱文献顺序重判一次, 方向不一致 -> unknown")
    parser.add_argument("--direction_model", default=None,
                        help="方向预测用的模型 (默认 main/.env 的 GLM_MODEL_NAME)")
    return parser


def main() -> None:
    args = build_parser().parse_args()
    p = vars(args)
    p["ppi_species"] = p["ppi_species"] or p["species"]
    p["ppi_version"] = p["ppi_version"] or p["genome_token"]
    if not p["output_name"]:
        p["output_name"] = str(Path("out") / Path(p["input_genes"]).stem)

    in_genes = Path(p["input_genes"])
    if not in_genes.is_file():
        sys.exit(f"[pipeline] 输入基因文件不存在: {in_genes}")
    background = Path(p["background"]) if p["background"] else None
    if background is not None and not background.is_file():
        sys.exit(f"[pipeline] 背景表型文件不存在: {background}")

    output_base = Path(p["output_name"])
    output_base.mkdir(parents=True, exist_ok=True)
    log_path = output_base / "pipeline.log"

    # 阶段筛选: --only 优先, 否则 --from_stage 起跑到 --to_stage (缺省到最后)
    if args.only:
        stages = [args.only]
    else:
        lo = STAGES.index(args.from_stage)
        hi = STAGES.index(args.to_stage) if args.to_stage else len(STAGES) - 1
        if lo > hi:
            sys.exit(f"[pipeline] --from_stage {args.from_stage} 在 --to_stage {args.to_stage} 之后")
        stages = STAGES[lo:hi + 1]

    print(f"[pipeline] 输入基因 : {in_genes}")
    print(f"[pipeline] 背景表型 : {background or '(未提供 → GenePrioritizer 降级为仅 theme_evidence)'}")
    print(f"[pipeline] 输出目录 : {output_base}")
    print(f"[pipeline] 物种     : {p['species']} (taxid={p['species_id']}, token={p['genome_token']}, "
          f"PPI={p['ppi_species']}/{p['ppi_version']})")
    print(f"[pipeline] 阶段     : {' → '.join(stages)}"
          + ("  [--skip_ppi]" if args.skip_ppi else ""))
    print(f"[pipeline] 日志     : {log_path}", flush=True)

    t0 = time.time()
    timings: dict[str, float] = {}
    step_timings: list[tuple[str, str, float]] = []

    # --- 前置步骤: InputParse_Agent (始终执行, 缓存命中时秒级跳过) ---
    print(f"\n{'=' * 64}\n[inputparse] 识别输入类型并拆分 ...\n{'=' * 64}", flush=True)
    timings[INPUT_STAGE] = run_stage(
        INPUT_STAGE, ARGV_FNS[INPUT_STAGE](p), log_path, step_timings)
    manifest_path = output_base / "InputParse_Agent" / "input_profile.json"
    if not manifest_path.is_file():
        sys.exit(f"[pipeline] InputParse 未生成 manifest: {manifest_path}")
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    detection = manifest["detection"]
    genes_csv = manifest["outputs"]["genes_csv"]
    p["input_genes"] = genes_csv               # 后续 BioTheme 读纯基因表
    manifest_de = (manifest["outputs"].get("de_table")
                   or manifest["outputs"].get("expression_table"))
    # --de_table 显式指定 (含空串禁用) 时保持用户选择; 未指定则用派生表
    if p.get("de_table") is None and manifest_de:
        p["de_table"] = manifest_de
        p["_derived_de_table"] = manifest_de   # 标记来源, 便于列名转发判断
    print(f"[pipeline] 输入解析 : type={detection['final']['input_type']} "
          f"({detection['resolution']}), {manifest['stats']['n_genes']} genes"
          + (f" (up {manifest['stats']['n_up']} / down {manifest['stats']['n_down']})"
             if "n_up" in manifest["stats"] else ""))

    for stage in stages:
        timings[stage] = run_stage(stage, ARGV_FNS[stage](p), log_path, step_timings)

    total = time.time() - t0

    # 步骤级耗时汇总 (各 runner 的 [timing] 标记行) -> timing_summary.{json,md}
    md_path = write_timing_summary(
        output_base, str(in_genes), [INPUT_STAGE, *stages], timings, step_timings, total)

    print(f"\n{'=' * 64}\n[pipeline] 全部完成, 总用时 {total / 60:.1f} min")
    print(f"  {INPUT_STAGE:<16} {timings[INPUT_STAGE] / 60:7.1f} min")
    for stage in stages:
        print(f"  {stage:<16} {timings[stage] / 60:7.1f} min")
        for st, name, sec in step_timings:
            if st == stage:
                print(f"    · {name:<44} {sec / 60:5.1f} min")
    print(f"\n[pipeline] 运行时间统计: {output_base / 'timing_summary.json'}")
    print(f"                      {md_path}")
    print(f"[pipeline] 输出目录: {output_base}")
    print(f"  BioTheme_Agent/2_Themebuild/Thememiner.json          (主题)")
    print(f"  BioTheme_Agent/4_Evidence_map/                       (基因-主题映射)")
    print(f"  GenePrioritizer_Agent/3_Gene_Rank/                   (RRA 排名)")
    print(f"  Mechanism_Agent/directed_network.tsv + mechanism_text.md")
    print(f"  Mechanism_Agent/04_global/gene_direction_prediction_direct.csv  (表型方向预测)")
    print(f"  Traceviz_Agent/trace_network.html                     (溯源网络)")
    print(f"[pipeline] 日志: {log_path}", flush=True)


if __name__ == "__main__":
    main()
