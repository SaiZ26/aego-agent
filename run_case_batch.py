#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""run_case_batch.py — 批量运行 run_pipeline.py 分析 case/data 下各数据集

扫描 case/data/ 的每个子文件夹 (形如 erfVII_vs_WT_Hypo/, 内含
<子文件夹名>.csv + background.yaml, 均为拟南芥数据), 逐个调用根目录的
run_pipeline.py 运行指定阶段 (默认只跑前两个子 agent: BioTheme →
GenePrioritizer; --stages all 可恢复全四阶段, 含 Mechanism/Traceviz),
结果保存到 case/out/<子文件夹名>/。

输入适配 (case CSV 是多列 DEG 表, run_pipeline 需要单列基因表):
    case/data/<name>/<name>.csv
        ├── GeneID 列        → case/out/_derived/<name>/input_genes.csv (单列基因)
        └── <对比名>_FC 列   → case/out/_derived/<name>/de_table.csv
                               (列名 gene,combined_logFC; 原样透传 FC 数值,
                                下游只用其符号定方向、绝对值参与 expression 排名)

用法:
    python run_case_batch.py                     # 全部数据集 × (biotheme, geneprioritizer)
    python run_case_batch.py --dry_run           # 只打印将执行的命令
    python run_case_batch.py --datasets erfVII_vs_WT_Hypo,TBHP_vs_mock_WT
    python run_case_batch.py --stages all        # 全四阶段 (含 Mechanism/Traceviz)
    python run_case_batch.py --skip_ppi          # 跳过外部 PPI API (省时)

阶段执行方式: 全四阶段按序 → 单次 run_pipeline 调用; 任意子集 → 逐阶段
--only 调用 (阶段间经输出目录产物衔接, 前一阶段失败即止, 换下一个数据集)。

已完成的判定: case/out/<name>/timing_summary.json 存在 (run_pipeline 每次
调用结束都会写出, 即最后一个阶段跑完) 即跳过, --force 可强制重跑。单个
数据集失败不中断批次, 末尾打印汇总并写 case/out/batch_summary.md。
"""

from __future__ import annotations

import argparse
import csv
import os
import subprocess
import sys
import time
from pathlib import Path

ROOT_DIR = Path(__file__).resolve().parent
DATA_DIR = ROOT_DIR / "case" / "data"
OUT_DIR = ROOT_DIR / "case" / "out"
DERIVED_DIRNAME = "_derived"          # 派生输入放 case/out/_derived/<name>/
SUMMARY_NAME = "timing_summary.json"  # run_pipeline 每次调用结束都写出 → 完成标志
STAGE_ORDER = ["biotheme", "geneprioritizer", "mechanism", "traceviz"]
DEFAULT_STAGES = "biotheme,geneprioritizer"  # 只跑前两个子 agent

# 拟南芥 (Arabidopsis thaliana) 物种参数, 见 run_pipeline.py 文档示例
SPECIES_ARGS = [
    "--species", "athaliana", "--species_id", "3702", "--genome_token", "NCBI",
    "--ppi_species", "athaliana", "--ppi_version", "TAIR10.1.NCBI",
]

# LLM 统一走 main/.env 的 GLM 段 (GLM_BASE_URL/GLM_API_KEY/GLM_MODEL_NAME)。
# 部分子进程 (如 GenePrioritizer evidence_score) 只读 os.environ 不加载 .env
# 文件, 这里统一导出; 仅导出 GLM_*, 不动 .env 顶部 deepseek 段的旧键。
GLM_ENV_KEYS = ("GLM_BASE_URL", "GLM_API_KEY", "GLM_MODEL_NAME", "GLM_THINKING")


def export_glm_env(main_env: Path) -> None:
    """把 main/.env 的 GLM_* 配置导出为环境变量 (已存在的真实变量不覆盖)。"""
    if not main_env.is_file():
        print(f"[case-batch] 警告: 未找到 {main_env}, 子进程 LLM 配置依赖各组件默认")
        return
    for raw in main_env.read_text(encoding="utf-8").splitlines():
        line = raw.strip()
        if not line or line.startswith("#") or "=" not in line:
            continue
        k, v = line.split("=", 1)
        k, v = k.strip(), v.strip().strip('"').strip("'")
        if k in GLM_ENV_KEYS and v and not os.environ.get(k):
            os.environ[k] = v
    print(f"[case-batch] LLM = GLM ({os.environ.get('GLM_MODEL_NAME', '?')} @ "
          f"{os.environ.get('GLM_BASE_URL', '?')})")


# =========================================================
# 数据集发现与输入派生
# =========================================================
def find_datasets(data_dir: Path) -> list[Path]:
    """返回 case/data 下含 CSV + background.yaml 的子文件夹 (按名称排序)。"""
    if not data_dir.is_dir():
        sys.exit(f"[case-batch] 数据目录不存在: {data_dir}")
    datasets = []
    for sub in sorted(data_dir.iterdir()):
        if not sub.is_dir() or sub.name.startswith("."):
            continue
        csvs = list(sub.glob("*.csv"))
        if csvs and (sub / "background.yaml").is_file():
            datasets.append(sub)
        else:
            print(f"[case-batch] 跳过 {sub.name}/ (缺少 CSV 或 background.yaml)")
    if not datasets:
        sys.exit(f"[case-batch] {data_dir} 下未找到有效数据集子文件夹")
    return datasets


def derive_inputs(csv_path: Path, derive_dir: Path) -> tuple[Path, Path | None, int]:
    """从多列 DEG CSV 派生 run_pipeline 需要的两份输入。

    返回 (单列基因表, DE 表或 None, 基因数)。DE 表列名定为
    gene/combined_logFC — GenePrioritizer 按列名含 "logfc" 识别,
    Mechanism 默认 logfc_col=combined_logFC, 一份表两侧通吃。"""
    with csv_path.open(newline="", encoding="utf-8-sig") as fh:
        rows = list(csv.reader(fh))
    if len(rows) < 2:
        sys.exit(f"[case-batch] CSV 无数据行: {csv_path}")
    header = [h.strip() for h in rows[0]]

    # 基因列: 优先常见基因列表头, 否则退回第一列
    gi = next((i for i, h in enumerate(header)
               if h.lower() in ("geneid", "gene_id", "gene", "id")), 0)
    # FC 列: 表头以 _FC 结尾 (每个数据集前缀不同, 如 erfVII vs WT (Hypo)_FC)
    fi = next((i for i, h in enumerate(header)
               if h.lower().endswith("_fc") and "logfc" not in h.lower()), None)

    genes: list[str] = []
    de_rows: list[tuple[str, str]] = []
    for r in rows[1:]:
        if len(r) <= gi or not r[gi].strip():
            continue
        g = r[gi].strip()
        genes.append(g)
        if fi is not None and len(r) > fi and r[fi].strip():
            de_rows.append((g, r[fi].strip()))

    derive_dir.mkdir(parents=True, exist_ok=True)
    genes_csv = derive_dir / "input_genes.csv"
    genes_csv.write_text("gene\n" + "\n".join(genes) + "\n", encoding="utf-8")

    de_csv: Path | None = None
    if de_rows:
        de_csv = derive_dir / "de_table.csv"
        with de_csv.open("w", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh)
            w.writerow(["gene", "combined_logFC"])
            w.writerows(de_rows)
    return genes_csv, de_csv, len(genes)


# =========================================================
# 批量执行
# =========================================================
def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="批量运行 run_pipeline.py 分析 case/data 下各数据集, 结果存 case/out/")
    parser.add_argument("--data_dir", default=str(DATA_DIR), help="数据根目录 (默认 case/data)")
    parser.add_argument("--out_dir", default=str(OUT_DIR), help="输出根目录 (默认 case/out)")
    parser.add_argument("--datasets", default=None,
                        help="只跑指定数据集 (逗号分隔子文件夹名, 默认全部)")
    parser.add_argument("--python", default=sys.executable,
                        help="运行 run_pipeline.py 的解释器 (默认当前 Python)")
    parser.add_argument("--force", action="store_true",
                        help=f"忽略完成标志 ({SUMMARY_NAME}) 强制重跑")
    parser.add_argument("--dry_run", action="store_true", help="只打印命令, 不执行")
    parser.add_argument("--no_de_table", action="store_true",
                        help="不派生/不传 DE 表 (关闭 expression 腿与表达方向扩展)")
    # ---- 以下透传给 run_pipeline.py ----
    parser.add_argument("--skip_ppi", action="store_true", help="透传: 跳过外部 PPI API 阶段")
    parser.add_argument("--stages", default=DEFAULT_STAGES,
                        help="要运行的阶段, 逗号分隔按序执行 (可选 "
                             "biotheme/geneprioritizer/mechanism/traceviz, all=全部四阶段; "
                             f"默认 {DEFAULT_STAGES} 只跑前两个子 agent)")
    parser.add_argument("--top_n", type=int, default=None,
                        help="透传: Mechanism 取排名前 N 基因 (同时作 Traceviz --top)")
    return parser


def main() -> None:
    args = build_parser().parse_args()
    data_dir, out_dir = Path(args.data_dir), Path(args.out_dir)
    datasets = find_datasets(data_dir)

    # 阶段解析: all = 全四阶段; 否则逗号分隔子集, 按给定顺序执行
    if args.stages.lower() == "all":
        stages = list(STAGE_ORDER)
    else:
        stages = [s.strip() for s in args.stages.split(",") if s.strip()]
        bad = [s for s in stages if s not in STAGE_ORDER]
        if bad or not stages:
            sys.exit(f"[case-batch] 无效 --stages: {args.stages!r}; 可选 "
                     f"{'/'.join(STAGE_ORDER)} 或 all")

    if args.datasets:
        want = {s.strip() for s in args.datasets.split(",") if s.strip()}
        missing = want - {d.name for d in datasets}
        if missing:
            sys.exit(f"[case-batch] 未知数据集: {', '.join(sorted(missing))}")
        datasets = [d for d in datasets if d.name in want]

    out_dir.mkdir(parents=True, exist_ok=True)
    export_glm_env(ROOT_DIR / "main" / ".env")
    print(f"[case-batch] 数据目录: {data_dir}  ({len(datasets)} 个数据集)")
    print(f"[case-batch] 输出目录: {out_dir}")
    print(f"[case-batch] 阶段    : {' → '.join(stages)}")
    print(f"[case-batch] 数据集  : {', '.join(d.name for d in datasets)}\n", flush=True)

    results: list[dict] = []
    for idx, sub in enumerate(datasets, 1):
        name = sub.name
        output_base = out_dir / name
        tag = f"[{idx}/{len(datasets)}] {name}"

        if not args.force and (output_base / SUMMARY_NAME).is_file():
            print(f"{tag} 已完成 (存在 {SUMMARY_NAME}), 跳过; 重跑请加 --force\n", flush=True)
            results.append({"name": name, "status": "skipped", "sec": 0.0})
            continue

        csv_path = next(sub.glob("*.csv"))
        try:
            genes_csv, de_csv, n_genes = derive_inputs(csv_path, out_dir / DERIVED_DIRNAME / name)
        except SystemExit:
            raise
        except Exception as exc:  # 派生失败只影响本数据集
            print(f"{tag} 输入派生失败: {exc}\n", flush=True)
            results.append({"name": name, "status": "derive-failed", "sec": 0.0})
            continue

        base = [
            args.python, str(ROOT_DIR / "run_pipeline.py"),
            "--input_genes", str(genes_csv),
            "--background", str(sub / "background.yaml"),
            *SPECIES_ARGS,
            "--output_name", str(output_base),
        ]
        if de_csv and not args.no_de_table:
            base += ["--de_table", str(de_csv)]
        if args.skip_ppi:
            base.append("--skip_ppi")
        if args.top_n is not None:
            base += ["--top_n", str(args.top_n)]
        # 全四阶段按序 → 单次 run_pipeline 调用 (计时汇总完整); 任意子集 →
        # 逐阶段 --only 调用, 阶段间经输出目录产物衔接
        cmds = [base] if stages == STAGE_ORDER else [base + ["--only", s] for s in stages]

        print(f"{tag} 输入基因 {n_genes} 个" + (f", DE 表 {len(de_csv.read_text().splitlines()) - 1} 行" if de_csv and not args.no_de_table else ""))
        for c in cmds:
            print(f"{tag} 命令: {' '.join(c)}")
        print(flush=True)
        if args.dry_run:
            results.append({"name": name, "status": "dry-run", "sec": 0.0})
            continue

        t0 = time.time()
        rc = 0
        for c in cmds:
            rc = subprocess.call(c, cwd=str(ROOT_DIR))
            if rc != 0:
                break  # 后续阶段依赖前序产物, 本数据集到此为止
        sec = time.time() - t0
        status = "ok" if rc == 0 else f"failed(rc={rc})"
        print(f"\n{tag} 结束: {status}, 用时 {sec / 60:.1f} min\n", flush=True)
        results.append({"name": name, "status": status, "sec": sec})
        # 失败不中断批次, 继续下一个数据集

    # ---- 汇总 ----
    total_min = sum(r["sec"] for r in results) / 60
    lines = [
        "# case 批量运行汇总", "",
        f"- 生成时间: {time.strftime('%Y-%m-%d %H:%M:%S')}",
        f"- 数据目录: `{data_dir}` → 输出目录: `{out_dir}`",
        f"- 累计用时: {total_min:.1f} min (不含 skipped)", "",
        "| 数据集 | 状态 | 用时 (min) |",
        "|---|---|---:|",
    ]
    for r in results:
        lines.append(f"| {r['name']} | {r['status']} | {r['sec'] / 60:.1f} |")
    print("=" * 64)
    print(f"[case-batch] 全部结束, {len(results)} 个数据集, 累计 {total_min:.1f} min")
    for r in results:
        print(f"  {r['status']:<14} {r['name']}")
    if not args.dry_run:
        summary_path = out_dir / "batch_summary.md"
        summary_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
        print(f"[case-batch] 汇总已写: {summary_path}", flush=True)
    if any(r["status"].startswith(("failed", "derive-failed")) for r in results):
        sys.exit(1)


if __name__ == "__main__":
    main()
