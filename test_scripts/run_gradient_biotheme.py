#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""10 物种梯度模拟数据批量运行 BioTheme_Agent（跳过 LLM 主题命名）。

对 10-species-gradient-sim-data/<物种>/<规模>/seed_<k>.csv（10 物种 × 6 个
规模梯度 500–4000 × 10 个 seed = 600 个 run）逐个运行
aego-agent/run_BioTheme_Agent.py 的四阶段流水线，处理方式与
run_random_biotheme.py（307 物种随机基因批）完全一致：LLM 禁用双保险、
断点续跑、_random_run_metrics.json 完成标志、summary.csv 汇总。

与 307 批的唯一区别是数据集定义：
    * 物种是 10 个模式作物（名字非 taxid），注释库用 aego-agent/main/species/
      默认目录（base_config 的 parser 默认值即指向那里）；
    * 基因 ID 命名空间已逐一核对：NCBI 聚合库物种 token 用 "NCBI"（genome_resolver
      按 gokegg_file==<taxid>.csv 判 is_ncbi），专属库物种用真 token（direct 模式）。

用法:
    python run_gradient_biotheme.py --limit 1 --size_filter 500 --seed_filter seed_1  # 冒烟
    python run_gradient_biotheme.py --species_names arabidopsis bnapus               # 指定物种
    python run_gradient_biotheme.py                                                 # 全量 600
    # 并行分片（与 307 批互不干扰：gokegg 缓存目录不同、输出目录不同）:
    for i in $(seq 1 4); do
        OMP_NUM_THREADS=2 nohup python run_gradient_biotheme.py \
            --shard $i/4 --shard_id g$i >> gradient-out/shard_g$i.log 2>&1 &
    done
    python run_gradient_biotheme.py --summary_only   # 结束后合并 summary.csv
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
import time
import traceback
from pathlib import Path

HERE = Path(__file__).resolve().parent                  # /data7/QYYang/saiz/0-saiz25
GRADIENT_ROOT = HERE / "10-species-gradient-sim-data"
DEFAULT_OUT = HERE / "gradient-out"

# 导入 307 批 runner 作为共享库：模块导入即完成 monkeypatch（call_glm 恒 None）
# 与 enrich/thememiner driver 加载，base_config/collect_metrics/布局函数直接复用。
sys.path.insert(0, str(HERE))
import run_random_biotheme as rrb  # noqa: E402

# 物种名 -> (taxid, genome_token, 拉丁名)。token 判定依据 main/species/
# species_reference_genomes.csv 的 gokegg_file 命名（见 run_random_biotheme 坑 1）。
SPECIES_TABLE: dict[str, dict[str, str]] = {
    "arabidopsis": {"taxid": "3702", "genome_token": "NCBI",
                    "latin": "Arabidopsis thaliana"},
    "bnapus":      {"taxid": "3708", "genome_token": "Darmor.v4.1",
                    "latin": "Brassica napus"},
    "cotton":      {"taxid": "3635", "genome_token": "NCBI",
                    "latin": "Gossypium hirsutum"},
    "maize":       {"taxid": "4577", "genome_token": "Zm-B73-REFERENCE-GRAMENE-4.0_Zm00001d.2",
                    "latin": "Zea mays"},
    "pepper":      {"taxid": "4072", "genome_token": "NCBI",
                    "latin": "Capsicum annuum"},
    "potato":      {"taxid": "4113", "genome_token": "NCBI",
                    "latin": "Solanum tuberosum"},
    "rice":        {"taxid": "39947", "genome_token": "osa1_r7",
                    "latin": "Oryza sativa"},
    "soybean":     {"taxid": "3847", "genome_token": "NCBI",
                    "latin": "Glycine max"},
    "tomato":      {"taxid": "4081", "genome_token": "NCBI",
                    "latin": "Solanum lycopersicum"},
    # wheat 输入基因是 v1.1 命名空间(TraesCS*02G+6位数字, 3/3 精确命中 v1.1 库),
    # 必须接 v1.1_HC_20170706 库; v2.1 库是 03G+7位, 接错会导致 ~0 映射。
    "wheat":       {"taxid": "4565", "genome_token": "iwgsc_refseqv1.1_HC_20170706",
                    "latin": "Triticum aestivum"},
}


def run_one(sp_name: str, input_csv: Path, out_root: Path,
            log_file: Path) -> dict:
    """单个梯度基因集的四阶段运行 + 指标落盘（镜像 rrb.run_one，换数据源）。"""
    rel = input_csv.parent.relative_to(GRADIENT_ROOT)    # <物种>/<规模>
    out_base = (out_root / rel / input_csv.stem).resolve()
    metrics_path = out_base / rrb.METRICS_NAME
    t0 = time.perf_counter()

    info = SPECIES_TABLE[sp_name]
    config = rrb.base_config()   # gokegg/gene-info/id_xref 默认即 main/species/
    config.update({
        "input_genes": str(input_csv.resolve()),
        "output_name": str(out_base),
        "species": info["latin"],
        "species_id": info["taxid"],
        "genome_token": info["genome_token"],
    })

    status, skip_reason = "ok", ""
    try:
        rrb.rba._adopt_legacy_layout(out_base)
        # LLM 禁用保险 2: 空 manual -> step3 对全部模块走 term 描述回退
        theme_dir = out_base / "thememiner_agent"
        theme_dir.mkdir(parents=True, exist_ok=True)
        manual = theme_dir / "03_module_themes_manual.json"
        if not manual.is_file():
            manual.write_text("[]", encoding="utf-8")

        rrb.enrich_driver.run_enrich(config)
        theme_result = rrb.thememiner_driver.run_thememiner(config)
        if theme_result.get("thememiner_path"):
            rrb.rba.step3_gene_annotate(config)
            rrb.rba.step4_evidence_map(config)
        else:
            skip_reason = theme_result.get("skipped_reason") or "no_terms"
            print(f"[skip] {rel}/{input_csv.stem}: 主题阶段跳过 ({skip_reason})")
    except Exception as exc:  # noqa: BLE001 - 单个失败不中断批次
        status, skip_reason = "error", f"{type(exc).__name__}: {exc}"
        traceback.print_exc()
        with log_file.open("a", encoding="utf-8") as handle:
            handle.write(traceback.format_exc() + "\n")

    metrics = rrb.collect_metrics(out_base, input_csv, status, skip_reason,
                                  time.perf_counter() - t0)
    metrics["species_name"] = sp_name
    metrics["taxid"] = info["taxid"]
    metrics["file"] = str(rel / input_csv.name)
    metrics["gene_set_size"] = input_csv.parent.name

    try:
        rrb.rba._publish_agent_layout(out_base)
    except Exception as exc:  # noqa: BLE001
        print(f"[warn] 发布新布局失败 {out_base}: {exc}")

    if status == "ok":
        metrics_path.parent.mkdir(parents=True, exist_ok=True)
        metrics_path.write_text(
            json.dumps(metrics, ensure_ascii=False, indent=2), encoding="utf-8")
    return metrics


def gather_runs(args) -> list[tuple[str, Path]]:
    names = [d.name for d in sorted(GRADIENT_ROOT.iterdir())
             if d.is_dir() and d.name in SPECIES_TABLE]
    if args.species_names:
        names = [n for n in args.species_names if n in SPECIES_TABLE]
        missing = [n for n in args.species_names if n not in SPECIES_TABLE]
        if missing:
            print(f"[warn] 未知物种: {missing}")
    if args.limit:
        names = names[: args.limit]
    if args.shard:
        try:
            i_str, n_str = args.shard.split("/")
            i, n = int(i_str), int(n_str)
            assert 1 <= i <= n
        except (ValueError, AssertionError):
            raise SystemExit(f"--shard 格式应为 I/N (1<=I<=N)，收到 {args.shard!r}")
        names = names[i - 1:: n]   # 步长分片，各片物种不相交

    runs: list[tuple[str, Path]] = []
    for name in names:
        for size_dir in sorted((GRADIENT_ROOT / name).iterdir(),
                               key=lambda p: int(p.name) if p.name.isdigit() else 0):
            if not size_dir.is_dir() or not size_dir.name.isdigit():
                continue
            if args.size_filter and size_dir.name != args.size_filter:
                continue
            for seed_csv in sorted(size_dir.glob("seed_*.csv")):
                if args.seed_filter and args.seed_filter not in seed_csv.name:
                    continue
                runs.append((name, seed_csv))
    return runs


def rebuild_summary(out_root: Path, summary_name: str = "summary.csv") -> Path:
    """扫描全部 metrics 标志文件重建汇总表（梯度布局 3 层：<sp>/<size>/<seed>）。"""
    rows = []
    for metrics_path in sorted(out_root.glob(f"*/*/*/{rrb.METRICS_NAME}")):
        try:
            rows.append(json.loads(metrics_path.read_text(encoding="utf-8")))
        except (OSError, json.JSONDecodeError):
            continue
    columns = ["species_name", "taxid", "gene_set_size", "file", "status",
               "skip_reason", "elapsed_sec", "n_input_genes",
               "n_go_terms_merged", "n_kegg_terms_merged", "n_go_terms_sig",
               "n_kegg_terms_sig", "gokegg_genes_merged_n", "gokegg_genes_sig_n",
               "n_themes", "mapped_genes_n", "total_mapped_pairs",
               "gokegg_merged_prop", "gokegg_sig_prop", "mapped_prop"]
    summary_path = out_root / summary_name
    with summary_path.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)
    return summary_path


def main() -> None:
    parser = argparse.ArgumentParser(
        description="10 物种梯度模拟数据批量运行 BioTheme_Agent（跳过 LLM）")
    parser.add_argument("--species_names", nargs="+", default=None,
                        help="只跑这些物种名，如 arabidopsis bnapus")
    parser.add_argument("--limit", type=int, default=None,
                        help="只跑排序后前 N 个物种（冒烟测试用）")
    parser.add_argument("--size_filter", default=None,
                        help="只跑某个规模目录，如 500")
    parser.add_argument("--seed_filter", default=None,
                        help="seed 文件名模糊过滤，如 seed_1")
    parser.add_argument("--out", default=str(DEFAULT_OUT), help="输出根目录")
    parser.add_argument("--shard", default=None, metavar="I/N",
                        help="物种列表按步长分片取第 I 片（1 起）")
    parser.add_argument("--shard_id", default=None,
                        help="实例标识：批次日志/汇总表加后缀，避免并发写冲突")
    parser.add_argument("--summary_only", action="store_true",
                        help="不运行，仅扫描全部完成标志重建 summary.csv")
    parser.add_argument("--force", action="store_true",
                        help="忽略完成标志强制重跑（覆盖旧结果）")
    args = parser.parse_args()

    out_root = Path(args.out).resolve()
    out_root.mkdir(parents=True, exist_ok=True)
    suffix = f"_{args.shard_id}" if args.shard_id else ""
    summary_name = f"summary{suffix}.csv"
    if args.summary_only:
        print(f"[batch] 重建汇总表: {out_root / summary_name}")
        rebuild_summary(out_root, summary_name)
        return
    log_file = out_root / f"batch_run{suffix}.log"

    runs = gather_runs(args)
    print(f"[batch] {len(runs)} 个 run | 输出根目录: {out_root}")

    done = skipped = failed = 0
    t_start = time.perf_counter()
    for idx, (sp_name, input_csv) in enumerate(runs, 1):
        rel = f"{sp_name}/{input_csv.parent.name}/{input_csv.stem}"
        out_base = out_root / sp_name / input_csv.parent.name / input_csv.stem
        if not args.force and (out_base / rrb.METRICS_NAME).is_file():
            skipped += 1
            print(f"[{idx}/{len(runs)}] ⏩ {rel} 已完成，跳过")
            continue
        print(f"\n[{idx}/{len(runs)}] ▶ {rel}")
        with log_file.open("a", encoding="utf-8") as handle:
            handle.write(f"\n===== {rel} =====\n")
        metrics = run_one(sp_name, input_csv, out_root, log_file)
        if metrics["status"] == "ok":
            done += 1
            print(f"[{idx}/{len(runs)}] ✅ {rel} "
                  f"({metrics['elapsed_sec']:.0f}s | "
                  f"富集 {metrics['gokegg_genes_merged_n']}"
                  f"/{metrics['n_input_genes']} "
                  f"= {metrics['gokegg_merged_prop']:.2%} | "
                  f"映射 {metrics['mapped_genes_n']}"
                  f"/{metrics['n_input_genes']} "
                  f"= {metrics['mapped_prop']:.2%})")
        else:
            failed += 1
            print(f"[{idx}/{len(runs)}] ❌ {rel}: {metrics['skip_reason']}")

    summary_path = rebuild_summary(out_root, summary_name)
    total_min = (time.perf_counter() - t_start) / 60
    print(f"\n[batch] 本次新跑 {done} | 跳过(已完成) {skipped} | 失败 {failed} | "
          f"耗时 {total_min:.1f} min")
    print(f"[batch] 汇总表: {summary_path}")


if __name__ == "__main__":
    main()
