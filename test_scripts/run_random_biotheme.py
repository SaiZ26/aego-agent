#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""随机基因集批量运行 BioTheme_Agent（跳过 LLM 主题命名）。

对 radom_genes/<taxid>/random_genes_{1..5}.csv 逐个运行
aego-agent/run_BioTheme_Agent.py 的四阶段流水线（物种注释数据取自
aego-agent/307-data/307-species/）：

    1_Enrich         本地 GO/KEGG 富集 + 定量 rescue（与真实数据流程一致）
    2_Themebuild     kappa 聚类 + 核心 term 去冗余（LLM 命名被禁用）
    3_Gene_annotate  基因功能注释
    4_Evidence_map   三阶段基因-主题证据映射

LLM 禁用机制（两重保险，不影响其余阶段）：
    1) monkeypatch step3_llm_theme.call_glm -> 恒返回 None，不发起任何请求；
    2) 预写 thememiner_agent/03_module_themes_manual.json = []，step3 读入空
       manual 后对所有模块走内置的"单核心 term 描述即主题"回退，正常产出
       03_module_themes.csv + Thememiner.json。下游 evidence 默认
       theme_text_mode=anchors（用核心 term 文本），不依赖 LLM 主题名。

每个 run 的指标（富集基因数/比例、映射基因数/比例等）写入
<out>/<taxid>/<文件名>/_random_run_metrics.json 作为完成标志（断点续跑），
批次结束汇总 <out>/summary.csv。随机基因常常无显著 term → 主题阶段返回
no_terms/no_themes 属正常结果（映射比例记 0），不算失败。

用法:
    python run_random_biotheme.py --limit 2 --file_filter random_genes_1  # 冒烟
    python run_random_biotheme.py --species_ids 2711 3702 39947          # 指定物种
    python run_random_biotheme.py                                        # 全量 307×5（顺序）
    # 并行分片（每实例一个物种子集，断点续跑互不影响）:
    for i in $(seq 1 8); do
        nohup python run_random_biotheme.py --shard $i/8 --shard_id w$i \
            >> random-out/shard_w$i.log 2>&1 &
    done
    python run_random_biotheme.py --summary_only   # 全部结束后合并 summary.csv
"""

from __future__ import annotations

import argparse
import csv
import importlib
import json
import sys
import time
import traceback
from pathlib import Path

# 避免 numpy(MKL)+torch 的 OpenMP duplicate-lib 崩溃；须在 import torch 之前设置。
import os
os.environ.setdefault("KMP_DUPLICATE_LIB_OK", "TRUE")

HERE = Path(__file__).resolve().parent                  # /data7/QYYang/saiz/0-saiz25
AEGO = HERE / "aego-agent"
DATA307 = AEGO / "307-data" / "307-species"
RADOM_GENES = HERE / "radom_genes"
DEFAULT_OUT = HERE / "random-out"
METRICS_NAME = "_random_run_metrics.json"

# 导入 run_BioTheme_Agent（其 import 时把 main/ 与 main/utils 放进 sys.path）
sys.path.insert(0, str(AEGO))
import run_BioTheme_Agent as rba  # noqa: E402

enrich_driver = importlib.import_module(
    "agents.BioTheme_Agent.1_Enrich.enrich_driver")
thememiner_driver = importlib.import_module(
    "agents.BioTheme_Agent.2_Themebuild.thememiner_driver")
step3_llm = importlib.import_module(
    "agents.BioTheme_Agent.2_Themebuild.step3_llm_theme")


# =========================================================
# LLM 禁用（保险 1）：call_glm 恒返回 None
# =========================================================
def _no_llm_call(system_prompt, user_prompt):
    print("[no-LLM] step3 主题命名已禁用（call_glm 被 monkeypatch 为恒 None）")
    return None


step3_llm.call_glm = _no_llm_call


# =========================================================
# 物种表：taxid -> {genome_token, species_latin}
# =========================================================
def load_species_map() -> dict[str, dict[str, str]]:
    mapping: dict[str, dict[str, str]] = {}
    with open(DATA307 / "species_reference_genomes.csv", encoding="utf-8-sig",
              newline="") as handle:
        for row in csv.DictReader(handle):
            tax = (row.get("taxid") or "").strip()
            if tax:
                mapping[tax] = {
                    # 307 物种表 gokegg_file 均为 <taxid>.csv，genome_resolver
                    # 据此判 is_ncbi=True，公开 token 恒为 "NCBI"（表里的 GCA
                    # token 反而会因 public_token 不匹配而报错）。
                    "genome_token": "NCBI",
                    "species_latin": (row.get("species_latin") or "").strip(),
                }
    return mapping


def base_config() -> dict:
    """以 run_BioTheme_Agent 的 CLI 默认值为基线（与真实运行保持一致）。"""
    config = vars(rba.build_parser().parse_args([]))
    config["use_local_go_db"] = True
    config["use_local_kegg_db"] = True
    return config


def read_input_genes(path: Path) -> set[str]:
    """读单列基因 csv（容忍表头），与 thememiner.count_input_genes 同规则。"""
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        values = [r[0].strip() for r in csv.reader(handle) if r and r[0].strip()]
    if values and values[0].lower() in {"gene", "genes", "gene_id", "geneid", "id"}:
        values = values[1:]
    return set(values)


def _load_json_list(path: Path) -> list[dict]:
    if not path.is_file():
        return []
    try:
        value = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
        return []
    return value if isinstance(value, list) else []


def collect_metrics(out_base: Path, input_csv: Path, status: str,
                    skip_reason: str, elapsed: float) -> dict:
    """从各阶段产物提取两个比例的分子分母（发布新布局前的旧目录名）。"""
    n_input = len(read_input_genes(input_csv))
    row: dict = {
        "status": status,
        "skip_reason": skip_reason,
        "elapsed_sec": round(elapsed, 1),
        "n_input_genes": n_input,
    }

    # --- 1_Enrich: 显著 term 数 + 富集基因并集 ---
    rescue_dir = out_base / "enrich_agent" / "rescue_filter"
    go_terms = _load_json_list(rescue_dir / "go_sig_merged.json")
    kegg_terms = _load_json_list(rescue_dir / "kegg_sig_merged.json")
    row["n_go_terms_merged"] = len(go_terms)
    row["n_kegg_terms_merged"] = len(kegg_terms)
    go_sig = [t for t in go_terms if t.get("significant")]
    kegg_sig = [t for t in kegg_terms if t.get("significant")]
    row["n_go_terms_sig"] = len(go_sig)
    row["n_kegg_terms_sig"] = len(kegg_sig)
    genes_all: set[str] = set()
    genes_sig: set[str] = set()
    for term in go_terms + kegg_terms:
        genes_all.update(term.get("genes") or [])
        if term.get("significant"):
            genes_sig.update(term.get("genes") or [])
    row["gokegg_genes_merged_n"] = len(genes_all)
    row["gokegg_genes_sig_n"] = len(genes_sig)

    # --- 2_Themebuild: 主题数 ---
    themes = _load_json_list(out_base / "thememiner_agent" / "Thememiner.json")
    row["n_themes"] = len(themes)

    # --- 4_Evidence_map: 映射基因覆盖 ---
    coverage_path = out_base / "evidence_agent" / "theme_mappings_result.json"
    row["mapped_genes_n"] = 0
    row["total_mapped_pairs"] = 0
    if coverage_path.is_file():
        try:
            result = json.loads(coverage_path.read_text(encoding="utf-8"))
            cov = result.get("gene_coverage", {}) or {}
            row["mapped_genes_n"] = int(cov.get("unique_mapped_genes", 0) or 0)
            row["total_mapped_pairs"] = int(cov.get("total_mapped_pairs", 0) or 0)
        except (OSError, json.JSONDecodeError, ValueError):
            pass

    # --- 两个比例（同一分母 = 输入唯一基因数）---
    denom = n_input or 1
    row["gokegg_merged_prop"] = round(row["gokegg_genes_merged_n"] / denom, 4)
    row["gokegg_sig_prop"] = round(row["gokegg_genes_sig_n"] / denom, 4)
    row["mapped_prop"] = round(row["mapped_genes_n"] / denom, 4)
    return row


def run_one(taxid: str, input_csv: Path, out_root: Path,
            species_info: dict[str, str], log_file: Path) -> dict:
    """单个基因集的完整四阶段运行 + 指标落盘。返回指标 dict。"""
    out_base = (out_root / taxid / input_csv.stem).resolve()
    metrics_path = out_base / METRICS_NAME
    t0 = time.perf_counter()

    config = base_config()
    config.update({
        "input_genes": str(input_csv.resolve()),
        "output_name": str(out_base),
        "species": species_info["species_latin"] or taxid,
        "species_id": taxid,
        "genome_token": species_info["genome_token"],
        "gokegg_dir": str(DATA307 / "go-kegg"),
        "gene_info_dir": str(DATA307 / "gene-info"),
        "id_xref_dir": str(DATA307 / "id_mapping"),
        "species_ref_csv": str(DATA307 / "species_reference_genomes.csv"),
    })

    status, skip_reason = "ok", ""
    try:
        # 运行期兼容: 驱动只认旧目录名, 先把新布局结果搬回旧名
        rba._adopt_legacy_layout(out_base)
        # LLM 禁用（保险 2）: 空 manual -> step3 对全部模块走 term 描述回退
        theme_dir = out_base / "thememiner_agent"
        theme_dir.mkdir(parents=True, exist_ok=True)
        manual = theme_dir / "03_module_themes_manual.json"
        if not manual.is_file():
            manual.write_text("[]", encoding="utf-8")

        enrich_driver.run_enrich(config)
        theme_result = thememiner_driver.run_thememiner(config)
        if theme_result.get("thememiner_path"):
            rba.step3_gene_annotate(config)
            rba.step4_evidence_map(config)
        else:
            skip_reason = theme_result.get("skipped_reason") or "no_terms"
            print(f"[skip] {taxid}/{input_csv.stem}: 主题阶段跳过 ({skip_reason})")
    except Exception as exc:  # noqa: BLE001 - 单个失败不中断批次
        status, skip_reason = "error", f"{type(exc).__name__}: {exc}"
        traceback.print_exc()
        with log_file.open("a", encoding="utf-8") as handle:
            handle.write(traceback.format_exc() + "\n")

    metrics = collect_metrics(out_base, input_csv, status, skip_reason,
                              time.perf_counter() - t0)
    metrics["species_id"] = taxid
    metrics["file"] = input_csv.name

    # 统一发布到镜像 main/agents/ 的新布局（失败 run 也发布已完成的阶段）
    try:
        rba._publish_agent_layout(out_base)
    except Exception as exc:  # noqa: BLE001
        print(f"[warn] 发布新布局失败 {out_base}: {exc}")

    if status == "ok":
        metrics_path.parent.mkdir(parents=True, exist_ok=True)
        metrics_path.write_text(
            json.dumps(metrics, ensure_ascii=False, indent=2), encoding="utf-8")
    return metrics


# =========================================================
# 批量编排
# =========================================================
def gather_runs(args) -> list[tuple[str, Path]]:
    """按 CLI 过滤条件（含分片）得到 (taxid, csv) 列表。"""
    species_ids = sorted(
        d.name for d in RADOM_GENES.iterdir()
        if d.is_dir() and not d.name.startswith("."))
    if args.species_ids:
        species_ids = [t for t in args.species_ids if t in species_ids]
        missing = [t for t in args.species_ids if t not in species_ids]
        if missing:
            print(f"[warn] 未在 {RADOM_GENES} 找到物种: {missing}")
    elif args.species_file:
        wanted = [ln.strip().split("\t")[0].strip() for ln in
                  Path(args.species_file).read_text(encoding="utf-8").splitlines()
                  if ln.strip() and not ln.strip().startswith("#")]
        species_ids = [t for t in wanted if t in species_ids]
    if args.limit:
        species_ids = species_ids[: args.limit]
    if args.shard:
        try:
            i_str, n_str = args.shard.split("/")
            i, n = int(i_str), int(n_str)
            assert 1 <= i <= n
        except (ValueError, AssertionError):
            raise SystemExit(f"--shard 格式应为 I/N (1<=I<=N)，收到 {args.shard!r}")
        species_ids = species_ids[i - 1:: n]  # 步长分片，各片不相交

    runs: list[tuple[str, Path]] = []
    for taxid in species_ids:
        files = sorted((RADOM_GENES / taxid).glob("random_genes_*.csv"))
        if args.file_filter:
            files = [f for f in files if args.file_filter in f.name]
        runs.extend((taxid, f) for f in files)
    return runs


def rebuild_summary(out_root: Path, summary_name: str = "summary.csv") -> Path:
    """扫描全部 metrics 标志文件重建汇总表（幂等，续跑安全）。"""
    rows = []
    for metrics_path in sorted(out_root.glob(f"*/*/{METRICS_NAME}")):
        try:
            rows.append(json.loads(metrics_path.read_text(encoding="utf-8")))
        except (OSError, json.JSONDecodeError):
            continue
    columns = ["species_id", "file", "status", "skip_reason", "elapsed_sec",
               "n_input_genes", "n_go_terms_merged", "n_kegg_terms_merged",
               "n_go_terms_sig", "n_kegg_terms_sig", "gokegg_genes_merged_n",
               "gokegg_genes_sig_n", "n_themes", "mapped_genes_n",
               "total_mapped_pairs", "gokegg_merged_prop", "gokegg_sig_prop",
               "mapped_prop"]
    summary_path = out_root / summary_name
    with summary_path.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)
    return summary_path


def main() -> None:
    parser = argparse.ArgumentParser(
        description="随机基因集批量运行 BioTheme_Agent（跳过 LLM 主题命名）")
    parser.add_argument("--species_ids", nargs="+", default=None,
                        help="只跑这些物种 (taxid)，如 2711 3702")
    parser.add_argument("--species_file", default=None,
                        help="物种列表文件（每行 taxid 或 taxid<TAB>assembly）")
    parser.add_argument("--limit", type=int, default=None,
                        help="只跑排序后前 N 个物种（冒烟测试用）")
    parser.add_argument("--file_filter", default=None,
                        help="基因文件名模糊过滤，如 random_genes_1")
    parser.add_argument("--out", default=str(DEFAULT_OUT), help="输出根目录")
    parser.add_argument("--shard", default=None, metavar="I/N",
                        help="物种列表按步长分片取第 I 片（1 起），如 2/8；"
                             "多实例并行时各片不相交，输出目录互不冲突")
    parser.add_argument("--shard_id", default=None,
                        help="实例标识：批次日志/汇总表加后缀（summary_<id>.csv），"
                             "避免多实例并发写同名文件")
    parser.add_argument("--summary_only", action="store_true",
                        help="不运行，仅扫描全部完成标志重建 summary.csv（合并分片）")
    parser.add_argument("--force", action="store_true",
                        help="忽略完成标志强制重跑（覆盖旧结果）")
    parser.add_argument("--skip_runs", default=None,
                        help="跳过清单文件（每行 taxid/文件stem，如 300844/random_genes_2）；"
                             "命中的 run 用已有部分产物记指标并标记 "
                             "skipped_pathological_louvain，供病态大图等场景跳过")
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

    species_map = load_species_map()
    runs = gather_runs(args)
    print(f"[batch] {len(runs)} 个 run | 输出根目录: {out_root}")

    done = skipped = failed = 0
    skip_set: set[str] = set()
    if args.skip_runs:
        skip_set = {
            ln.strip() for ln in
            Path(args.skip_runs).read_text(encoding="utf-8").splitlines()
            if ln.strip() and not ln.strip().startswith("#")}
        print(f"[batch] 跳过清单: {sorted(skip_set)}")
    t_start = time.perf_counter()
    for idx, (taxid, input_csv) in enumerate(runs, 1):
        tag = f"{taxid}/{input_csv.stem}"
        out_base = out_root / taxid / input_csv.stem
        # 病态 run (如 step1 Louvain 确定性卡死): 用已有部分产物记指标并标记跳过
        if tag in skip_set and not (out_base / METRICS_NAME).is_file():
            partial = collect_metrics(out_base, input_csv, "ok",
                                      "skipped_pathological_louvain", 0.0)
            partial["species_id"] = taxid
            partial["file"] = input_csv.name
            (out_base / METRICS_NAME).parent.mkdir(parents=True, exist_ok=True)
            (out_base / METRICS_NAME).write_text(
                json.dumps(partial, ensure_ascii=False, indent=2),
                encoding="utf-8")
            skipped += 1
            print(f"[{idx}/{len(runs)}] ⏭ {tag} 在跳过清单中，已标记 "
                  f"skipped_pathological_louvain")
            continue
        if not args.force and (out_base / METRICS_NAME).is_file():
            skipped += 1
            print(f"[{idx}/{len(runs)}] ⏩ {tag} 已完成，跳过")
            continue
        info = species_map.get(taxid)
        if info is None:
            print(f"[{idx}/{len(runs)}] ❌ {tag}: 307 物种表中无 {taxid}，跳过")
            failed += 1
            continue
        print(f"\n[{idx}/{len(runs)}] ▶ {tag} "
              f"({info['species_latin']}, token={info['genome_token']})")
        with log_file.open("a", encoding="utf-8") as handle:
            handle.write(f"\n===== {tag} =====\n")
        metrics = run_one(taxid, input_csv, out_root, info, log_file)
        if metrics["status"] == "ok":
            done += 1
            print(f"[{idx}/{len(runs)}] ✅ {tag} "
                  f"({metrics['elapsed_sec']:.0f}s | "
                  f"富集基因 {metrics['gokegg_genes_merged_n']}"
                  f"/{metrics['n_input_genes']} "
                  f"= {metrics['gokegg_merged_prop']:.2%} | "
                  f"映射基因 {metrics['mapped_genes_n']}"
                  f"/{metrics['n_input_genes']} "
                  f"= {metrics['mapped_prop']:.2%})")
        else:
            failed += 1
            print(f"[{idx}/{len(runs)}] ❌ {tag}: {metrics['skip_reason']}")

    summary_path = rebuild_summary(out_root, summary_name)
    total_min = (time.perf_counter() - t_start) / 60
    print(f"\n[batch] 本次新跑 {done} | 跳过(已完成) {skipped} | 失败 {failed} | "
          f"耗时 {total_min:.1f} min")
    print(f"[batch] 汇总表: {summary_path}")


if __name__ == "__main__":
    main()
