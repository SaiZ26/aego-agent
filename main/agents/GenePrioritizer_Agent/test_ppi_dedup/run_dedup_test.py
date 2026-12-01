#!/usr/bin/env python3
"""跨主题 PPI 去重对基因最终排名影响的测试 —— GenePrioritizer_Agent 测试代码（2/2）。

流程:
  1. 用 dedup_ppi_edges.py 把 all_themes_ppi_edges.tsv 按无序基因对去重;
  2. 准备独立 work 目录 (geneprioritizer_agent/gene_rank.json 旧布局拷贝,
     避免 _locate 向上搜索误取其它分析的输入);
  3. 用同一份证据分 (gene_rank.json) 与 DE 表, 分别以
     [raw 多重边表] / [dedup 去重边表] 跑两遍 3_Gene_Rank 的 gene_rank.py;
  4. 三方对比: 原有结果 (out 里旧的 GenePrioritizer_Agent/3_Gene_Rank,
     注意它是旧一次运行 —— 证据分快照与网络都不同) vs raw vs dedup,
     输出 top-N 重合度 / Spearman 相关 / 排名变动 / RRA 显著数到对比报告。

用法:
  python run_dedup_test.py \
    --test-data-dir ../../../out/bnapus/test \
    --de-table ../../../input-clean-new/bnapus_test/merged_DE_results_final_DEG.csv
(路径均可缺省为上述 bnapus/test 配置; 输出落在
 <test-data-dir>/ppi_dedup_test/ 下)
"""

from __future__ import annotations

import argparse
import csv
import json
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Any

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[3]                      # .../aego-agent
GENE_RANK_PY = HERE.parent / "3_Gene_Rank" / "gene_rank.py"
sys.path.insert(0, str(HERE))
from dedup_ppi_edges import dedup_edges, read_edge_tsv, write_edge_tsv  # noqa: E402

TOP_NS = (10, 20, 50, 100)


def run_gene_rank(work: Path, network: Path, out_dir: Path, de_table: Path) -> None:
    """以旧布局 work 目录为 data-root 跑一遍 scheme 3 pipeline。"""
    cmd = [
        sys.executable, str(GENE_RANK_PY),
        "--data-root", str(work),
        "--output-dir", str(out_dir),
        "--network", str(network),
        "--de-table", str(de_table),
    ]
    print("[run] " + " ".join(cmd))
    proc = subprocess.run(cmd, cwd=str(REPO_ROOT), capture_output=True, text=True)
    (out_dir / "gene_rank_stdout.log").write_text(proc.stdout, encoding="utf-8")
    if proc.returncode != 0:
        (out_dir / "gene_rank_stderr.log").write_text(proc.stderr, encoding="utf-8")
        raise RuntimeError(f"gene_rank.py 失败 (exit {proc.returncode}), 见 {out_dir}")
    print(proc.stdout.strip().splitlines()[-1])


def read_stage(path: Path, stage: int) -> dict[str, dict[str, str]]:
    """读 stage1/stage2 CSV -> {gene_id: row}。"""
    name = "stage1_network_ranking.csv" if stage == 1 else "stage2_final_ranking.csv"
    with path.open(encoding="utf-8", newline="") as handle:
        return {row["gene_id"]: row for row in csv.DictReader(handle)}


def avg_ranks(values: list[float]) -> list[float]:
    """平均秩 (并列取平均), 供 tie-corrected Spearman 使用。"""
    order = sorted(range(len(values)), key=lambda i: values[i])
    ranks = [0.0] * len(values)
    i = 0
    while i < len(order):
        j = i
        while j + 1 < len(order) and values[order[j + 1]] == values[order[i]]:
            j += 1
        avg = (i + j) / 2.0 + 1.0
        for k in range(i, j + 1):
            ranks[order[k]] = avg
        i = j + 1
    return ranks


def spearman(a: list[float], b: list[float]) -> float:
    """并列校正的 Spearman 相关 (平均秩 + Pearson)。"""
    if len(a) != len(b) or not a:
        return float("nan")
    ra, rb = avg_ranks(a), avg_ranks(b)
    n = len(a)
    ma, mb = sum(ra) / n, sum(rb) / n
    cov = sum((x - ma) * (y - mb) for x, y in zip(ra, rb))
    va = sum((x - ma) ** 2 for x in ra)
    vb = sum((y - mb) ** 2 for y in rb)
    return cov / ((va * vb) ** 0.5) if va and vb else float("nan")


def topn_overlap(rows_a: dict, rows_b: dict, n: int) -> tuple[int, set, set]:
    """两边按 rank 升序取前 n 的基因 id 集合重合度。"""
    top_a = {gid for gid, r in sorted(rows_a.items(), key=lambda kv: int(kv[1]["rank"]))[:n]}
    top_b = {gid for gid, r in sorted(rows_b.items(), key=lambda kv: int(kv[1]["rank"]))[:n]}
    return len(top_a & top_b), top_a, top_b


def rank_of(rows: dict, gid: str) -> int | None:
    row = rows.get(gid)
    return int(row["rank"]) if row else None


def degree_of(rows: dict, gid: str) -> str:
    row = rows.get(gid)
    return row["degree"] if row else ""


def compare(name_a: str, rows_a: dict, s1_a: dict,
            name_b: str, rows_b: dict, s1_b: dict) -> dict[str, Any]:
    """两份 stage2/stage1 结果的对比指标。"""
    common = sorted(set(rows_a) & set(rows_b))
    ranks_a = [float(rows_a[g]["rank"]) for g in common]
    ranks_b = [float(rows_b[g]["rank"]) for g in common]
    sig_a = sum(1 for g in common if float(rows_a[g]["rra_p"]) < 0.05)
    sig_b = sum(1 for g in common if float(rows_b[g]["rra_p"]) < 0.01)
    overlaps = {n: topn_overlap(rows_a, rows_b, n)[0] for n in TOP_NS}
    return {
        "name_a": name_a, "name_b": name_b,
        "n_common_genes": len(common),
        "spearman_rank": round(spearman(ranks_a, ranks_b), 4),
        "topN_overlap": overlaps,
        "sig_p05": (sig_a, sig_b),
        "sig_p01": (sum(1 for g in common if float(rows_a[g]["rra_p"]) < 0.01),
                    sum(1 for g in common if float(rows_b[g]["rra_p"]) < 0.01)),
        "common": common, "rows_a": rows_a, "rows_b": rows_b, "s1_a": s1_a, "s1_b": s1_b,
    }


def write_report(out_dir: Path, comparisons: list[dict[str, Any]],
                 dedup_stats: dict[str, Any], original_note: str) -> None:
    """写对比报告 markdown + 全量排名对照 CSV。"""
    lines = ["# PPI 跨主题去重对基因最终排名的影响 — 测试报告", ""]
    lines.append("## 1. 去重统计")
    lines.append("```")
    for key, value in dedup_stats.items():
        lines.append(f"{key}: {value}")
    lines.append("```")
    lines.append("")
    lines.append("## 2. 三方排名对比")
    lines.append(f"> {original_note}")
    lines.append("")
    lines.append("| 对比 | 公共基因数 | Spearman(排名) | " +
                 " | ".join(f"top{n} 重合" for n in TOP_NS) +
                 " | p<0.05 (A→B) | p<0.01 (A→B) |")
    lines.append("|---|---|---|" + "---|" * (len(TOP_NS) + 2))
    for cmp_result in comparisons:
        ov = " | ".join(str(cmp_result["topN_overlap"][n]) for n in TOP_NS)
        lines.append(
            f"| {cmp_result['name_a']} vs {cmp_result['name_b']} "
            f"| {cmp_result['n_common_genes']} | {cmp_result['spearman_rank']} | {ov} "
            f"| {cmp_result['sig_p05'][0]}→{cmp_result['sig_p05'][1]} "
            f"| {cmp_result['sig_p01'][0]}→{cmp_result['sig_p01'][1]} |")
    # 三方 top20 并排
    main_cmp = comparisons[-1] if len(comparisons) == 1 else comparisons[1]
    lines.append("")
    lines.append(f"## 3. {main_cmp['name_a']} vs {main_cmp['name_b']} — top20 并排")
    top_b = sorted(main_cmp["rows_b"].items(), key=lambda kv: int(kv[1]["rank"]))[:20]
    lines.append("| dedup rank | gene | display | RRA p | dedup degree | " +
                 f"{main_cmp['name_a']} rank | {main_cmp['name_a']} degree | rank 变化 |")
    lines.append("|---|---|---|---|---|---|---|---|")
    for gid, row in top_b:
        other_rank = rank_of(main_cmp["rows_a"], gid)
        delta = "" if other_rank is None else str(other_rank - int(row["rank"]))
        lines.append(
            f"| {row['rank']} | {gid} | {row['display_id']} | {row['rra_p']} "
            f"| {row['network_degree']} | {other_rank if other_rank is not None else '-'} "
            f"| {degree_of(main_cmp['s1_a'], gid) or '-'} | {delta} |")
    # 排名变动最大的基因
    movers = []
    for gid in main_cmp["common"]:
        ra, rb = rank_of(main_cmp["rows_a"], gid), int(main_cmp["rows_b"][gid]["rank"])
        if ra is not None:
            movers.append((abs(ra - rb), ra - rb, gid))
    movers.sort(reverse=True)
    lines.append("")
    lines.append(f"## 4. {main_cmp['name_a']} vs {main_cmp['name_b']} — 排名变动 top15")
    lines.append("| gene | display | A rank | B rank | 变化 (A-B) | A degree | B degree |")
    lines.append("|---|---|---|---|---|---|---|")
    for _, diff, gid in movers[:15]:
        ra = rank_of(main_cmp["rows_a"], gid)
        rb = int(main_cmp["rows_b"][gid]["rank"])
        lines.append(
            f"| {gid} | {main_cmp['rows_b'][gid]['display_id']} | {ra} | {rb} | {diff} "
            f"| {degree_of(main_cmp['s1_a'], gid)} | {degree_of(main_cmp['s1_b'], gid)} |")
    report = out_dir / "comparison_report.md"
    report.write_text("\n".join(lines) + "\n", encoding="utf-8")

    # 全量排名对照 CSV (三方)
    all_genes = sorted(set().union(*(set(c["rows_b"]) for c in comparisons))
                       | set(comparisons[0]["rows_a"]))
    csv_path = out_dir / "rank_comparison_full.csv"
    with csv_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["gene_id", "display_id",
                         "orig_rank", "raw_rank", "dedup_rank",
                         "raw_minus_dedup", "orig_degree", "raw_degree", "dedup_degree",
                         "raw_rra_p", "dedup_rra_p"])
        for gid in all_genes:
            orig_rank = rank_of(comparisons[0]["rows_a"], gid)
            raw_rank = rank_of(comparisons[0]["rows_b"], gid)
            dedup_row = comparisons[1]["rows_b"].get(gid) if len(comparisons) > 1 else None
            dedup_rank = int(dedup_row["rank"]) if dedup_row else None
            ref_row = dedup_row or comparisons[0]["rows_a"].get(gid)
            writer.writerow([
                gid, ref_row["display_id"] if ref_row else "",
                orig_rank if orig_rank is not None else "",
                raw_rank if raw_rank is not None else "",
                dedup_rank if dedup_rank is not None else "",
                (raw_rank - dedup_rank) if raw_rank is not None and dedup_rank is not None else "",
                degree_of(comparisons[0]["s1_a"], gid),
                degree_of(comparisons[0]["s1_b"], gid),
                degree_of(comparisons[1]["s1_b"], gid) if len(comparisons) > 1 else "",
                comparisons[0]["rows_b"][gid]["rra_p"] if gid in comparisons[0]["rows_b"] else "",
                dedup_row["rra_p"] if dedup_row else "",
            ])
    print(f"[report] {report}")
    print(f"[report] {csv_path}")


def main() -> int:
    parser = argparse.ArgumentParser(description="PPI 跨主题去重 排名影响测试")
    parser.add_argument("--test-data-dir", default=str(REPO_ROOT / "out" / "bnapus" / "test"))
    parser.add_argument("--ppi-table", default=None,
                        help="默认 <test-data-dir>/GenePrioritizer_Agent/1_Gene_PPI/all_themes/all_themes_ppi_edges.tsv")
    parser.add_argument("--gene-rank-json", default=None,
                        help="默认 <test-data-dir>/GenePrioritizer_Agent/2_Gene_evidence/gene_rank.json")
    parser.add_argument("--orig-rank-dir", default=None,
                        help="默认 <test-data-dir>/GenePrioritizer_Agent/3_Gene_Rank (原有结果, 仅作参照)")
    parser.add_argument("--de-table",
                        default=str(REPO_ROOT / "input-clean-new" / "bnapus_test" / "merged_DE_results_final_DEG.csv"))
    parser.add_argument("--out-dir", default=None,
                        help="默认 <test-data-dir>/ppi_dedup_test")
    parser.add_argument("--skip-runs", action="store_true",
                        help="跳过两遍 gene_rank (已有结果时只重算对比)")
    args = parser.parse_args()

    test_dir = Path(args.test_data_dir).resolve()
    ppi_table = Path(args.ppi_table) if args.ppi_table else (
        test_dir / "GenePrioritizer_Agent" / "1_Gene_PPI" / "all_themes" / "all_themes_ppi_edges.tsv")
    gene_rank_json = Path(args.gene_rank_json) if args.gene_rank_json else (
        test_dir / "GenePrioritizer_Agent" / "2_Gene_evidence" / "gene_rank.json")
    orig_rank_dir = Path(args.orig_rank_dir) if args.orig_rank_dir else (
        test_dir / "GenePrioritizer_Agent" / "3_Gene_Rank")
    de_table = Path(args.de_table).resolve()
    out_dir = Path(args.out_dir) if args.out_dir else test_dir / "ppi_dedup_test"
    for path, label in ((ppi_table, "PPI 边表"), (gene_rank_json, "gene_rank.json"),
                        (de_table, "DE 表"), (orig_rank_dir, "原有 3_Gene_Rank 目录")):
        if not path.exists():
            raise FileNotFoundError(f"{label} 不存在: {path}")

    # ---- 1) 去重边表 -------------------------------------------------------
    dedup_tsv = out_dir / "all_themes_ppi_edges_dedup.tsv"
    if not args.skip_runs:
        rows = read_edge_tsv(ppi_table)
        deduped, dedup_stats = dedup_edges(rows)
        write_edge_tsv(dedup_tsv, deduped)
        (out_dir / "dedup_stats.json").write_text(
            json.dumps(dedup_stats, ensure_ascii=False, indent=2), encoding="utf-8")
        print("[dedup] " + " | ".join(f"{k}={v}" for k, v in dedup_stats.items()))
    else:
        dedup_stats = json.loads((out_dir / "dedup_stats.json").read_text(encoding="utf-8"))

    # ---- 2) work 目录 (旧布局) + 两遍 gene_rank ----------------------------
    work = out_dir / "work"
    rank_raw = out_dir / "rank_raw_multiplicity"
    rank_dedup = out_dir / "rank_dedup"
    if not args.skip_runs:
        (work / "geneprioritizer_agent").mkdir(parents=True, exist_ok=True)
        shutil.copy2(gene_rank_json, work / "geneprioritizer_agent" / "gene_rank.json")
        run_gene_rank(work, ppi_table, rank_raw, de_table)     # 基线: 跨主题重复计数
        run_gene_rank(work, dedup_tsv, rank_dedup, de_table)   # 测试: 去重

    # ---- 3) 三方对比 -------------------------------------------------------
    note = ("注意: 原有结果是早期一次运行的快照 (证据分与网络边表均与当前不同, 见其 "
            "run_summary.txt: 1644 节点/15351 边), orig vs new 的差异包含'网络换源'"
            "与'证据分版本'两个混杂因素; 去重本身的净效应请看 raw vs dedup。")
    orig_s2 = read_stage(orig_rank_dir / "stage2_final_ranking.csv", 2)
    orig_s1 = read_stage(orig_rank_dir / "stage1_network_ranking.csv", 1)
    raw_s2 = read_stage(rank_raw / "stage2_final_ranking.csv", 2)
    raw_s1 = read_stage(rank_raw / "stage1_network_ranking.csv", 1)
    dedup_s2 = read_stage(rank_dedup / "stage2_final_ranking.csv", 2)
    dedup_s1 = read_stage(rank_dedup / "stage1_network_ranking.csv", 1)
    comparisons = [
        compare("orig", orig_s2, orig_s1, "raw", raw_s2, raw_s1),
        compare("raw", raw_s2, raw_s1, "dedup", dedup_s2, dedup_s1),
    ]
    write_report(out_dir, comparisons, dedup_stats, note)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
