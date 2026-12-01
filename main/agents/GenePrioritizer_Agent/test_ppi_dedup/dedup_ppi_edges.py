#!/usr/bin/env python3
"""跨主题 PPI 互作去重 —— GenePrioritizer_Agent 测试代码（1/2）。

背景: run_theme_ppi.py 聚合 all_themes_ppi_edges.tsv 时, 同一对基因的互作边
按设计在每个 Theme 各保留一份 ("Repeated gene pairs are retained once per
Theme")。3_Gene_Rank 的 build_adjacency 对重复边累加权重, 导致 network 腿的
degree = Σ_主题 (该主题内伙伴数) —— 跨主题共享的互作对被重复计数。

本模块把边表按**无序基因对**去重: 一对基因只保留一行 (取最高 score),
并记录该互作出现在多少个 Theme (n_themes) 作为溯源。去重后的边表可直接
用 gene_rank.py --network 传入, 量化去重对最终 RRA 排名的影响。

用法:
  python dedup_ppi_edges.py --input <all_themes_ppi_edges.tsv> \
                            --output <deduped.tsv> [--selftest]
"""

from __future__ import annotations

import argparse
import csv
from pathlib import Path
from typing import Any

HEADER = ["gene1", "gene2", "protein1", "protein2", "score", "n_themes", "themes"]


def pair_key(gene1: str, gene2: str) -> tuple[str, str]:
    """无序基因对规范化: (a,b) 与 (b,a) 映射到同一个 key。"""
    return (gene1, gene2) if gene1 <= gene2 else (gene2, gene1)


def dedup_edges(rows: list[dict[str, str]]) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    """按无序基因对去重。返回 (去重后的行, 统计信息)。

    - 同一对基因跨 Theme 重复 → 合并, score 取最大值, 累计出现过的 Theme;
    - 方向翻转 (a,b)/(b,a) 同样合并;
    - 自环 (gene1 == gene2) 丢弃并计数;
    - score 非法的边丢弃并计数 (与 read_theme_edges 的容错一致)。
    """
    merged: dict[tuple[str, str], dict[str, Any]] = {}
    stats = {
        "input_rows": len(rows),
        "dropped_selfloop": 0,
        "dropped_bad_score": 0,
        "cross_theme_duplicates_merged": 0,
        "direction_flips_merged": 0,
    }
    for row in rows:
        gene1 = str(row.get("gene1", "")).strip()
        gene2 = str(row.get("gene2", "")).strip()
        theme = str(row.get("theme_id", "")).strip()
        if not gene1 or not gene2:
            continue
        if gene1 == gene2:
            stats["dropped_selfloop"] += 1
            continue
        try:
            score = float(row.get("score", ""))
        except (TypeError, ValueError):
            stats["dropped_bad_score"] += 1
            continue
        key = pair_key(gene1, gene2)
        if key not in merged:
            merged[key] = {
                "gene1": key[0],
                "gene2": key[1],
                "protein1": str(row.get("protein1", "")).strip(),
                "protein2": str(row.get("protein2", "")).strip(),
                "score": score,
                "n_themes": 0,
                "themes": [],
            }
        else:
            stats["cross_theme_duplicates_merged"] += 1
            if (row.get("gene1", "").strip(), row.get("gene2", "").strip()) != key:
                stats["direction_flips_merged"] += 1
            # 无序对的两行蛋白 id 顺序可能相反; 统一成 key 顺序再存
            rec = merged[key]
            p1 = str(row.get("protein1", "")).strip()
            p2 = str(row.get("protein2", "")).strip()
            if (row.get("gene1", "").strip(), row.get("gene2", "").strip()) != key:
                p1, p2 = p2, p1
            rec["protein1"] = rec["protein1"] or p1
            rec["protein2"] = rec["protein2"] or p2
            rec["score"] = max(rec["score"], score)
        rec = merged[key]
        if theme and theme not in rec["themes"]:
            rec["themes"].append(theme)
    deduped = []
    for rec in merged.values():
        rec["n_themes"] = len(rec["themes"])
        rec["themes"] = "|".join(rec["themes"])
        deduped.append(rec)
    stats["output_rows"] = len(deduped)
    return deduped, stats


def read_edge_tsv(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_edge_tsv(path: Path, rows: list[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        handle.write("\t".join(HEADER) + "\n")
        for row in sorted(rows, key=lambda r: (r["gene1"], r["gene2"])):
            handle.write("\t".join(str(row.get(col, "")) for col in HEADER) + "\n")


def selftest() -> None:
    """最小单元测试: 验证跨 Theme 合并 / 方向翻转 / 自环 / 独立互作。"""
    rows = [
        {"theme_id": "M01", "gene1": "A", "gene2": "B", "score": "0.5", "protein1": "pA", "protein2": "pB"},
        {"theme_id": "M03", "gene1": "A", "gene2": "B", "score": "0.9", "protein1": "pA", "protein2": "pB"},
        {"theme_id": "M02", "gene1": "B", "gene2": "A", "score": "0.7", "protein1": "pB", "protein2": "pA"},
        {"theme_id": "M01", "gene1": "C", "gene2": "C", "score": "1.0", "protein1": "pC", "protein2": "pC"},
        {"theme_id": "M01", "gene1": "C", "gene2": "D", "score": "0.2", "protein1": "pC", "protein2": "pD"},
        {"theme_id": "M02", "gene1": "D", "gene2": "C", "score": "0.1", "protein1": "pD", "protein2": "pC"},
        {"theme_id": "M01", "gene1": "E", "gene2": "F", "score": "oops", "protein1": "pE", "protein2": "pF"},
    ]
    deduped, stats = dedup_edges(rows)
    by_pair = {pair_key(r["gene1"], r["gene2"]): r for r in deduped}
    assert len(deduped) == 2, f"期望 2 条去重边, 得到 {len(deduped)}"
    ab = by_pair[("A", "B")]
    assert ab["score"] == 0.9, f"score 应取最大值 0.9, 得到 {ab['score']}"
    assert ab["n_themes"] == 3 and ab["themes"] == "M01|M03|M02", ab
    assert ab["protein1"] == "pA" and ab["protein2"] == "pB", ab  # 方向统一
    cd = by_pair[("C", "D")]
    assert cd["n_themes"] == 2 and cd["score"] == 0.2, cd
    assert stats["dropped_selfloop"] == 1 and stats["dropped_bad_score"] == 1, stats
    assert stats["direction_flips_merged"] == 2, stats  # (B,A) 与 (D,C) 两次方向翻转
    print("[selftest] 全部断言通过 ✓")


def main() -> int:
    parser = argparse.ArgumentParser(description="跨主题 PPI 互作去重 (无序基因对级)")
    parser.add_argument("--input", help="all_themes_ppi_edges.tsv 路径")
    parser.add_argument("--output", help="去重后边表输出路径")
    parser.add_argument("--selftest", action="store_true", help="只跑内置单元测试")
    args = parser.parse_args()
    if args.selftest:
        selftest()
        return 0
    if not args.input or not args.output:
        parser.error("--input 与 --output 必填 (或使用 --selftest)")
    rows = read_edge_tsv(Path(args.input))
    deduped, stats = dedup_edges(rows)
    write_edge_tsv(Path(args.output), deduped)
    print("[dedup] " + " | ".join(f"{k}={v}" for k, v in stats.items()))
    print(f"[dedup] 去重边表 -> {args.output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
