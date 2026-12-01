#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""3_Gene_annotate driver: 从原始基因 CSV 运行基因 ID 解析 + 功能注释。

自 main/run_geneprofiler.py 迁入（该旧驱动已删除），编排逻辑与
分析类 agents/BioTheme_Agent/3_Gene_annotate/gene_annotation.py
(GeneProfiler) 同目录存放。产物在 <output_name>/geneprofiler_agent/
（旧布局目录名，run_BioTheme_Agent.py 运行后统一发布到新布局
BioTheme_Agent/3_Gene_annotate/）：
GeneProfiler.json (基因功能注释表) 与 gene_id_conversion_map.csv (ID 转换表)。

Standalone 用法:
    python main/agents/BioTheme_Agent/3_Gene_annotate/geneprofiler_driver.py ^
      --input_genes input\bnapus\SSR\M_vs_CK_filtered_genes.csv ^
      --output_name out\M_vs_CK_analysis ^
      --species_id 3708 ^
      --genome_token ZS11.v0
"""

from __future__ import annotations

import argparse
import csv
import importlib
import os
import sys
from pathlib import Path
from typing import Any

# 数据目录解析：优先 GENEAGENT_MAIN_DIR（由 geneagent.run_agent 依快照根的
# main_dir.txt 设置），指向仓库 main/（species/ 注释数据、embedding_model/）。
# 回退沿父目录向上找含 species/ 的祖先（直接以脚本方式运行本文件时仍可用）。


def _default_main_dir() -> Path:
    env = os.environ.get("GENEAGENT_MAIN_DIR")
    if env:
        return Path(env)
    cur = Path(__file__).resolve()
    for anc in cur.parents:
        if (anc / "species").is_dir() and (anc / "embedding_model").is_dir():
            return anc
    return cur.parents[3]


MAIN_DIR = _default_main_dir()
for _p in (str(MAIN_DIR), str(MAIN_DIR / "utils")):
    if _p not in sys.path:
        sys.path.insert(0, _p)


def read_genes(path: str) -> list[str]:
    gene_path = Path(path)
    if not gene_path.exists():
        raise FileNotFoundError(f"基因文件不存在: {gene_path}")
    with gene_path.open("r", encoding="utf-8-sig", newline="") as handle:
        return [row[0].strip() for row in csv.reader(handle) if row and row[0].strip()]


def resolve_genes(genes: list[str], config: dict[str, Any]) -> dict[str, Any]:
    from genome_resolver import ReferenceGenomeResolver

    species_id = str(config.get("species_id", "3702"))
    genome_token = config.get("genome_token")
    if not genome_token:
        raise ValueError("genome_token is required")
    gokegg_dir = str(config.get("gokegg_dir", MAIN_DIR / "species" / "gokegg"))
    gene_info_dir = str(config.get("gene_info_dir", MAIN_DIR / "species" / "gene-info"))
    id_xref_dir = str(config.get("id_xref_dir", MAIN_DIR / "species" / "id_xref"))

    resolver = ReferenceGenomeResolver(
        str(config.get("species_ref_csv", MAIN_DIR / "species" / "species_reference_genomes.csv")),
        gokegg_dir,
        gene_info_dir,
        id_xref_dir,
        species_id=species_id,
        genome_token=genome_token,
    )
    resolved = resolver.resolve(genes)
    return {
        **resolved,
        "species_id": resolved.get("taxid") or species_id,
        "gokegg_csv": resolved["gokegg_path"],
    }


def run_geneprofiler(config: dict[str, Any]) -> dict[str, Any]:
    genes = read_genes(config["input_genes"])
    resolved = resolve_genes(genes, config)
    output_base = Path(config.get("output_name", "gene_analysis"))
    output_dir = output_base / "geneprofiler_agent"
    output_dir.mkdir(parents=True, exist_ok=True)

    profiler_path = output_dir / "GeneProfiler.json"
    mapping = resolved["gene_id_mapping"]
    conversions = [
        {
            "original_gene_id": item.get("input_gene"),
            "converted_gene_id": item.get("converted_gene"),
            "namespace": item.get("namespace", ""),
        }
        for item in mapping
        if item.get("converted") and item.get("input_gene") != item.get("converted_gene")
    ]
    conversion_path = None
    if conversions:
        conversion_path = output_dir / "gene_id_conversion_map.csv"
        with conversion_path.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(
                handle,
                fieldnames=["original_gene_id", "converted_gene_id", "namespace"],
            )
            writer.writeheader()
            writer.writerows(conversions)

    # 幂等性上收到工具层（geneagent.tools 以参数哈希判定是否重算），此处不再做
    # "GeneProfiler.json 存在即跳过" 的原始缓存 —— 那会让输入变化后的重跑静默
    # 复用旧注释。
    gene_info_path = Path(resolved["gene_info_path"])
    if not gene_info_path.exists():
        raise FileNotFoundError(f"基因功能注释文件不存在: {gene_info_path}")
    # 同目录 gene_annotation.py（数字开头目录无法出现在 import 语句里）：
    # 直接以脚本运行时本目录已在 sys.path；被外部加载时补入再导入。
    _here = str(Path(__file__).resolve().parent)
    if _here not in sys.path:
        sys.path.insert(0, _here)
    from gene_annotation import GeneProfiler

    profiler = GeneProfiler(
        gene_info_path=str(gene_info_path),
        input_genes=genes,
        gene_id_mapping=mapping,
        species=resolved["species_id"],
    )
    profiler.get_uniprot_info().to_json(profiler_path, indent=2)

    return {
        "genes": genes,
        "gene_profiler_path": str(profiler_path),
        "conversion_map_path": str(conversion_path) if conversion_path else None,
        "output_base": str(output_base),
    }


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="独立运行 GeneProfiler Agent")
    parser.add_argument("--input_genes", required=True, help="单列、无表头的基因 CSV")
    parser.add_argument("--output_name", default="gene_analysis", help="输出根目录")
    parser.add_argument("--species_id", default="3702", help="物种 NCBI Taxonomy ID")
    parser.add_argument("--genome_token", required=True, help="参考基因组 token，例如 ZS11.v0 或 NCBI")
    parser.add_argument("--gokegg_dir", default=str(MAIN_DIR / "species" / "gokegg"))
    parser.add_argument("--gene_info_dir", default=str(MAIN_DIR / "species" / "gene-info"))
    parser.add_argument("--id_xref_dir", default=str(MAIN_DIR / "species" / "id_xref"))
    parser.add_argument(
        "--species_ref_csv",
        default=str(MAIN_DIR / "species" / "species_reference_genomes.csv"),
    )
    return parser


def main() -> None:
    config = vars(build_parser().parse_args())
    result = run_geneprofiler(config)
    print(f"GeneProfiler: {result['gene_profiler_path']}")


if __name__ == "__main__":
    main()
