#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""Run the InputParse_Agent (输入基因表识别 + 拆分提取) independently.

调用 main/agents/InputParse_Agent/1_Detect_extract/input_profiler.py:

    1. 识别输入基因表类型:
         gene_only    只有基因 ID (单列, 或多列但无 logFC/表达量信号) — 零 LLM
         de           含 logFC 差异表达结果
         expression   无 logFC 但有表达量列 (baseMean/TPM/FPKM/counts ...)
    2. 多列且含信号时: 代码检测 + LLM 判断 (GLM_*) 融合定案, LLM 失败自动回退代码结果
    3. 拆分提取 (缓存于输入文件同目录 <stem>.parsed/):
         genes.csv             单列 gene, 去重保序 (恒生成)
         de_table.csv          gene, logFC, padj?, baseMean? + 其余列原名保留
         expression_table.csv  gene, expression, <其余列原名保留>
         input_profile.json    判定过程与产物清单 (sha256 缓存键, --force 重算)

用法:
    python run_InputParse_Agent.py --input_genes case/data/xxx/xxx.csv
    python run_InputParse_Agent.py --input_genes a.csv --no_llm --force
    python run_InputParse_Agent.py --input_genes a.csv --logfc_col 'xxx_FC'   # 手动覆盖

与 pipeline 集成: run_pipeline.py 在各阶段前自动运行本 runner, 并把 manifest
副本发布到 <output_name>/InputParse_Agent/input_profile.json, 供
run_GenePrioritizer_Agent.py / run_Mechanism_Agent.py 独立运行时自动发现
派生 DE 表 / 表达量表。

LLM 隐私提示: 判定会把表头、列画像与前 5 行样例发送到 main/.env 配置的
GLM 服务端; --no_llm 可完全关闭。
"""

from __future__ import annotations

import argparse
import shutil
import sys
import time
from pathlib import Path

ROOT_DIR = Path(__file__).resolve().parent
MAIN_DIR = ROOT_DIR / "main"
PROFILER = (MAIN_DIR / "agents" / "InputParse_Agent" / "1_Detect_extract"
            / "input_profiler.py")

# Windows 控制台默认 GBK; 统一 UTF-8 防中文打印报错
for _stream in (sys.stdout, sys.stderr):
    try:
        _stream.reconfigure(encoding="utf-8")
    except (AttributeError, ValueError):
        pass

sys.path.insert(0, str(PROFILER.parent))
from input_profiler import build_parser, profile_input  # noqa: E402


def publish_manifest(manifest: dict, output_name: str | None) -> None:
    """把 manifest 副本发布到 <output_name>/InputParse_Agent/, 供下游 runner 发现。"""
    if not output_name:
        return
    dest = Path(output_name) / "InputParse_Agent"
    dest.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(Path(manifest["outputs"]["genes_csv"]).parent / "input_profile.json",
                    dest / "input_profile.json")
    print(f"[InputParse_Agent] manifest 副本: {dest / 'input_profile.json'}")


def main() -> None:
    parser = build_parser()
    # --output_name: pipeline 传入, 用于发布 manifest 副本 (独立运行可省略)
    parser.add_argument("--output_name", default=None, help=argparse.SUPPRESS)
    args = parser.parse_args()

    t0 = time.perf_counter()
    manifest = profile_input(
        args.input_genes, args.out_dir,
        input_type=args.input_type, gene_col=args.gene_col,
        logfc_col=args.logfc_col, padj_col=args.padj_col, expr_cols=args.expr_cols,
        use_llm=not args.no_llm, api_url=args.api_url, api_key=args.api_key,
        model=args.llm_model, force=args.force,
    )
    publish_manifest(manifest, args.output_name)
    print(f"[timing] InputParse_Agent/1_Detect_extract\t{time.perf_counter() - t0:.1f}")


if __name__ == "__main__":
    main()
