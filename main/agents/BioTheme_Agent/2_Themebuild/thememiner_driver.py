#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""2_Themebuild driver: 从合并 GO/KEGG 富集 JSON 构建 ThemeMiner 主题。

自 main/run_thememiner.py 迁入（该旧驱动已删除），编排+缓存逻辑与
三个 step 分析模块 (step1_kappa_clustering / step2_core_terms /
step3_llm_theme) 同目录存放。默认读取 <output_name>/enrich_agent/
rescue_filter/ 下 enrich_driver 产出的 go/kegg_sig_merged.json，
工作区与产物在 <output_name>/thememiner_agent/（旧布局目录名，
run_BioTheme_Agent.py 运行后统一发布到新 agent 布局）。

Standalone 用法:
    python main/agents/BioTheme_Agent/2_Themebuild/thememiner_driver.py ^
      --output_name out\M_vs_CK_analysis ^
      --input_genes input\bnapus\SSR\M_vs_CK_filtered_genes.csv

LLM 配置从 main/.env 读取 (GLM_BASE_URL / GLM_API_KEY / GLM_MODEL_NAME，旧键 BASE_URL /
API_KEY / MODEL 回退)，可用 --api_url / --api_key / --model 覆盖。
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import importlib
import json
import os
import sys
from pathlib import Path
from typing import Any

from dotenv import load_dotenv

# 本模块位于 main/agents/BioTheme_Agent/2_Themebuild/ 下，main/ 在上四级；
# 三个 step 模块经绝对点路径 importlib 导入，需要 main/ 在 sys.path。
MAIN_DIR = Path(__file__).resolve().parents[3]
if str(MAIN_DIR) not in sys.path:
    sys.path.insert(0, str(MAIN_DIR))
load_dotenv(MAIN_DIR / ".env")

THEMEMINER_RUN_SCHEMA_VERSION = "thememiner-run-v3"
THEMEMINER_PROMPT_SCHEMA_VERSION = "thememiner-summary-v3"


def _env(key: str, default: str = "") -> str:
    """读取 main/.env 配置项（兼容带引号/首尾空白）。"""
    val = os.environ.get(key)
    return val.strip().strip('"').strip("'") if val else default

def _sha256_file(path: Path) -> str | None:
    if not path.is_file():
        return None
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _run_input_signature(
    config: dict[str, Any],
    go_terms: list[dict],
    kegg_terms: list[dict],
    go_path: Path,
    kegg_path: Path,
) -> tuple[str, dict[str, Any]]:
    input_genes = config.get("input_genes")
    effective_config = {
        "api_url": config.get("api_url") or "",
        "model": config.get("model") or "",
        "n_input_genes": config.get("n_input_genes"),
        "gpt_enabled": bool(config.get("api_key")),
        "prompt_schema_version": THEMEMINER_PROMPT_SCHEMA_VERSION,
        "category_taxonomy_version": "thememiner-category-v1",
        # step1 (kappa 聚类) 参数 —— 改动任一项都会使缓存失效并重算
        "resolution": config.get("resolution"),
        "kappa_edge": config.get("kappa_edge"),
        "q_split_threshold": config.get("q_split_threshold"),
        "min_intersection": config.get("min_intersection"),
        "max_term_size": config.get("max_term_size"),
        # step2 (核心 term 去冗余) 参数
        "kappa_redundant": config.get("kappa_redundant"),
        "n_core_max": config.get("n_core_max"),
    }
    payload = {
        "schema_version": THEMEMINER_RUN_SCHEMA_VERSION,
        "go_terms": go_terms,
        "kegg_terms": kegg_terms,
        "input_files": {
            "go": {"path": str(go_path.resolve()), "sha256": _sha256_file(go_path)},
            "kegg": {"path": str(kegg_path.resolve()), "sha256": _sha256_file(kegg_path)},
            "genes": {
                "path": str(Path(input_genes).resolve()) if input_genes else None,
                "sha256": _sha256_file(Path(input_genes)) if input_genes else None,
            },
        },
        "effective_config": effective_config,
    }
    signature_basis = {
        "schema_version": payload["schema_version"],
        "go_terms": go_terms,
        "kegg_terms": kegg_terms,
        "input_genes_sha256": payload["input_files"]["genes"]["sha256"],
        "effective_config": effective_config,
    }
    canonical = json.dumps(signature_basis, ensure_ascii=False, sort_keys=True, separators=(",", ":"))
    return hashlib.sha256(canonical.encode("utf-8")).hexdigest(), payload


def _read_manifest(path: Path) -> dict[str, Any] | None:
    try:
        value = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
        return None
    return value if isinstance(value, dict) else None


def _atomic_write_json(path: Path, value: Any) -> None:
    temp_path = path.with_suffix(path.suffix + ".tmp")
    temp_path.write_text(json.dumps(value, ensure_ascii=False, indent=2, sort_keys=True), encoding="utf-8")
    os.replace(temp_path, path)

def load_json(path: Path, required: bool) -> list[dict]:
    if not path.exists():
        if required:
            raise FileNotFoundError(f"ThemeMiner 输入文件不存在: {path}")
        return []
    with path.open("r", encoding="utf-8") as handle:
        value = json.load(handle)
    if not isinstance(value, list) or not all(isinstance(item, dict) for item in value):
        raise TypeError(f"ThemeMiner input JSON must be a list of objects: {path}")
    return value


def count_input_genes(config: dict[str, Any]) -> int | None:
    explicit = config.get("n_input_genes")
    if explicit is not None:
        return int(explicit)
    input_path = config.get("input_genes")
    if not input_path:
        return None
    path = Path(input_path)
    if not path.exists():
        raise FileNotFoundError(f"基因文件不存在: {path}")
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        values = [row[0].strip() for row in csv.reader(handle) if row and row[0].strip()]
    if values and values[0].lower() in {"gene", "genes", "gene_id", "geneid", "id"}:
        values = values[1:]
    return len(set(values))


def run_thememiner(config: dict[str, Any]) -> dict[str, Any]:
    output_base = Path(config.get("output_name", "gene_analysis"))
    enrich_dir = output_base / "enrich_agent" / "rescue_filter"
    go_path = Path(config.get("go_terms") or enrich_dir / "go_sig_merged.json")
    kegg_path = Path(config.get("kegg_terms") or enrich_dir / "kegg_sig_merged.json")
    go_terms = load_json(go_path, required=False)
    kegg_terms = load_json(kegg_path, required=False)

    theme_dir = output_base / "thememiner_agent"
    theme_dir.mkdir(parents=True, exist_ok=True)
    # 新三步流程的最终产物：step3 直接写出 evidence agent 兼容的 Thememiner.json
    # (主题列表)，不再经过 thememiner_v3.json 的中间格式。
    thememiner_path = theme_dir / "Thememiner.json"
    manifest_path = theme_dir / "thememiner_manifest.json"
    if not go_terms and not kegg_terms:
        return {
            "thememiner_path": None,
            "theme_dir": str(theme_dir),
            "output_base": str(output_base),
            "skipped_reason": "no_terms",
        }
    # LLM 凭证/模型：CLI 参数 > main/.env 的 GLM_*（GLM_BASE_URL / GLM_API_KEY /
    # GLM_MODEL_NAME），旧键 BASE_URL / API_KEY / MODEL 仅作回退，无硬编码回退。
    # ThemeMiner 的 LLM 主题命名可选（无 key 时 step3 写出 prompt 并退出）。
    api_key = config.get("api_key") or _env("GLM_API_KEY") or _env("API_KEY")
    api_url = config.get("api_url") or _env("GLM_BASE_URL") or _env("BASE_URL")
    model = config.get("model") or _env("GLM_MODEL_NAME") or _env("MODEL")
    sig_config = {**config, "api_key": api_key, "api_url": api_url, "model": model}
    input_signature, signature_payload = _run_input_signature(
        sig_config, go_terms, kegg_terms, go_path, kegg_path
    )
    manifest = _read_manifest(manifest_path)
    cached_output_valid = False
    if thememiner_path.is_file():
        try:
            cached_output_valid = isinstance(json.loads(thememiner_path.read_text(encoding="utf-8")), list)
        except (OSError, json.JSONDecodeError):
            cached_output_valid = False
    if cached_output_valid and manifest and manifest.get("run_input_signature") == input_signature:
        return {
            "thememiner_path": str(thememiner_path),
            "theme_dir": str(theme_dir),
            "output_base": str(output_base),
            "cache_hit": True,
        }

    # 新流程 = step1 (kappa 聚类) -> step2 (核心 term 去冗余) -> step3 (LLM 主题命名 +
    # 写 Thememiner.json)。三步都用 theme_dir 作为工作区，输入路径由 run_thememiner 传入。
    # 数字开头目录无法用 import 语句书写，统一走 importlib 绝对点路径。
    step1 = importlib.import_module("agents.BioTheme_Agent.2_Themebuild.step1_kappa_clustering")
    step2 = importlib.import_module("agents.BioTheme_Agent.2_Themebuild.step2_core_terms")
    step3 = importlib.import_module("agents.BioTheme_Agent.2_Themebuild.step3_llm_theme")
    step1.run(
        outdir=str(theme_dir), go_path=str(go_path), kegg_path=str(kegg_path),
        resolution=config.get("resolution"), kappa_edge=config.get("kappa_edge"),
        q_split_threshold=config.get("q_split_threshold"),
        min_intersection=config.get("min_intersection"), max_term_size=config.get("max_term_size"),
    )
    # 防御: step1 kappa 聚类无结果 (基因/term 太少, 写了 _NO_THEMES) -> 跳过 step2/3 及后续阶段
    # (run_pipeline 与 rerun_stages 检测 _NO_THEMES 后跳过 evidence/geneprioritizer/mechanism)
    if (theme_dir / "_NO_THEMES").is_file():
        return {
            "thememiner_path": None,
            "theme_dir": str(theme_dir),
            "output_base": str(output_base),
            "skipped_reason": "no_themes",
        }
    step2.run(
        outdir=str(theme_dir),
        kappa_redundant=config.get("kappa_redundant"), n_core_max=config.get("n_core_max"),
    )
    step3.run(outdir=str(theme_dir), api_url=api_url, api_key=api_key, model=model,
              batch_min_modules=config.get("llm_batch_min_modules"),
              batch_size=config.get("llm_batch_size"),
              batch_workers=config.get("llm_batch_workers"),
              dedup_max_rounds=config.get("llm_dedup_max_rounds"),
              # 物种上下文: 供 step3 组装 "Experimental context"（此前硬编码为油菜，
              # 导致小麦/水稻等物种的主题命名被误导）
              species=config.get("species"),
              species_id=config.get("species_id"),
              species_ref_csv=config.get("species_ref_csv"))
    if not thememiner_path.is_file():
        raise RuntimeError(f"ThemeMiner did not produce its final output: {thememiner_path}")
    agent_manifest = _read_manifest(manifest_path) or {}
    agent_manifest.update({
        "run_schema_version": THEMEMINER_RUN_SCHEMA_VERSION,
        "run_input_signature": input_signature,
        "run_input": signature_payload,
    })
    _atomic_write_json(manifest_path, agent_manifest)
    return {
        "thememiner_path": str(thememiner_path),
        "theme_dir": str(theme_dir),
        "output_base": str(output_base),
        "cache_hit": False,
    }

def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="独立运行 ThemeMiner Agent")
    parser.add_argument("--output_name", default="gene_analysis", help="输出根目录")
    parser.add_argument("--go_terms", default=None, help="go_sig_merged.json 路径")
    parser.add_argument("--kegg_terms", default=None, help="kegg_sig_merged.json 路径")
    parser.add_argument("--input_genes", default=None, help="用于计算输入基因数的原始 CSV")
    parser.add_argument("--n_input_genes", type=int, default=None, help="显式指定输入基因数")
    parser.add_argument("--api_url", default=None, help="覆盖 main/.env BASE_URL")
    parser.add_argument("--api_key", default=None, help="覆盖 main/.env API_KEY")
    parser.add_argument("--model", default=None, help="覆盖 main/.env MODEL")
    # --- step1 (kappa 聚类) 参数 ---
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
    # --- step2 (核心 term 去冗余) 参数 ---
    parser.add_argument("--kappa_redundant", type=float, default=0.50,
                        help="step2 模块内判定冗余的 kappa 阈值 (默认 0.50)")
    parser.add_argument("--n_core_max", type=int, default=5,
                        help="step2 每模块保留的核心 term 上限 (默认 5)")
    # --- step3 LLM 主题命名分批并发参数 (None = 用 agent 内置默认) ---
    parser.add_argument("--llm_batch_min_modules", type=int, default=None,
                        help="step3 送 LLM 模块数超过此值才分批并发 (默认 20; 设极大值强制单次路径)")
    parser.add_argument("--llm_batch_size", type=int, default=None,
                        help="step3 分批时每批模块数 (默认 16)")
    parser.add_argument("--llm_batch_workers", type=int, default=None,
                        help="step3 分批并发数, GLM 429 退避安全线内 (默认 3)")
    parser.add_argument("--llm_dedup_max_rounds", type=int, default=None,
                        help="step3 跨批重名重命名的最大轮次 (默认 3, 超出用模块号后缀兜底)")
    return parser

def main() -> None:
    result = run_thememiner(vars(build_parser().parse_args()))
    print(f"ThemeMiner: {result['thememiner_path'] or 'skipped (no GO/KEGG terms)'}")

if __name__ == "__main__":
    main()
