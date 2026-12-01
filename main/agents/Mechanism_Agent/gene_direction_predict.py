"""Gene-to-phenotype direction prediction (direct judgment edition v4.1, rewritten from the v4 rule engine).

New analysis logic (four steps):
  1) Literature-presence filter: if a gene (including its homology group) has no retrieved papers at all -> discard, not sent to the LLM (unknown/no_literature);
  2) Subject filter: papers must be about "this gene or its homologs" (alias/base-name hit on this gene or a homology-group member,
     otherwise the paper is discarded); if all are discarded -> unknown/subject_filtered, not sent to the LLM;
  3) Phenotype filter: keep only papers mentioning the target phenotype (target / related / general context);
     if all are discarded -> unknown/phenotype_filtered, not sent to the LLM;
  4) Agent direct judgment: surviving papers (with pre-annotations) + gene auxiliary info (Function/GO/themes/expression/ranking)
     are handed to the LLM agent with no evidence grading; it directly outputs direction = positive / negative / unknown.

Inputs are the same as v4; outputs (<output_name>/Mechanism_Agent/04_global/, default suffix _direct):
  gene_direction_prediction.csv        main results (no evidence-grade columns)
  gene_direction_details.json          surviving papers and LLM output per gene
  gene_direction_prompts.jsonl         rendered user prompt for each gene
  gene_direction_llm_raw.jsonl         raw output and validation results of each call
  gene_direction_llm_cache.json        cache (key = sha256(model|system|user))
  gene_direction_system_prompt.txt     full system prompt

Usage:
  python main/agents/Mechanism_Agent/gene_direction_predict.py --output_name out/bnapus \
      [--llm_workers 6] [--consistency_check] [--no_llm] [--out_suffix _direct]
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import os
import random
import re
import shutil
import threading
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from copy import deepcopy
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Set, Tuple

import requests

PROJECT_ROOT = Path(__file__).resolve().parent.parent.parent  # aego-agent/main (where .env lives)
SCRIPT_NAME = "gene_direction_predict.py"
SCRIPT_VERSION = "4.1.0"
PROMPT_VERSION = 1
LLM_CACHE_VERSION = 8  # direct-judgment logic; old caches are backed up automatically

DIRECTIONS = ("positive", "negative", "unknown")
UNDET_REASONS = ("insufficient_evidence", "evidence_conflict", "cross_species_uncertain")
FILTER_STAGES = ("passed", "no_literature", "subject_filtered", "phenotype_filtered")


# --------------------------------------------------------------------------- #
# Infrastructure
# --------------------------------------------------------------------------- #
def log(message: str) -> None:
    print(f"[{time.strftime('%Y-%m-%d %H:%M:%S')}] {message}", flush=True)


def load_json(path: Path) -> Any:
    with path.open("r", encoding="utf-8") as handle:
        return json.load(handle)


def write_json(path: Path, value: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="\n") as handle:
        json.dump(value, handle, ensure_ascii=False, indent=2, sort_keys=True)
        handle.write("\n")


def clean_text(value: Any) -> str:
    if value is None:
        return ""
    text = str(value).strip()
    return "" if text.lower() in {"", "none", "null", "nan", "--"} else re.sub(r"\s+", " ", text)


def read_csv_rows(path: Path) -> List[Dict[str, str]]:
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def read_tsv_rows(path: Path) -> List[Dict[str, str]]:
    with path.open("r", encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def load_env_file(path: Path) -> None:
    """Inject key/value pairs from a .env file into the process environment (real
    environment variables already set take precedence and are not overwritten)."""
    if not path.exists():
        return
    try:
        from dotenv import load_dotenv  # type: ignore
        load_dotenv(path, override=False)
        return
    except ImportError:
        pass
    for line in path.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line or line.startswith("#") or "=" not in line:
            continue
        key, _, value = line.partition("=")
        key, value = key.strip(), value.strip().strip("'\"")
        if key and key not in os.environ:
            os.environ[key] = value


load_env_file(PROJECT_ROOT / ".env")
DEFAULT_API_URL = os.environ.get("GLM_BASE_URL", "")
DEFAULT_API_KEY = os.environ.get("GLM_API_KEY", "")
DEFAULT_MODEL = os.environ.get("GLM_MODEL_NAME", "")


# --------------------------------------------------------------------------- #
# Input paths
# --------------------------------------------------------------------------- #
def input_paths(output_base: Path, deg_table_arg: str) -> Dict[str, Path]:
    paths = {
        "stage2": output_base / "GenePrioritizer_Agent/3_Gene_Rank/stage2_final_ranking.csv",
        "gene_rank": output_base / "GenePrioritizer_Agent/2_Gene_evidence/gene_rank.json",
        "profiler": output_base / "BioTheme_Agent/3_Gene_annotate/GeneProfiler.json",
        "themes": output_base / "BioTheme_Agent/2_Themebuild/03_module_themes.csv",
        "lit_summary": output_base / "Mechanism_Agent/00_literature/literature_summary.json",
        "lit_relations": output_base / "Mechanism_Agent/lit_phenotype_relation_report.json",
        "final_evidence": output_base / "Mechanism_Agent/03_final/gene_pass_revise_evidence.csv",
        "top20": output_base / "top20.csv",
        "zs11": output_base / "zs11_gene_info_addSymbol_Did.txt",
    }
    if deg_table_arg:
        paths["deg_table"] = Path(deg_table_arg)
    else:
        candidates = [
            output_base / "Traceviz_Agent/merged_DE_results_final_DEG.csv",
            PROJECT_ROOT.parent / "input-clean-new/bnapus_test/merged_DE_results_final_DEG.csv",
        ]
        paths["deg_table"] = next((c for c in candidates if c.exists()), candidates[0])
    return paths


def check_required_inputs(paths: Dict[str, Path]) -> None:
    required_keys = ("stage2", "gene_rank", "profiler", "themes")
    missing = [str(paths[key]) for key in required_keys if not paths[key].exists()]
    if missing:
        raise FileNotFoundError("Missing required inputs (run the first 3 agents first):\n  - " + "\n  - ".join(missing))


# --------------------------------------------------------------------------- #
# Loaders for each data source
# --------------------------------------------------------------------------- #
def _valid_gene(gene_id: Any) -> bool:
    text = clean_text(gene_id)
    return bool(text) and text.lower() != "gene"


def load_stage2_rank(path: Path) -> Dict[str, Dict[str, Any]]:
    records: Dict[str, Dict[str, Any]] = {}
    for row in read_csv_rows(path):
        gene_id = clean_text(row.get("gene_id"))
        if not _valid_gene(gene_id):
            continue
        records[gene_id] = {
            "rra_rank": int(row["rank"]) if clean_text(row.get("rank")) else None,
            "display_id": clean_text(row.get("display_id")),
        }
    log(f"Loaded stage2 ranking: {len(records)} genes")
    return records


def load_gene_rank(path: Path) -> Dict[str, Dict[str, Any]]:
    data = load_json(path)
    records: Dict[str, Dict[str, Any]] = {}
    for entry in data.get("ranking", []):
        gene_id = clean_text(entry.get("gene_id"))
        if not _valid_gene(gene_id):
            continue
        records[gene_id] = {
            "final_score": entry.get("final_score"),
            "function": clean_text(entry.get("function")),
            "gene_names": clean_text(entry.get("gene_names")),
            "themes": [
                {"theme_id": clean_text(t.get("theme_id")),
                 "theme_name": clean_text(t.get("theme_name")),
                 "confidence": t.get("confidence")}
                for t in entry.get("themes", []) or []
            ],
        }
    log(f"Loaded gene_rank.json: {len(records)} genes")
    return records


def load_gene_profiler(path: Path) -> Dict[str, Dict[str, Any]]:
    data = load_json(path)
    columns = ["Function", "Family", "Domains", "Subcellular_location", "Gene Ontology", "KEGG pathway"]
    gene_col = data.get("Gene ID", {})
    records: Dict[str, Dict[str, Any]] = {}
    for idx in sorted(gene_col.keys(), key=lambda k: int(k) if str(k).isdigit() else 0):
        gene_id = clean_text(gene_col[idx])
        if not _valid_gene(gene_id):
            continue
        record: Dict[str, Any] = {"function": "", "family": "", "domains": "", "subcellular": "",
                                  "go_terms": [], "kegg_terms": []}
        for column, field in zip(columns, ["function", "family", "domains", "subcellular",
                                           "go_terms", "kegg_terms"]):
            raw = clean_text(data.get(column, {}).get(idx))
            if field in ("go_terms", "kegg_terms"):
                record[field] = [t.strip() for t in raw.split("|") if t.strip()]
            else:
                record[field] = raw
        records[gene_id] = record
    log(f"Loaded GeneProfiler: {len(records)} genes")
    return records


def load_theme_labels(path: Path) -> Dict[str, Dict[str, str]]:
    labels: Dict[str, Dict[str, str]] = {}
    for row in read_csv_rows(path):
        theme_id = clean_text(row.get("module"))
        if not theme_id:
            continue
        labels[theme_id] = {"label_en": clean_text(row.get("label_en")),
                            "label_zh": clean_text(row.get("label_zh"))}
    log(f"Loaded theme labels: {len(labels)} themes")
    return labels


def load_literature_summary(path: Path) -> Dict[str, Dict[str, Any]]:
    data = load_json(path)
    records: Dict[str, Dict[str, Any]] = {}
    for gene in data.get("genes", []):
        gene_id = clean_text(gene.get("gene_id"))
        if not _valid_gene(gene_id):
            continue
        summary = gene.get("summary") or {}
        findings = [clean_text(f) for f in (summary.get("regulatory_findings") or []) if clean_text(f)]
        records[gene_id] = {
            "phenotype_relevance": clean_text(summary.get("phenotype_relevance")),
            "regulatory_findings": findings,
        }
    log(f"Loaded literature summaries: {len(records)} genes (top-N only)")
    return records


def load_lit_relations(path: Path) -> Dict[str, Dict[str, Any]]:
    data = load_json(path)
    records: Dict[str, Dict[str, Any]] = {}
    for gene in data.get("genes", []):
        gene_id = clean_text(gene.get("gene_id"))
        if not _valid_gene(gene_id):
            continue
        papers = [
            {"pmid": clean_text(p.get("pmid")), "relation": clean_text(p.get("relation")),
             "title": clean_text(p.get("title")), "reason": clean_text(p.get("reason"))}
            for p in (gene.get("selected_papers") or [])
        ]
        records[gene_id] = {"symbol": clean_text(gene.get("symbol")), "papers": papers}
    log(f"Loaded literature relations: {len(records)} genes")
    return records


def load_final_evidence(path: Path) -> Dict[str, Dict[str, Any]]:
    records: Dict[str, Dict[str, Any]] = {}
    for row in read_csv_rows(path):
        gene_id = clean_text(row.get("gene_id"))
        if not _valid_gene(gene_id):
            continue
        flags = [f.strip() for f in clean_text(row.get("regulator_flags")).split(";") if f.strip()]
        records[gene_id] = {"regulator_flags": flags}
    log(f"Loaded final evidence csv: {len(records)} genes")
    return records


def load_top20(path: Path) -> Dict[str, Dict[str, str]]:
    records: Dict[str, Dict[str, str]] = {}
    for row in read_csv_rows(path):
        gene_id = clean_text(row.get("gene_id"))
        if not _valid_gene(gene_id):
            continue
        records[gene_id] = {
            "at_gene_id": clean_text(row.get("at_gene_id")),
            "gene_symbol": clean_text(row.get("gene_symbol")),
            "literature": clean_text(row.get("literature")),
        }
    log(f"Loaded top20.csv: {len(records)} genes")
    return records


def load_zs11_info(path: Path) -> Dict[str, Dict[str, str]]:
    records: Dict[str, Dict[str, str]] = {}
    for row in read_tsv_rows(path):
        gene_id = clean_text(row.get("ZS11 Gene ID"))
        if not _valid_gene(gene_id):
            continue
        at_names = [n.strip() for n in clean_text(row.get("At Name")).split(",") if n.strip() and n.strip() != "-"]
        records[gene_id] = {"at_gene_id": clean_text(row.get("AtGI")), "at_names": at_names}
    log(f"Loaded zs11 gene info: {len(records)} rows")
    return records


def load_de_table(path: Path) -> Dict[str, Dict[str, float]]:
    records: Dict[str, Dict[str, float]] = {}
    for row in read_csv_rows(path):
        gene_id = clean_text(row.get("gene"))
        if not _valid_gene(gene_id):
            continue
        # The DE table derived by InputParse_Agent uses the canonical column name logFC (the original table uses combined_logFC)
        lfc_raw = row.get("combined_logFC")
        if lfc_raw is None:
            lfc_raw = row.get("logFC")
        try:
            records[gene_id] = {"log2fc": float(lfc_raw or 0.0),
                                "basemean": float(row.get("baseMean") or 0.0)}
        except (TypeError, ValueError):
            continue
    log(f"Loaded DE table: {len(records)} genes")
    return records


def build_universe(*sources: Dict[str, Any]) -> List[str]:
    genes = set()
    for source in sources:
        genes.update(source.keys())
    return sorted(genes)


def resolve_symbols(universe: List[str], stage2: Dict[str, Dict[str, Any]],
                    gene_rank: Dict[str, Dict[str, Any]], top20: Dict[str, Dict[str, str]],
                    zs11: Dict[str, Dict[str, str]]) -> Dict[str, Dict[str, str]]:
    """symbol priority: stage2 display_id > top20 gene_symbol > gene_rank gene_names > zs11 At Name[0];
    at_gene_id priority: top20 > zs11 AtGI."""
    resolved: Dict[str, Dict[str, str]] = {}
    for gene_id in universe:
        symbol = (stage2.get(gene_id, {}).get("display_id")
                  or top20.get(gene_id, {}).get("gene_symbol")
                  or gene_rank.get(gene_id, {}).get("gene_names")
                  or (zs11.get(gene_id, {}).get("at_names") or [""])[0])
        at_gene_id = top20.get(gene_id, {}).get("at_gene_id") or zs11.get(gene_id, {}).get("at_gene_id", "")
        at_symbol = (zs11.get(gene_id, {}).get("at_names") or [""])[0]
        resolved[gene_id] = {"symbol": symbol, "at_gene_id": at_gene_id, "at_symbol": at_symbol}
    return resolved


# --------------------------------------------------------------------------- #
# Phenotype profile (built-in SSR profile)
# --------------------------------------------------------------------------- #
GO_STRONG_PARTICIPATION = (
    "defense response to fungus", "defense response to bacterium",
    "defense response to gram-positive bacterium", "defense response to gram-negative bacterium",
    "immune response", "innate immune response", "immune effector process",
    "systemic acquired resistance",
    "salicylic acid mediated signaling pathway",
    "jasmonic acid mediated signaling pathway",
    "ethylene-activated signaling pathway",
    "camalexin metabolic process", "camalexin biosynthetic process",
    "phytoalexin metabolic process",
    "lignin biosynthetic process", "lignin catabolic process",
    "phenylpropanoid biosynthetic process",
    "chitin binding", "chitin catabolic process", "chitinase activity",
    "glucan endo-1,3-beta-glucosidase activity",
    "pathogenesis-related protein binding",
    "antimicrobial peptide activity",
    "callose deposition in cell wall",
    "hypersensitive response",
    "respiratory burst involved in defense response",
    "peptidase inhibitor activity",
    "serine-type endopeptidase inhibitor activity", "cysteine-type endopeptidase inhibitor activity",
    "glucosinolate biosynthetic process",
    "response to fungus",
)
GO_WEAK_PARTICIPATION = (
    "defense response", "immune system process", "response to chitin",
    "glutathione metabolic process", "peroxidase activity",
    "phenylpropanoid metabolic process",
    "flavonoid biosynthetic process", "anthocyanin-containing compound biosynthetic process",
    "salicylic acid biosynthetic process", "jasmonic acid biosynthetic process",
    "ethylene biosynthetic process", "oxylipin biosynthetic process",
    "response to oxidative stress", "hydrogen peroxide catabolic process",
    "cell wall thickening", "pectinesterase activity", "polygalacturonase activity",
)
THEME_POSITIVE_EN = (
    "innate immunity", "systemic acquired resistance", "jasmon", "jasmic acid",
    "ethylene", "lignin", "phenylpropanoid", "chitin", "pathogen",
    "peptidase inhibitor", "oxylipin", "glutathione", "shikimate",
    "glucosinolate", "peroxidase", "detoxification", "oxidative stress",
    "immune", "defense",
)
THEME_POSITIVE_ZH = (
    "immunity", "disease resistance", "systemic acquired resistance", "jasmonate", "ethylene",
    "lignin", "phenylpropanoid", "chitin", "pathogen", "peptidase inhibitor",
    "oxylipin", "glutathione", "shikimate", "glucosinolate", "peroxidase",
    "detoxification", "oxidative", "defense",
)
THEME_NEGATIVE_EN = ("senescence", "auxin", "organ growth", "chlorophyll catabolic")
THEME_NEGATIVE_ZH = ("senescence", "auxin", "organ growth", "chlorophyll catabolism")

DEFAULT_PROFILE: Dict[str, Any] = {
    "version": 2,
    "trait": {
        "id": "bnapus_ssr",
        "name": "Sclerotinia sclerotiorum resistance (sclerotinia stem rot)",
        "name_zh": "Sclerotinia sclerotiorum resistance (sclerotinia stem rot)",
        "name_en": "resistance to Sclerotinia sclerotiorum (Sclerotinia stem rot)",
        "species": "Brassica napus (oilseed rape)",
        "positive_means": "When this gene's function or expression increases, resistance to Sclerotinia increases (disease-resistant).",
        "negative_means": "When this gene's function or expression increases, resistance to Sclerotinia decreases / susceptibility increases (susceptible).",
        "positive_means_zh": "When this gene's function or expression increases, resistance to Sclerotinia increases (disease-resistant).",
        "negative_means_zh": "When this gene's function or expression increases, resistance to Sclerotinia decreases / susceptibility increases (susceptible).",
        "target_species_terms": [
            "Brassica napus", r"B\. napus", "oilseed rape", "rapeseed", "canola",
            r"\bBna[ACU]\d{2}",
        ],
        "context_notes_zh": [
            "Sclerotinia sclerotiorum is a necrotrophic fungus: it kills host cells before feeding on them, so its resistance mechanisms usually differ from those against biotrophic pathogens (powdery mildew, downy mildew, viruses); transfer conclusions with caution.",
            "Oilseed rape resistance to Sclerotinia usually manifests as slower lesion expansion and lower disease index; increased susceptibility manifests as larger lesions, a higher disease index, and earlier lodging.",
            "JA/ET-mediated defenses (markers such as PDF1.2, PR-3/PR-4, ORA59) generally positively regulate resistance to necrotrophic pathogens; SA-mediated signaling (PR1 etc.) mainly targets biotrophic pathogens, and its effect on necrotrophs depends on the pathogen and the stage.",
            "Secondary metabolites such as phytoalexins (camalexin), lignin, and glucosinolates, plus cell wall reinforcement, usually strengthen chemical and physical barriers and tend to positively regulate resistance.",
            "Leaf senescence and enhanced auxin signaling are usually associated with reduced disease resistance, but these are indirect associations and cannot alone determine direction.",
        ],
    },
    "context": {
        "target_terms": ["Sclerotinia", r"S\. sclerotiorum", "stem rot", r"white mou?ld", r"\bSSR\b"],
        "related_terms": ["Botrytis", r"B\. cinerea", r"gr[ae]y mou?ld", r"necrotroph\w*",
                          "Alternaria", "Plectosphaerella", "Rhizoctonia"],
        "unrelated_terms": ["powdery mildew", "Golovinomyces", "Erysiphe", "downy mildew",
                            "Hyaloperonospora", "Pseudomonas", "Xanthomonas", "virus", "TuMV",
                            "clubroot", "Plasmodiophora", "aphid", "drought", r"\bsalt\b",
                            "salinity", r"\bcold\b", "freezing", r"\bheat\b"],
    },
    "trait_terms": {
        "core": [
            r"resist\w+", r"susceptib\w+", r"defen[cs]\w*", r"immun\w+", "disease index",
            r"lesion", r"symptom\w*", "disease severity", "virulence",
            r"pathogen(?:icity|\s+growth)",
        ],
        "proxy": [
            r"defen[cs]e[- ]related gene", r"defen[cs]e gene", r"PR gene", r"PR protein",
            r"pathogenesis-related", r"PDF1\w*", r"\bJA\b", r"jasmonat\w*", r"ethylene",
            r"\bET\b", r"salicylic acid", r"\bSA\b", r"camalexin", r"phytoalexin", r"lignin",
            r"glucosinolate", r"callose", r"antimicrobial", r"immune gene", r"signaling",
            r"oxidative burst", r"reactive oxygen",
        ],
    },
    "go": {
        "core_processes": [
            "defense response", "immune response", "innate immune response",
            "defense response to fungus", "jasmonic acid mediated signaling pathway",
            "ethylene-activated signaling pathway", "camalexin biosynthetic process",
            "phytoalexin biosynthetic process", "lignin biosynthetic process",
            "glucosinolate biosynthetic process",
        ],
        "strong_participation": list(GO_STRONG_PARTICIPATION),
        "weak_participation": list(GO_WEAK_PARTICIPATION),
    },
    "theme": {
        "positive_en": list(THEME_POSITIVE_EN),
        "positive_zh": list(THEME_POSITIVE_ZH),
        "negative_en": list(THEME_NEGATIVE_EN),
        "negative_zh": list(THEME_NEGATIVE_ZH),
    },
}

PROFILE_REGEX_FIELDS = (
    ("trait", "target_species_terms"),
    ("context", "target_terms"),
    ("context", "related_terms"),
    ("context", "unrelated_terms"),
    ("trait_terms", "core"),
    ("trait_terms", "proxy"),
)


def _deep_merge(base: Dict[str, Any], override: Dict[str, Any]) -> Dict[str, Any]:
    merged = deepcopy(base)
    for key, value in (override or {}).items():
        if isinstance(value, dict) and isinstance(merged.get(key), dict):
            merged[key] = _deep_merge(merged[key], value)
        else:
            merged[key] = deepcopy(value)
    return merged


def normalize_profile(profile: Dict[str, Any]) -> Dict[str, Any]:
    for section in ("trait", "context", "trait_terms", "go", "theme"):
        if not isinstance(profile.get(section), dict):
            raise ValueError(f"phenotype profile missing section: {section}")
    for section, field in PROFILE_REGEX_FIELDS:
        patterns = profile[section].get(field)
        if not isinstance(patterns, list) or not patterns:
            raise ValueError(f"profile.{section}.{field} must be a non-empty list of regex fragments")
        for pattern in patterns:
            if not isinstance(pattern, str):
                raise ValueError(f"profile.{section}.{field} contains a non-string item: {pattern!r}")
            try:
                re.compile(pattern, re.IGNORECASE)
            except re.error as error:
                raise ValueError(f"profile.{section}.{field} regex failed to compile: {pattern!r} ({error})")
    if not profile["go"].get("core_processes"):
        raise ValueError("profile.go.core_processes must not be empty")
    trait = profile["trait"]
    trait.setdefault("name_zh", trait.get("name", ""))
    trait.setdefault("name_en", trait.get("name", ""))
    trait.setdefault("species", "")
    trait.setdefault("positive_means_zh", trait.get("positive_means", ""))
    trait.setdefault("negative_means_zh", trait.get("negative_means", ""))
    trait.setdefault("context_notes_zh", [])
    return profile


def build_profile(args: argparse.Namespace, output_base: Path) -> Dict[str, Any]:
    profile = deepcopy(DEFAULT_PROFILE)
    if args.phenotype_profile:
        user = load_json(Path(args.phenotype_profile))
        if not isinstance(user, dict):
            raise ValueError(f"--phenotype_profile is not a JSON object: {args.phenotype_profile}")
        profile = _deep_merge(profile, user)
        log(f"Loaded phenotype profile override: {args.phenotype_profile}")
    if args.species:
        first_word = args.species.split()[0]
        profile["trait"]["target_species_terms"] = [re.escape(args.species), re.escape(first_word)]
        profile["trait"]["species"] = args.species
        log(f"Profile: target_species_terms -> ['{args.species}'] (auto-generated by --species)")
    if args.phenotype:
        profile["trait"]["name"] = args.phenotype
        profile["trait"]["name_zh"] = args.phenotype
        profile["trait"]["name_en"] = args.phenotype
        profile["trait"]["id"] = re.sub(r"\W+", "_", args.phenotype).strip("_").lower()[:60] or "custom"
        profile["trait"]["positive_means_zh"] = f"When this gene's function or expression increases, {args.phenotype} increases."
        profile["trait"]["negative_means_zh"] = f"When this gene's function or expression increases, {args.phenotype} decreases."
        log(f"Profile: trait name -> {args.phenotype} (auto-generated by --phenotype; context vocabularies unchanged)")
    if args.write_profile_template:
        out = output_base / "Mechanism_Agent" / "04_global" / "gene_direction_profile_template.json"
        write_json(out, DEFAULT_PROFILE)
        log(f"Wrote phenotype profile template -> {out}")
        raise SystemExit(0)
    return normalize_profile(profile)


# --------------------------------------------------------------------------- #
# Regex utilities and pre-annotation parsers (parsers only produce pre-annotations, never directions)
# --------------------------------------------------------------------------- #
_RX_CACHE: Dict[str, "re.Pattern[str]"] = {}


def rx(pattern: str) -> "re.Pattern[str]":
    compiled = _RX_CACHE.get(pattern)
    if compiled is None:
        compiled = re.compile(pattern, re.IGNORECASE)
        _RX_CACHE[pattern] = compiled
    return compiled


def any_hit(text: str, patterns: Iterable[str]) -> Optional[str]:
    for pattern in patterns:
        if not text:
            break
        match = rx(pattern).search(text)
        if match:
            return match.group(0)
    return None


def has_any(text: str, patterns: Iterable[str]) -> bool:
    return any_hit(text, patterns) is not None


LOSS_OF_FUNCTION_PATTERNS = (
    r"\bknock-?out\b", r"\bknock-?down\b", r"\bloss-?of-?function\b", r"\bloss\s+of\s+function\b",
    r"\bT-DNA\b", r"\bRNAi\b", r"\bsilenc\w+\b", r"\bCRISPR\b", r"\bmutant\w*\b", r"\bmutation\w*\b",
)
GAIN_OF_FUNCTION_PATTERNS = (
    r"\bover-?express\w*\b", r"\bgain-?of-?function\b", r"\bconstitutively\s+express\w*\b",
)
BNA_TOKEN_RX = re.compile(r"\bBna[A-Za-z]*\d*\.[A-Za-z0-9.]+|\bBna[ACU]\d{2}[A-Za-z0-9]*")
AT_TOKEN_RX = re.compile(r"\bAt[A-Z][A-Za-z0-9]*\d+\b|\bAT\dG\d{5}\b")
GENE_LIKE_TOKEN_RX = re.compile(r"\b[A-Z][A-Za-z]{1,11}\d+[A-Za-z0-9]*\b")
OTHER_SPECIES_RX = re.compile(
    r"\b(?:Arabidopsis|Nicotiana|Solanum|Oryza|rice|wheat|Triticum|maize|Zea\s+mays|barley|"
    r"Hordeum|soybean|Glycine\s+max|tomato|potato|Medicago|poplar|Populus|Vitis|grape|"
    r"cucumber|Cucumis|strawberry|Fragaria|apple|Malus|banana|Musa|tea\s+plant|Camellia)\b",
    re.IGNORECASE)
GO_EXPLICIT_REG_RX = re.compile(r"^(negative|positive)\s+regulation\s+of\s+(.+)$", re.IGNORECASE)
GO_BARE_REG_RX = re.compile(r"^regulation\s+of\s+(.+)$", re.IGNORECASE)
GO_RESPONSE_RX = re.compile(r"^response\s+to\s+(.+)$", re.IGNORECASE)
BASE_NAME_STRIP_RX = re.compile(r"^(?:Bna[ACU]\d{2}[a-z]?\.?|Bna)?([A-Za-z0-9_\-]+?)(?:\.[ACU]\d{2})?$")
GO_ID_STRIP_RX = re.compile(r"GO:\d+\s*!?\s*", re.IGNORECASE)
GO_EVIDENCE_STRIP_RX = re.compile(
    r"\[(?:IEA|IDA|IMP|IGI|ISS|NAS|TAS|EXP|IC|IBA|IKR|IRD|HTP|HDA|HEP|HMP)\]", re.IGNORECASE)


def detect_perturbation_words(text: str) -> Dict[str, List[str]]:
    """Perturbation-word pre-annotation: knockout-type / overexpression-type word hits (words only, no direction)."""
    loss = sorted({m.group(0) for p in LOSS_OF_FUNCTION_PATTERNS for m in rx(p).finditer(text)})
    gain = sorted({m.group(0) for p in GAIN_OF_FUNCTION_PATTERNS for m in rx(p).finditer(text)})
    return {"loss": loss, "gain": gain}


def detect_species(text: str, profile: Dict[str, Any]) -> str:
    if has_any(text, profile["trait"]["target_species_terms"]):
        return "target"
    if OTHER_SPECIES_RX.search(text):
        return "other"
    return "unknown"


def detect_context(clause: str, title: str, relation: str, profile: Dict[str, Any]) -> str:
    """Context pre-annotation: unrelated > target > related > general > (direct→target) > unknown."""
    for text in (clause, title):
        if not text:
            continue
        if has_any(text, profile["context"]["unrelated_terms"]):
            return "unrelated"
        if has_any(text, profile["context"]["target_terms"]):
            return "target"
        if has_any(text, profile["context"]["related_terms"]):
            return "related"
    for text in (clause, title):
        if text and has_any(text, (r"immun\w+", r"disease\s+resistance", r"plant\s+defen[cs]e",
                                   r"defen[cs]e\s+response", r"broad-?spectrum\s+resist\w+",
                                   r"resist\w+\s+to\s+pathogen\w*")):
            return "general"
    if relation == "direct":
        return "target"
    return "unknown"


def context_hit_words(text: str, profile: Dict[str, Any]) -> Dict[str, List[str]]:
    """Context-word hit details (words hit per target / related / unrelated category)."""
    hits: Dict[str, List[str]] = {}
    for kind in ("target", "related", "unrelated"):
        words = sorted({m.group(0) for p in profile["context"][f"{kind}_terms"]
                        for m in rx(p).finditer(text)})
        hits[kind] = words
    return hits


def derive_aliases(gene_id: str, symbols: Dict[str, str], gene_rank_entry: Dict[str, Any]) -> Dict[str, Any]:
    """Derive gene aliases and base names (used by the subject filter and profile §1)."""
    aliases: Set[str] = set()
    for value in (gene_id, symbols.get("symbol", ""), symbols.get("at_symbol", ""),
                  symbols.get("at_gene_id", ""), gene_rank_entry.get("gene_names", "")):
        for token in re.split(r"[,;/|()\s]+", clean_text(value)):
            token = token.strip(".")
            if token and len(token) >= 3:
                aliases.add(token)
                aliases.add(token.lower())
    base_names: Set[str] = set()
    for alias in list(aliases):
        match = BASE_NAME_STRIP_RX.match(alias)
        if match and match.group(1):
            base = match.group(1)
            if len(base) >= 3 and not re.fullmatch(r"G\d+\w*|AT\dG\d+", base):
                base_names.add(base)
                base_names.add(base.lower())
                if alias.upper().startswith("BNA"):
                    aliases.add("Bna" + base)
    return {"aliases": aliases, "base_names": base_names}


def _word_in(token: str, text: str) -> bool:
    """token appears as a whole word (avoids false substring hits)."""
    return re.search(rf"(?<![A-Za-z0-9]){re.escape(token)}(?![A-Za-z0-9])", text,
                     re.IGNORECASE) is not None


def alias_hits_in(text: str, alias_info: Dict[str, Any], limit: int = 10) -> List[str]:
    """Aliases of this gene found in the text (base names included; same-name mentions of
    homologous copies / orthologs also count; deduplicated case-insensitively)."""
    seen: Set[str] = set()
    hits: List[str] = []
    candidates = list(alias_info["aliases"]) + list(alias_info["base_names"])
    # Sorting includes a lexicographic tie-breaker: set iteration order varies with the process
    # hash seed and must not be relied on for ordering
    for alias in sorted(candidates, key=lambda a: (-len(a), a)):
        if len(alias) < 3 or alias.lower() in seen:
            continue
        if not alias[0].isalnum():
            continue
        if _word_in(alias, text):
            seen.add(alias.lower())
            hits.append(alias)
            if len(hits) >= limit:
                break
    return hits


def other_gene_tokens_in(text: str, alias_info: Dict[str, Any], limit: int = 8) -> List[str]:
    """Other gene-name tokens found in the text (hints that the subject may be a different gene)."""
    aliases = alias_info["aliases"]
    base_names = alias_info["base_names"]
    seen: Set[str] = set()
    for match in list(BNA_TOKEN_RX.finditer(text)) + list(AT_TOKEN_RX.finditer(text)) \
            + list(GENE_LIKE_TOKEN_RX.finditer(text)):
        token = match.group(0)
        token_base = BASE_NAME_STRIP_RX.match(token)
        token_base_text = token_base.group(1) if token_base else ""
        if (token in aliases or token.lower() in aliases
                or token_base_text.lower() in base_names or token.lower() in seen):
            continue
        seen.add(token.lower())
        if len(seen) >= limit:
            break
    return sorted(seen)


# --------------------------------------------------------------------------- #
# Literature collection (three sources merged into papers, same as v5)
# --------------------------------------------------------------------------- #
def split_sentences(text: str, min_len: int = 8) -> List[str]:
    out: List[str] = []
    for part in re.split(r"[。；;]", text):
        part = part.strip()
        if not part:
            continue
        for sent in re.split(r"(?<=[.!?])\s+(?=[A-Z])", part):
            sent = sent.strip()
            if len(sent) >= min_len:
                out.append(sent)
    return out


def _paper_key(pmid: str, title: str) -> str:
    if pmid:
        return "PMID:" + pmid
    normalized = re.sub(r"[^a-z0-9]+", " ", title.lower()).strip()
    return "TITLE:" + normalized[:60]


def collect_papers(gene_id: str, ctx: Dict[str, Any]) -> List[Dict[str, Any]]:
    """Literature consolidation: literature_summary + lit_relations + top20 citation strings
    merged into single papers by PMID; direct first, then indirect, then unknown relation."""
    profile = ctx["profile"]
    alias_info = ctx["aliases"][gene_id]
    papers: Dict[str, Dict[str, Any]] = {}

    def get(key: str) -> Dict[str, Any]:
        if key not in papers:
            papers[key] = {"key": key, "pmid": "", "relation": "", "title": "",
                           "sentences": [], "reasons": []}
        return papers[key]

    relation_rank = {"direct": 0, "indirect": 1, "": 2}

    summary = ctx["lit_summary"].get(gene_id)
    if summary:
        for finding in summary["regulatory_findings"]:
            pmids = re.findall(r"\[(\d{6,})\]", finding)
            pmid = pmids[-1] if pmids else ""
            body = re.sub(r"\s*\[[\d, doi:.\-]+\]\s*$", "", finding).strip()
            key = _paper_key(pmid, body)
            paper = get(key)
            paper["pmid"] = paper["pmid"] or pmid
            for sent in split_sentences(body):
                if sent not in paper["sentences"]:
                    paper["sentences"].append(sent)

    relation_data = ctx["lit_relations"].get(gene_id)
    if relation_data:
        for src in relation_data["papers"]:
            key = _paper_key(src["pmid"], src["title"])
            paper = get(key)
            paper["pmid"] = paper["pmid"] or src["pmid"]
            if relation_rank.get(src["relation"], 2) < relation_rank.get(paper["relation"], 2):
                paper["relation"] = src["relation"]
            else:
                paper["relation"] = paper["relation"] or src["relation"]
            paper["title"] = paper["title"] or src["title"]
            if src["reason"] and src["reason"] not in paper["reasons"]:
                paper["reasons"].append(src["reason"])

    top_entry = ctx["top20"].get(gene_id)
    if top_entry and top_entry["literature"]:
        for segment in re.split(r"[；;]", top_entry["literature"]):
            segment = segment.strip()
            if len(segment) < 12:
                continue
            pmids = re.findall(r"\[(\d{6,})", segment)
            pmid = pmids[0] if pmids else ""
            relation_match = re.search(r"\((direct|indirect)", segment, re.IGNORECASE)
            relation = relation_match.group(1).lower() if relation_match else ""
            text = re.split(r"\s*\[\d{6,}", segment)[0].strip().rstrip(".")
            key = _paper_key(pmid, text)
            paper = get(key)
            paper["pmid"] = paper["pmid"] or pmid
            if relation and relation_rank.get(relation, 2) < relation_rank.get(paper["relation"], 2):
                paper["relation"] = relation
            else:
                paper["relation"] = paper["relation"] or relation
            paper["title"] = paper["title"] or text

    ordered = sorted(papers.values(),
                     key=lambda p: (relation_rank.get(p["relation"], 2), -len(p["sentences"]),
                                    p["key"]))
    result: List[Dict[str, Any]] = []
    for idx, paper in enumerate(ordered, start=1):
        paper["id"] = f"P{idx}"
        blob = " ".join(filter(None, [paper["title"]] + paper["sentences"] + paper["reasons"]))
        species = detect_species(blob, profile)
        target_species_hits = sorted({m.group(0) for p in profile["trait"]["target_species_terms"]
                                      for m in rx(p).finditer(blob)})
        other_species_hits = sorted({m.group(0) for m in OTHER_SPECIES_RX.finditer(blob)})
        paper["preann"] = {
            "alias_hits": alias_hits_in(blob, alias_info),
            "other_genes": other_gene_tokens_in(blob, alias_info),
            "species": species,
            "target_species_hits": target_species_hits[:5],
            "other_species_hits": other_species_hits[:5],
            "context_hits": context_hit_words(blob, profile),
            "perturbation": detect_perturbation_words(blob),
        }
        paper["phenotype_relevance"] = (ctx["lit_summary"].get(gene_id, {})
                                        .get("phenotype_relevance", ""))
        result.append(paper)
    return result


def homolog_papers_for(gene_id: str, ctx: Dict[str, Any],
                       own_paper_keys: Set[str]) -> List[Dict[str, Any]]:
    """Papers of other genes in the homology group (the "homologous gene" paper source for
    step 2; duplicates by paper key are skipped)."""
    members = ctx["homolog_groups"].get(ctx["group_of"].get(gene_id, ""), [])
    result: List[Dict[str, Any]] = []
    for member in sorted(members):
        if member == gene_id:
            continue
        for paper in ctx["papers_by_gene"].get(member, []):
            if paper["key"] in own_paper_keys:
                continue
            copied = deepcopy(paper)
            copied["donor_gene_id"] = member
            copied["donor_symbol"] = ctx["symbols"].get(member, {}).get("symbol", member)
            result.append(copied)
    result.sort(key=lambda p: (0 if p["relation"] == "direct" else 1,
                               p.get("donor_gene_id", ""), p["key"]))
    for idx, paper in enumerate(result, start=1):
        paper["id"] = f"H{idx}"
    return result


# --------------------------------------------------------------------------- #
# Four-step filtering (core new logic in v4.1)
# --------------------------------------------------------------------------- #
def paper_blob(paper: Dict[str, Any]) -> str:
    return " ".join(filter(None, [paper.get("title", "")] + paper.get("sentences", [])
                           + paper.get("reasons", [])))


def paper_subject_match(paper: Dict[str, Any], alias_info: Dict[str, Any],
                        member_alias_list: List[Tuple[str, Dict[str, Any]]]) -> Tuple[str, List[str]]:
    """Step 2: whether the paper is about this gene or its homologs.
    Returns ("self"|"homolog"|"none", hit names). Order: this gene's alias/base-name hit → self;
    any homology-group member's alias/base-name hit → homolog; relation=direct (pipeline already
    flagged the paper as directly related to this gene) falls back to self; otherwise none (discard)."""
    blob = paper_blob(paper)
    hits = alias_hits_in(blob, alias_info)
    if hits:
        return "self", hits[:4]
    for member_id, member_info in member_alias_list:
        hits_m = alias_hits_in(blob, member_info)
        if hits_m:
            return "homolog", hits_m[:4]
    if paper.get("relation") == "direct":
        return "self", ["(relation=direct)"]
    return "none", []


def paper_phenotype_ctx(paper: Dict[str, Any], profile: Dict[str, Any]) -> str:
    """Step 3: whether the paper mentions the relevant phenotype. target = the explicit target pathogen;
    related = related necrotrophic pathogens; general = generic disease-resistance/immunity wording;
    unrelated / unknown = no mention of the relevant phenotype (discard)."""
    blob = paper_blob(paper)
    return detect_context(blob, paper.get("title", ""), paper.get("relation", ""), profile)


def normalize_go_terms(raw_terms: List[str]) -> List[str]:
    out: List[str] = []
    seen: Set[str] = set()
    for term in raw_terms:
        term = clean_text(term)
        if not term:
            continue
        term = GO_ID_STRIP_RX.sub("", term)
        term = GO_EVIDENCE_STRIP_RX.sub("", term)
        term = re.sub(r"^[PFCE]:\s*", "", term).strip(" ,")
        if not term:
            continue
        low = term.lower()
        if low in seen:
            continue
        seen.add(low)
        out.append(term)
    return out


def classify_go_term(term: str, profile: Dict[str, Any]) -> Dict[str, Any]:
    """GO auxiliary classification (affects display only, never judgment):
    A explicit regulation of a core process (direction via the modifier sign); B phenotype-relevant participation;
    C undirected regulation/response; D other."""
    low = term.lower().strip()
    if "symbiont" in low or re.search(r"\bhost\b", low) or "modification by symbiont" in low:
        return {"cls": "EXCLUDED"}
    vocab = [t.lower() for t in profile["go"].get("strong_participation", [])
             + profile["go"].get("weak_participation", [])]
    cores = [c.lower() for c in profile["go"]["core_processes"]]
    match = GO_EXPLICIT_REG_RX.match(low)
    if match:
        sign = -1 if match.group(1).lower() == "negative" else 1
        base = match.group(2).strip()
        if any(core in base for core in cores):
            return {"cls": "A", "sign": sign, "base": base,
                    "direction": "positive" if sign > 0 else "negative"}
        return {"cls": "C"}
    match = GO_BARE_REG_RX.match(low)
    if match:
        base = match.group(1).strip()
        return {"cls": "C"} if any(v in base for v in vocab + cores) else {"cls": "D"}
    match = GO_RESPONSE_RX.match(low)
    if match:
        return {"cls": "C"} if (low in vocab or any(core in match.group(1) for core in cores)) else {"cls": "D"}
    return {"cls": "B"} if any(v in low for v in vocab + cores) else {"cls": "D"}


def build_gene_bundle(gene_id: str, ctx: Dict[str, Any],
                      kept_papers: List[Dict[str, Any]]) -> Dict[str, Any]:
    """Assemble the profile submitted for judgment: identity + surviving papers + auxiliary info (no evidence grades)."""
    symbols = ctx["symbols"][gene_id]
    alias_info = ctx["aliases"][gene_id]
    profiler = ctx["profiler"].get(gene_id, {})
    gene_rank = ctx["gene_rank"].get(gene_id, {})
    rank_info = ctx["stage2"].get(gene_id, {})

    go_classes: Dict[str, List[Dict[str, Any]]] = {"A": [], "B": [], "C": [], "D": []}
    n_excluded = 0
    for term in normalize_go_terms(profiler.get("go_terms", [])):
        cls = classify_go_term(term, ctx["profile"])
        if cls["cls"] == "EXCLUDED":
            n_excluded += 1
        else:
            go_classes.setdefault(cls["cls"], []).append({"term": term, **cls})

    themes: List[Dict[str, Any]] = []
    for theme in gene_rank.get("themes", []):
        label = ctx["theme_labels"].get(theme["theme_id"], {})
        themes.append({"theme_id": theme["theme_id"],
                       "label_en": label.get("label_en", "") or theme.get("theme_name", ""),
                       "label_zh": label.get("label_zh", ""),
                       "confidence": theme.get("confidence")})

    alias_display: List[str] = []
    seen_lower: Set[str] = set()
    for alias in sorted({a for a in alias_info["aliases"] if len(a) >= 3 and a[:1].isalnum()},
                        key=lambda a: (-len(a), a.islower(), a)):
        low = alias.lower()
        if low.startswith("bnabna") or low in seen_lower:
            continue
        seen_lower.add(low)
        alias_display.append(alias)
        if len(alias_display) >= 12:
            break

    members = [m for m in ctx["homolog_groups"].get(ctx["group_of"].get(gene_id, ""), [])
               if m != gene_id]
    member_bits = []
    for m in sorted(members):
        m_symbol = ctx["symbols"].get(m, {}).get("symbol", "") or m
        m_has_lit = "has papers" if ctx["papers_by_gene"].get(m) else "no papers"
        member_bits.append(f"{m_symbol}（{m}），{m_has_lit}")

    de = ctx["deg_table"].get(gene_id)
    return {
        "gene_id": gene_id,
        "symbol": symbols.get("symbol", ""),
        "at_gene_id": symbols.get("at_gene_id", ""),
        "at_symbol": symbols.get("at_symbol", ""),
        "aliases": alias_display,
        "homolog_members_desc": ";".join(member_bits),
        "family": profiler.get("family", ""),
        "domains": profiler.get("domains", ""),
        "subcellular": profiler.get("subcellular", ""),
        "function_text": profiler.get("function", ""),
        "kegg_terms": list(profiler.get("kegg_terms", [])),
        "go_a": go_classes["A"], "go_b": go_classes["B"][:15], "go_c": go_classes["C"][:10],
        "n_go_d": len(go_classes["D"]), "n_excluded_go": n_excluded,
        "themes": themes[:5],
        "de": de,
        "de_note": ctx.get("de_note", ""),
        "rra_rank": rank_info.get("rra_rank"),
        "n_ranked": ctx.get("n_ranked", ""),
        "final_score": gene_rank.get("final_score"),
        "regulator_flags": ctx["final_evidence"].get(gene_id, {}).get("regulator_flags", []),
        "papers": kept_papers,
        "truncated": [],
    }


# --------------------------------------------------------------------------- #
# Prompt rendering (agent direct judgment, no evidence grades)
# --------------------------------------------------------------------------- #
def render_system_prompt(profile: Dict[str, Any]) -> str:
    trait = profile["trait"]
    context = profile["context"]
    notes = "\n".join(f"  - {note}" for note in trait.get("context_notes_zh", [])) or "  - (none)"
    return f"""You are an expert in plant functional genomics. Given the profile of a target gene (containing literature evidence pre-filtered by the program plus auxiliary information),
directly judge the direction of this gene's effect on the target phenotype. Do not grade evidence; give the direction directly.

# 1. Target phenotype and direction definitions
- Target phenotype: {trait['name_zh']} ({trait['name_en']}); target species: {trait['species']}
- Direction is always referenced to "an increase in this gene's function or expression":
  - positive: {trait['positive_means_zh']}
  - negative: {trait['negative_means_zh']}
  - unknown: the information in the profile is insufficient to judge the direction, or the evidence conflicts and cannot be adjudicated.
    unknown is a normal and common conclusion; when evidence is insufficient you must give unknown rather than forcing a call.

# 2. Boundaries of usable information
1. Judge only from the content given in the profile. Do not use your own knowledge to support or refute a direction,
   and do not cite papers or conclusions absent from the profile.
2. If you know of papers or research directions outside the profile that might help, record them only in followup_suggestions.
3. The "pre-annotations" in the profile are generated automatically by the program and may be wrong; the source text always prevails.
4. Auxiliary information (§3 Function / family / domains / GO / themes / expression / ranking) only helps understand the gene;
   it cannot by itself determine direction; the direction judgment must be based primarily on the literature.

# 3. How to read each paper
1. Subject: is the subject of the statement this gene, its homologous copies (other genotype copies within the same species),
   homologs in other species, or a completely different gene? When the subject is another gene and this gene is only the object,
   it does not constitute directional evidence.
2. Experimental species: the target species ({trait['species']}) or another species (check species words and pre-annotations).
3. Phenotype context: target ({', '.join(context['target_terms'])}), related ({', '.join(context['related_terms'])}),
   general (generic "disease resistance/immunity/defense"), unrelated ({', '.join(context['unrelated_terms'])} etc., unrelated phenotypes).
4. Direction uses genetic-perturbation logic (direction = perturbation × phenotype change):
   - overexpression / activation followed by increased resistance → positive; overexpression followed by worse susceptibility → negative;
   - knockout / mutation / silencing followed by reduced resistance → positive; knockout followed by worse susceptibility → negative;
   - "X positively regulates resistance" → positive; "X negatively regulates resistance" → negative;
   - "increased susceptibility, larger lesions, higher disease index" all indicate reduced resistance (negative-direction phenotypes).
   - Expression induced or upregulated by infection is only correlation, not directional evidence.
   - Negated statements (did not affect, no significant difference) are not directional evidence.

# 4. Judgment rules (direct direction, no grading)
1. Priority: experimental evidence for this gene in the target species > evidence from same-species homologous copies > evidence from homologs in other species.
2. If directional experimental evidence exists for this gene or same-species homologous copies on the target phenotype → assign direction directly from that evidence.
3. When only evidence from other-species homologs exists: consistent across multiple species with a clear mechanism (and the mechanism is analogous to the target phenotype) → you may give
   a direction, and state explicitly in reasoning_zh that this is a cross-species homolog inference; single-source evidence or an unclear mechanism → unknown
   (unknown_reason=cross_species_uncertain). Cross-species gene functions may have diverged; be careful.
4. Conflicting directions in the literature (both positive and negative experimental evidence) → unknown (unknown_reason=evidence_conflict).
5. No directional experimental evidence in the surviving papers (only correlation descriptions, mechanistic hints, or unrelated phenotypes) → unknown
   (unknown_reason=insufficient_evidence).

# 5. Phenotype background knowledge (to understand mechanism-phenotype relationships; cannot replace literature evidence)
{notes}

# 6. Output requirements
- Output only a single JSON object, with fields and enums exactly as follows:
{{
  "direction": "positive|negative|unknown",
  "unknown_reason": "insufficient_evidence|evidence_conflict|cross_species_uncertain|empty string (when direction is not unknown)",
  "decision_basis": [{{"id": "P1", "quote": "a fragment copied verbatim from that paper's source text (≤30 English words or 60 Chinese characters)"}}],
  "reasoning_zh": "3-6 sentences: which papers were used, each paper's subject/species/phenotype/direction, and how the conclusion was reached",
  "missing_evidence": ["......"],
  "followup_suggestions": ["......"]
}}
- When direction is positive/negative, decision_basis must be non-empty and each quote must be copied verbatim from the corresponding paper's
  title / conclusion sentences / inclusion reasons; when direction is unknown, decision_basis must be an empty list.
- Paper ids are in profile §2 ([P1], [H1], ...); quotes must come from the title, conclusion sentences, or inclusion reasons of the cited id."""


def _paper_block(paper: Dict[str, Any]) -> str:
    lines: List[str] = []
    subject_label = {"self": "this gene", "homolog": "homologous gene",
                     "none": "subject not matched (program already ruled out this gene/homologs)"}.get(
        paper.get("subject_match", ""), paper.get("subject_match", ""))
    if paper.get("donor_gene_id"):
        head = (f"[{paper['id']}] from homology group {paper.get('donor_symbol', '')}"
                f" ({paper.get('donor_gene_id', '')}) | PMID {paper['pmid'] or 'unknown'}"
                f" | relation: {paper['relation'] or 'unknown'}")
    else:
        head = f"[{paper['id']}] PMID {paper['pmid'] or 'unknown'} | relation: {paper['relation'] or 'unknown'}"
    lines.append(head)
    if paper["title"]:
        lines.append(f"  Title: {paper['title']}")
    for k, sent in enumerate(paper["sentences"], start=1):
        lines.append(f"  Conclusion sentence {k}: {sent}")
    if paper["reasons"]:
        lines.append(f"  Inclusion reasons: {' '.join(paper['reasons'])}")
    preann = paper.get("preann") or {}
    alias_hits = ", ".join(preann.get("alias_hits", [])) or "none"
    species = preann.get("species", "unknown")
    if species == "target":
        species_line = "target species: " + (", ".join(preann.get("target_species_hits", [])) or "hit")
    elif species == "other":
        species_line = "other species: " + (", ".join(preann.get("other_species_hits", [])) or "hit")
    else:
        species_line = "no species words found"
    ctx_bits = [f"{kind}: {', '.join(words)}"
                for kind, words in (preann.get("context_hits") or {}).items() if words]
    pert = preann.get("perturbation") or {}
    pert_bits = []
    if pert.get("loss"):
        pert_bits.append("knockout-type: " + ", ".join(pert["loss"][:4]))
    if pert.get("gain"):
        pert_bits.append("overexpression-type: " + ", ".join(pert["gain"][:4]))
    lines.append(f"  Program pre-annotation (may be wrong; the source text prevails): subject match={subject_label}"
                 f" ({alias_hits}); {species_line}; context: "
                 f"{'; '.join(ctx_bits) if ctx_bits else 'none found'}; "
                 f"perturbation: {'; '.join(pert_bits) if pert_bits else 'none found'}; "
                 f"phenotype context={paper.get('pheno_ctx', 'unknown')}")
    return "\n".join(lines)


def render_user_prompt(bundle: Dict[str, Any], profile: Dict[str, Any],
                       shuffle_seed: Optional[str] = None) -> str:
    rng = random.Random(f"shuffle:{shuffle_seed}") if shuffle_seed else None

    def order(items: List[Any]) -> List[Any]:
        return rng.sample(items, len(items)) if rng else items

    gene_id = bundle["gene_id"]
    symbol = bundle["symbol"] or gene_id
    trait_name = profile["trait"]["name_zh"]
    parts: List[str] = []
    parts.append(f"# Gene profile: {symbol} ({gene_id})\n")
    parts.append("## §0 Task\n"
                 f"Based on this profile, directly judge the direction of {symbol}'s effect on '{trait_name}'"
                 " (positive / negative / unknown), with no evidence grading."
                 " Paper ids ([P1], [H1], ...) are used for decision_basis citations.\n")

    aliases = ", ".join(bundle["aliases"]) if bundle["aliases"] else "none"
    at_line = (f"{bundle['at_gene_id']} ({bundle['at_symbol']})"
               if bundle["at_gene_id"] else "none")
    homolog_line = bundle["homolog_members_desc"] or "none"
    regulator = ";".join(bundle["regulator_flags"]) if bundle["regulator_flags"] else "none"
    parts.append("## §1 Gene identity\n"
                 f"- Gene ID: {gene_id}; symbol: {bundle['symbol'] or 'none'}\n"
                 f"- Names that may refer to this gene in the literature: {aliases}\n"
                 f"- Arabidopsis homolog: {at_line}\n"
                 f"- Other members of the homology group: {homolog_line}\n"
                 f"- Gene family: {bundle['family'] or 'none'}; domains: {bundle['domains'] or 'none'}\n"
                 f"- Regulator flags: {regulator}\n")

    papers = order(bundle["papers"])
    n_own = sum(1 for p in papers if not p.get("donor_gene_id"))
    n_h = len(papers) - n_own
    if papers:
        blocks = [_paper_block(p) for p in papers]
        parts.append(f"## §2 Surviving papers ({len(papers)} total: {n_own} own + {n_h} homology-group; "
                     "already passed the program's three-step filtering: papers exist → subject matches this gene/a homolog → mentions the relevant phenotype)\n"
                     + "\n".join(blocks) + "\n")
    else:
        parts.append("## §2 Surviving papers (0 total)\nNo papers passed the filtering.\n")

    aux: List[str] = ["## §3 Auxiliary information (understanding only; direction judgment must be based primarily on the literature)"]
    if bundle["function_text"]:
        aux.append(f"- Function: {bundle['function_text'][:400]}")
    aux.append(f"- Family: {bundle['family'] or 'none'}; domains: {bundle['domains'] or 'none'}; "
               f"subcellular localization: {bundle['subcellular'] or 'none'}")
    if bundle["kegg_terms"]:
        aux.append("- KEGG: " + "; ".join(bundle["kegg_terms"][:5]))
    go_a_bits = [f"[{g['term']}→tends {g['direction']}]" for g in bundle["go_a"]]
    aux.append("- GO explicit regulation (hints at possible functional direction; reference only): "
               + ("; ".join(go_a_bits) if go_a_bits else "none"))
    go_b_bits = [g["term"] for g in bundle["go_b"]]
    aux.append("- GO phenotype-relevant participation: " + ("; ".join(go_b_bits) if go_b_bits else "none"))
    theme_bits = [f"{t['label_en']}/{t['label_zh']} ({t['confidence']})" for t in bundle["themes"]]
    aux.append("- Co-expression themes: " + ("; ".join(theme_bits) if theme_bits else "none"))
    if bundle["de"] is not None:
        aux.append(f"- Differential expression: log2FC = {bundle['de']['log2fc']:.2f}, "
                   f"baseMean = {bundle['de']['basemean']:.1f}. {bundle['de_note']}")
    if bundle["rra_rank"] is not None:
        aux.append(f"- Priority: RRA rank {bundle['rra_rank']} / {bundle['n_ranked']}, "
                   f"composite score {bundle['final_score']} (unrelated to direction)")
    parts.append("\n".join(aux) + "\n")
    parts.append("## §4 Output\nFollowing section 6 of the system prompt, output JSON only.")
    return "\n".join(parts)


def apply_prompt_budget(bundle: Dict[str, Any], max_chars: int) -> Dict[str, Any]:
    """Simple budget: papers capped at 12 with direct-first ordering and at most 6 conclusion
    sentences per paper; GO/theme examples are truncated only after that."""
    b = deepcopy(bundle)
    papers = b["papers"]
    if len(papers) > 12:
        direct = [p for p in papers if p["relation"] == "direct"]
        rest = [p for p in papers if p["relation"] != "direct"]
        keep = (direct + rest)[:12]
        dropped = len(papers) - len(keep)
        for idx, paper in enumerate(keep, start=1):
            prefix = "P" if not paper.get("donor_gene_id") else "H"
            paper["id"] = f"{prefix}{idx}"
        b["papers"] = keep
        b["truncated"].append(f"Kept the first 12 papers (dropped {dropped} non-direct papers)")
    for paper in b["papers"]:
        if len(paper["sentences"]) > 6:
            paper["truncated_sents"] = len(paper["sentences"])
            paper["sentences"] = paper["sentences"][:6]
    return b


# --------------------------------------------------------------------------- #
# Output validation: the agent reads freely, but its output must pass program checks
# --------------------------------------------------------------------------- #
def _norm_for_quote_check(text: str) -> str:
    return re.sub(r"\s+", " ", text.lower()).strip()


def paper_text_map(bundle: Dict[str, Any]) -> Dict[str, str]:
    return {p["id"]: paper_blob(p) for p in bundle["papers"]}


def validate_judgement(parsed: Any, paper_map: Dict[str, str]) -> Tuple[List[str], List[str]]:
    """Lightweight validation: V1 structure/enums; V2 citation ids exist; V3 quote is a substring
    of the corresponding paper's source text. Returns (violations, flags)."""
    violations: List[str] = []
    flags: List[str] = []
    if not isinstance(parsed, dict):
        return ["V1: output must be a JSON object"], flags
    for key in ("direction", "unknown_reason", "decision_basis", "reasoning_zh"):
        if key not in parsed:
            violations.append(f"V1: missing field {key}")
    if violations:
        return violations, flags
    if parsed["direction"] not in DIRECTIONS:
        violations.append(f"V1: invalid direction: {parsed['direction']!r}")
    if parsed["direction"] == "unknown":
        if str(parsed.get("unknown_reason") or "").strip() not in UNDET_REASONS:
            violations.append(f"V1: when unknown, unknown_reason must be one of {', '.join(UNDET_REASONS)}")
        if parsed.get("decision_basis"):
            violations.append("V1: when unknown, decision_basis must be an empty list")
    else:
        if parsed.get("unknown_reason"):
            violations.append("V1: when direction is not unknown, unknown_reason should be an empty string")
        basis = parsed.get("decision_basis")
        if not isinstance(basis, list) or not basis:
            violations.append("V1: when direction is positive/negative, decision_basis must not be empty")
        else:
            for item in basis:
                if not isinstance(item, dict) or not item.get("id"):
                    violations.append("V1: decision_basis entries must be {id, quote} objects")
                    continue
                pid = str(item["id"])
                if pid not in paper_map:
                    violations.append(f"V2: citation id {pid} does not exist in profile §2")
                    continue
                quote = str(item.get("quote") or "").strip().strip("\"'“”‘’…")
                norm_quote = _norm_for_quote_check(quote)
                if not norm_quote:
                    violations.append(f"V3: [{pid}] quote is empty")
                    continue
                if len(re.findall(r"[A-Za-z]+", quote)) > 40 or len(re.findall(r"[\u4e00-\u9fff]", quote)) > 80:
                    violations.append(f"V3: [{pid}] quote too long (≤30 English words or 60 Chinese characters)")
                elif norm_quote not in _norm_for_quote_check(paper_map[pid]):
                    violations.append(f"V3: [{pid}] quote is not a substring of the paper's source text: {quote!r}; "
                                      f"source text is: {paper_map[pid][:200]!r} (copy verbatim)")
    if not str(parsed.get("reasoning_zh") or "").strip():
        violations.append("V1: reasoning_zh must not be empty")
    return violations, flags


def extract_json(content: str) -> dict:
    text = content.strip()
    if text.startswith("```"):
        text = re.sub(r"^```[a-zA-Z]*\s*", "", text)
        text = re.sub(r"\s*```$", "", text)
    try:
        return json.loads(text)
    except json.JSONDecodeError:
        start = text.find("{")
        end = text.rfind("}")
        if start >= 0 and end > start:
            return json.loads(text[start:end + 1])
        raise


def _post_chat(api_url: str, api_key: str, model: str, system: str, user: str,
               max_tokens: int = 4000) -> str:
    request = {
        "model": model,
        "messages": [{"role": "system", "content": system},
                     {"role": "user", "content": user}],
        "temperature": 0,
        "max_tokens": max_tokens,
        "response_format": {"type": "json_object"},
    }
    host = api_url.lower()
    if "deepseek" in host:
        request["extra_body"] = {"thinking": {"type": "disabled"}}
    elif "bigmodel" in host or "glm" in host:
        request["thinking"] = {"type": "disabled"}
    response = requests.post(
        api_url.rstrip("/") + "/chat/completions",
        headers={"Authorization": f"Bearer {api_key}", "Content-Type": "application/json"},
        json=request, timeout=300)
    response.raise_for_status()
    content = response.json()["choices"][0]["message"].get("content") or ""
    if not content.strip():
        raise ValueError("empty LLM response content")
    return content


def judge_gene(bundle: Dict[str, Any], system_prompt: str, args: argparse.Namespace,
               cache: Dict[str, dict], cache_lock: threading.Lock, cache_path: Path,
               raw_records: List[dict], raw_lock: threading.Lock,
               shuffle_seed: Optional[str] = None, phase: str = "main") -> Dict[str, Any]:
    """Single-gene judgment: cache first; at most 6 calls; on validation failure retry with the
    violation list appended; 3 consecutive content validation failures → failed."""
    gene_id = bundle["gene_id"]
    user_prompt = bundle["prompt"]
    paper_map = paper_text_map(bundle)
    cache_key = hashlib.sha256(
        (args.model + "|" + system_prompt + "|" + user_prompt).encode("utf-8")).hexdigest()
    with cache_lock:
        if cache_key in cache:
            entry = cache[cache_key]
            # Deep copy: the returned value may be rewritten in place by the caller (e.g. the
            # consistency re-check) and must not share objects with the cache entry
            return {"gene_id": gene_id, "output": deepcopy(entry["output"]),
                    "flags": list(entry.get("flags", [])),
                    "validation_status": entry.get("status", "valid"),
                    "attempts": entry.get("attempts", 0), "cache_hit": True, "phase": phase}

    label = f"LLM-judge[{gene_id}]" + (f"/{phase}" if phase != "main" else "")
    feedback = ""
    content_fails = 0
    attempt = 0
    last_violations: List[str] = []
    while attempt < 6:
        attempt += 1
        message = user_prompt if not feedback else user_prompt + "\n\n" + feedback
        record = {"gene_id": gene_id, "phase": phase, "attempt": attempt}
        try:
            content = _post_chat(args.api_url, args.api_key, args.model,
                                 system_prompt, message)
        except Exception as error:
            status_code = getattr(getattr(error, "response", None), "status_code", None)
            if status_code in (401, 403):
                raise RuntimeError(f"{label}: auth failed ({status_code}), check GLM_API_KEY")
            rate_limited = status_code == 429
            record.update({"ok": False, "error": f"{type(error).__name__}: {error}"})
            with raw_lock:
                raw_records.append(record)
            if attempt < 6:
                delay = (30.0 + attempt * 20.0 + random.uniform(0.0, 15.0) if rate_limited
                         else (2 ** attempt) + random.uniform(0.0, 1.5))
                log(f"{label}: attempt {attempt}/6 failed "
                    f"({'429 rate-limited' if rate_limited else type(error).__name__}): "
                    f"{error}; retrying in {delay:.1f}s")
                time.sleep(delay)
                continue
            break
        try:
            parsed = extract_json(content)
            violations, flags = validate_judgement(parsed, paper_map)
        except Exception as error:
            violations, flags = [f"V1: JSON parsing failed: {error}"], []
        record.update({"ok": not violations, "violations": violations[:12],
                       "content": content})
        with raw_lock:
            raw_records.append(record)
        if not violations:
            status = "valid" if attempt == 1 and content_fails == 0 else "valid_after_retry"
            entry = {"output": deepcopy(parsed), "flags": list(flags), "status": status,
                     "attempts": attempt, "cached_at": time.strftime("%Y-%m-%d %H:%M:%S")}
            with cache_lock:
                cache[cache_key] = entry
                write_json(cache_path, {"version": LLM_CACHE_VERSION, "model": args.model,
                                        "prompt_version": PROMPT_VERSION, "entries": cache})
            return {"gene_id": gene_id, "output": parsed, "flags": flags,
                    "validation_status": status, "attempts": attempt,
                    "cache_hit": False, "phase": phase}
        content_fails += 1
        last_violations = violations
        log(f"{label}: attempt {attempt}/6 content violations: " + "; ".join(violations[:3]))
        if content_fails >= 3:
            break
        feedback = ("Your previous output failed validation; fix it and re-output the complete JSON:\n"
                    + "\n".join(f"- {v}" for v in violations))
    return {"gene_id": gene_id, "output": None, "flags": [],
            "validation_status": "failed", "attempts": attempt,
            "cache_hit": False, "phase": phase, "violations": last_violations}


def _load_cache(cache_path: Path, model: str) -> Dict[str, dict]:
    if not cache_path.exists():
        return {}
    try:
        loaded = load_json(cache_path)
        if (loaded.get("version") == LLM_CACHE_VERSION and loaded.get("model") == model
                and loaded.get("prompt_version") == PROMPT_VERSION):
            entries = loaded.get("entries", {})
            log(f"LLM cache loaded: {len(entries)} entries")
            return entries
        backup = cache_path.with_name(cache_path.name + f".v{loaded.get('version', 'x')}.bak")
        shutil.copy2(cache_path, backup)
        log(f"LLM cache schema/model mismatch -> backed up to {backup.name}, starting fresh")
    except (json.JSONDecodeError, OSError) as error:
        log(f"LLM cache unreadable ({error}) -> start fresh")
    return {}


# --------------------------------------------------------------------------- #
# Output
# --------------------------------------------------------------------------- #
CSV_COLUMNS = [
    "gene_id", "symbol", "at_gene_id", "at_symbol", "phenotype_id",
    "direction", "unknown_reason", "reasoning_zh", "decision_basis",
    "filter_stage", "n_papers_raw", "n_papers_subject_ok", "n_papers_pheno_ok",
    "n_homolog_papers", "review_flags", "validation_status", "consistency",
    "rra_rank", "final_score", "de_log2fc", "de_basemean", "regulator_flags",
    "prompt_chars",
]


def _fmt_float(value: Any, digits: int = 2) -> str:
    try:
        number = float(value)
    except (TypeError, ValueError):
        return ""
    return f"{number:.{digits}f}"


def _join_list(value: Any, sep: str = ";", cap: int = 600) -> str:
    if isinstance(value, list):
        text = sep.join(str(v) for v in value if str(v).strip())
    else:
        text = str(value or "")
    return text[:cap]


def basis_text(output: Dict[str, Any], paper_meta: Dict[str, Dict[str, Any]]) -> str:
    bits = []
    for item in output.get("decision_basis", []) or []:
        pid = str(item.get("id", ""))
        quote = str(item.get("quote", ""))
        meta = paper_meta.get(pid, {})
        bits.append(f"{pid}[PMID {meta.get('pmid', '')}]: \"{quote}\"")
    return "; ".join(bits)


def build_row(gene_id: str, bundle: Optional[Dict[str, Any]], outcome: Optional[Dict[str, Any]],
              filter_info: Dict[str, Any], profile: Dict[str, Any], consistency: str,
              extra_flags: Set[str]) -> Dict[str, Any]:
    symbols = filter_info["symbols"]
    row: Dict[str, Any] = {
        "gene_id": gene_id,
        "symbol": symbols.get("symbol", ""),
        "at_gene_id": symbols.get("at_gene_id", ""),
        "at_symbol": symbols.get("at_symbol", ""),
        "phenotype_id": profile["trait"]["id"],
        "direction": "unknown",
        "unknown_reason": "",
        "reasoning_zh": "",
        "decision_basis": "",
        "filter_stage": filter_info["stage"],
        "n_papers_raw": filter_info["n_raw"],
        "n_papers_subject_ok": filter_info["n_subject_ok"],
        "n_papers_pheno_ok": filter_info["n_pheno_ok"],
        "n_homolog_papers": filter_info["n_homolog"],
        "review_flags": ";".join(sorted(extra_flags)),
        "validation_status": "skipped",
        "consistency": consistency,
        "rra_rank": filter_info["rra_rank"],
        "final_score": _fmt_float(filter_info["final_score"], 6),
        "de_log2fc": _fmt_float(filter_info["de_log2fc"]),
        "de_basemean": _fmt_float(filter_info["de_basemean"], 1),
        "regulator_flags": filter_info["regulator_flags"],
        "prompt_chars": (bundle or {}).get("prompt_chars", ""),
    }
    stage = filter_info["stage"]
    if stage == "no_literature":
        row["unknown_reason"] = "no_literature"
        return row
    if stage == "subject_filtered":
        row["unknown_reason"] = "subject_filtered"
        return row
    if stage == "phenotype_filtered":
        row["unknown_reason"] = "phenotype_filtered"
        return row
    if outcome is None:
        row["unknown_reason"] = "llm_disabled"
        row["validation_status"] = "skipped"
        return row
    row["validation_status"] = outcome["validation_status"]
    if outcome["validation_status"] == "failed":
        row["unknown_reason"] = "validation_failed"
        return row
    output = outcome["output"]
    directed = output["direction"] in ("positive", "negative")
    row["direction"] = output["direction"]
    if not directed:
        row["unknown_reason"] = output.get("unknown_reason") or "insufficient_evidence"
    paper_meta = {p["id"]: p for p in (bundle or {}).get("papers", [])}
    row["decision_basis"] = basis_text(output, paper_meta) if directed else ""
    row["reasoning_zh"] = str(output.get("reasoning_zh", ""))[:900]
    flags = set(extra_flags) | set(outcome.get("flags", []))
    if outcome["validation_status"] == "valid_after_retry":
        flags.add("retried")
    if directed and any(p.get("donor_gene_id") for p in (bundle or {}).get("papers", [])
                        if p["id"] in {str(b.get("id")) for b in output.get("decision_basis", [])}):
        flags.add("via_homolog")
    row["review_flags"] = ";".join(sorted(f for f in flags if f))
    return row


def write_csv(path: Path, columns: List[str], rows: List[Dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def write_jsonl(path: Path, records: List[dict]) -> None:
    with path.open("w", encoding="utf-8") as handle:
        for record in records:
            handle.write(json.dumps(record, ensure_ascii=False) + "\n")


def compute_stats(rows: List[Dict[str, Any]]) -> Dict[str, Any]:
    stats: Dict[str, Any] = {
        "total": len(rows),
        "direction": {}, "unknown_reason": {}, "filter_stage": {},
        "validation_status": {}, "consistency": {}, "review_flags": {},
    }
    for row in rows:
        stats["direction"][row["direction"]] = stats["direction"].get(row["direction"], 0) + 1
        stats["filter_stage"][row["filter_stage"]] = \
            stats["filter_stage"].get(row["filter_stage"], 0) + 1
        stats["validation_status"][row["validation_status"]] = \
            stats["validation_status"].get(row["validation_status"], 0) + 1
        stats["consistency"][row["consistency"]] = \
            stats["consistency"].get(row["consistency"], 0) + 1
        if row["direction"] == "unknown" and row["unknown_reason"]:
            key = row["unknown_reason"]
            stats["unknown_reason"][key] = stats["unknown_reason"].get(key, 0) + 1
        for flag in str(row["review_flags"]).split(";"):
            flag = flag.strip()
            if flag:
                stats["review_flags"][flag] = stats["review_flags"].get(flag, 0) + 1
    return stats


def print_stats(stats: Dict[str, Any]) -> None:
    log("=" * 64)
    log(f"Gene direction decision (v4.1 direct-judgment) done: {stats['total']} genes")
    log(f"  direction: " + "  ".join(f"{k}={v}" for k, v in sorted(stats["direction"].items())))
    log(f"  unknown reasons: {stats['unknown_reason']}")
    log(f"  filter stages: {stats['filter_stage']}")
    log(f"  validation: {stats['validation_status']}")
    log(f"  consistency: {stats['consistency']}")
    log(f"  review flags: {stats['review_flags']}")
    log("=" * 64)


# --------------------------------------------------------------------------- #
# Self-tests
# --------------------------------------------------------------------------- #
def run_self_tests() -> bool:
    failures: List[str] = []

    def check(name: str, condition: bool, detail: str = "") -> None:
        log(f"[self-test] {'PASS' if condition else 'FAIL'}  {name}"
            + (f"  ({detail})" if detail and not condition else ""))
        if not condition:
            failures.append(name)

    profile = normalize_profile(deepcopy(DEFAULT_PROFILE))

    # ---- Step 2: subject filtering ----
    def mk_paper(title: str, sentences: List[str] = (), relation: str = "",
                 donor: Optional[str] = None) -> Dict[str, Any]:
        p = {"title": title, "sentences": list(sentences), "reasons": [],
             "relation": relation, "key": "k", "pmid": "1", "id": "P1",
             "preann": {}}
        if donor:
            p["donor_gene_id"] = donor
        return p

    alias = derive_aliases("BnaC06G0246700ZS", {"symbol": "BnaWRKY40.C06",
                                                "at_gene_id": "AT4G"}, {"gene_names": "WRKY40"})
    member_alias = derive_aliases("BnaA07G1234500ZS", {"symbol": "BnaA07.WRKY40",
                                                       "at_gene_id": "AT4G"}, {})
    ok_self = mk_paper("BnaWRKY40 transcription factor confers resistance in Brassica napus")
    stage, hits = paper_subject_match(ok_self, alias, [("BnaA07G1234500ZS", member_alias)])
    check("subject: own-gene base-name hit -> self", stage == "self", f"got {stage}/{hits}")
    ok_home = mk_paper("BnaA07.WRKY40 enhances Sclerotinia resistance in B. napus")
    stage, _ = paper_subject_match(ok_home, alias, [("BnaA07G1234500ZS", member_alias)])
    check("subject: same-species homologous copy hit -> self/homolog", stage in ("self", "homolog"), f"got {stage}")
    ok_at = mk_paper("Arabidopsis WRKY40 positively regulates resistance to necrotrophic fungi")
    stage, _ = paper_subject_match(ok_at, alias, [])
    check("subject: other-species homolog base-name hit -> self (species detail left to the agent)", stage == "self", f"got {stage}")
    ok_member = mk_paper("BnaA07G1234500ZS confers Sclerotinia resistance in oilseed rape")
    stage, _ = paper_subject_match(ok_member, alias, [("BnaA07G1234500ZS", member_alias)])
    check("subject: homology-group member ID hit -> homolog", stage == "homolog", f"got {stage}")
    bad = mk_paper("Pme17 drives pollen tube growth in Arabidopsis")
    stage, _ = paper_subject_match(bad, alias, [])
    check("subject: completely unrelated gene -> none", stage == "none", f"got {stage}")

    # ---- Step 3: phenotype filtering ----
    def ctx_of(paper: Dict[str, Any]) -> str:
        return paper_phenotype_ctx(paper, profile)

    check("pheno: Sclerotinia -> target",
          ctx_of(mk_paper("Resistance to Sclerotinia sclerotiorum in rapeseed")) == "target")
    check("pheno: necrotrophic pathogen -> related",
          ctx_of(mk_paper("ERF96 confers resistance to necrotrophic pathogens")) == "related")
    check("pheno: generic disease resistance -> general",
          ctx_of(mk_paper("The mutant shows enhanced disease resistance")) == "general")
    check("pheno: powdery mildew -> unrelated (discarded)",
          ctx_of(mk_paper("ERF96 controls powdery mildew in barley")) == "unrelated")
    check("pheno: no phenotype mention -> unknown (discarded)",
          ctx_of(mk_paper("PdFERR interacts with ERF96 to promote female flower development")) == "unknown")

    # ---- validate_judgement ----
    paper_map = {"P1": "ERF96 positively regulates resistance to necrotrophic pathogens by "
                       "binding GCC elements"}
    good = {"direction": "positive", "unknown_reason": "",
            "decision_basis": [{"id": "P1", "quote": "positively regulates resistance to "
                                                   "necrotrophic pathogens"}],
            "reasoning_zh": "Arabidopsis homolog evidence; direction is positive."}
    violations, _ = validate_judgement(deepcopy(good), paper_map)
    check("validate: valid output passes", not violations, f"got {violations}")

    bad1 = deepcopy(good)
    bad1["decision_basis"][0]["quote"] = "enhances drought tolerance"
    violations, _ = validate_judgement(bad1, paper_map)
    check("validate: fabricated quote rejected", any(v.startswith("V3") for v in violations))

    bad2 = deepcopy(good)
    bad2["direction"] = "unknown"
    bad2["unknown_reason"] = ""
    violations, _ = validate_judgement(bad2, paper_map)
    check("validate: unknown without reason rejected", len(violations) >= 1)

    bad3 = deepcopy(good)
    bad3["direction"] = "unknown"
    bad3["unknown_reason"] = "insufficient_evidence"
    bad3["decision_basis"] = [{"id": "P1", "quote": "x"}]
    violations, _ = validate_judgement(bad3, paper_map)
    check("validate: unknown with basis rejected", any("decision_basis" in v for v in violations))

    bad4 = deepcopy(good)
    bad4["decision_basis"] = [{"id": "P9", "quote": "resistance"}]
    violations, _ = validate_judgement(bad4, paper_map)
    check("validate: unknown citation id rejected", any(v.startswith("V2") for v in violations))

    # ---- GO classification (auxiliary display) ----
    check("GO A: positive regulation of defense response",
          classify_go_term("positive regulation of defense response", profile)["cls"] == "A")
    check("GO C: response to fungus",
          classify_go_term("response to fungus", profile)["cls"] == "C")
    check("GO B: chitinase activity",
          classify_go_term("chitinase activity", profile)["cls"] == "B")
    check("GO EXCLUDED: symbiont",
          classify_go_term("response to symbiont-mediated defense", profile)["cls"] == "EXCLUDED")

    log(f"[self-test] {len(failures)} failure(s)" + (f": {failures}" if failures else ""))
    return not failures


# --------------------------------------------------------------------------- #
# CLI and main
# --------------------------------------------------------------------------- #
def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Gene phenotype direction prediction (v4.1 direct-judgment).")
    parser.add_argument("--output_name", required=True,
                        help="Output root directory (e.g. out/bnapus)")
    parser.add_argument("--deg_table", default="",
                        help="Differential expression CSV (auto-discovers merged_DE_results_final_DEG.csv by default)")
    parser.add_argument("--phenotype_profile", default="", help="phenotype profile JSON override")
    parser.add_argument("--phenotype", default="", help="Override the target phenotype name")
    parser.add_argument("--species", default="", help="Override the target species name")
    parser.add_argument("--write_profile_template", action="store_true")
    parser.add_argument("--llm_max_genes", type=int, default=0,
                        help="Maximum number of genes submitted to the LLM (0 = unlimited)")
    parser.add_argument("--llm_workers", type=int, default=6)
    parser.add_argument("--prompt_max_chars", type=int, default=12000)
    parser.add_argument("--consistency_check", action="store_true",
                        help="Re-judge once with shuffled paper order; inconsistent directions -> unknown(unstable)")
    parser.add_argument("--no_llm", action="store_true", help="Do not call the LLM (program filtering only)")
    parser.add_argument("--out_suffix", default="_direct")
    parser.add_argument("--api_url", default=DEFAULT_API_URL)
    parser.add_argument("--api_key", default=DEFAULT_API_KEY)
    parser.add_argument("--model", default=DEFAULT_MODEL)
    parser.add_argument("--run_self_tests", action="store_true")
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    if args.run_self_tests:
        ok = run_self_tests()
        raise SystemExit(0 if ok else 1)
    output_base = Path(args.output_name)
    paths = input_paths(output_base, args.deg_table)
    check_required_inputs(paths)

    stage2 = load_stage2_rank(paths["stage2"])
    gene_rank = load_gene_rank(paths["gene_rank"])
    profiler = load_gene_profiler(paths["profiler"])
    theme_labels = load_theme_labels(paths["themes"])
    lit_summary = load_literature_summary(paths["lit_summary"]) if paths["lit_summary"].exists() else {}
    lit_relations = load_lit_relations(paths["lit_relations"]) if paths["lit_relations"].exists() else {}
    final_evidence = load_final_evidence(paths["final_evidence"]) if paths["final_evidence"].exists() else {}
    top20 = load_top20(paths["top20"]) if paths["top20"].exists() else {}
    zs11 = load_zs11_info(paths["zs11"]) if paths["zs11"].exists() else {}
    deg_table = load_de_table(paths["deg_table"]) if paths["deg_table"].exists() else {}
    profile = build_profile(args, output_base)

    universe = build_universe(stage2, gene_rank, profiler)
    symbols = resolve_symbols(universe, stage2, gene_rank, top20, zs11)
    aliases = {g: derive_aliases(g, symbols[g], gene_rank.get(g, {})) for g in universe}

    group_of: Dict[str, str] = {}
    for gene_id in universe:
        at = symbols[gene_id]["at_gene_id"]
        base = (BASE_NAME_STRIP_RX.match(symbols[gene_id]["symbol"] or "") or [None, ""])[1] \
            if symbols[gene_id]["symbol"] else ""
        group_of[gene_id] = ("at:" + at) if at else (("sym:" + base.lower()) if base else "gene:" + gene_id)
    homolog_groups: Dict[str, List[str]] = {}
    for gene_id, key in group_of.items():
        homolog_groups.setdefault(key, []).append(gene_id)
    n_multi = sum(1 for members in homolog_groups.values() if len(members) > 1)
    log(f"Homolog groups: {len(homolog_groups)} keys, {n_multi} with >1 member")

    ctx: Dict[str, Any] = {
        "profile": profile, "symbols": symbols, "aliases": aliases,
        "profiler": profiler, "gene_rank": gene_rank, "stage2": stage2,
        "theme_labels": theme_labels, "lit_summary": lit_summary,
        "lit_relations": lit_relations, "final_evidence": final_evidence,
        "top20": top20, "homolog_groups": homolog_groups, "group_of": group_of,
        "deg_table": deg_table,
        "n_ranked": len(stage2),
    }
    # DE direction note: when the input set is entirely upregulated, a positive log2FC only
    # indicates induction and carries no direction
    if deg_table:
        fc_values = [v["log2fc"] for v in deg_table.values()]
        ctx["de_note"] = ("The input set consists entirely of significantly upregulated genes; a positive log2FC only means infection-induced upregulation and carries no direction information."
                          if fc_values and all(v > 0 for v in fc_values) else "")

    # ---- Literature collection (full set) ----
    ctx["papers_by_gene"] = {gene_id: collect_papers(gene_id, ctx) for gene_id in universe}
    n_raw_lit = sum(1 for p in ctx["papers_by_gene"].values() if p)
    log(f"Genes with own literature (raw): {n_raw_lit}")

    # ---- Four-step filtering ----
    filter_info_by_gene: Dict[str, Dict[str, Any]] = {}
    bundles: Dict[str, Dict[str, Any]] = {}
    for gene_id in universe:
        own_raw = ctx["papers_by_gene"].get(gene_id, [])
        members = [m for m in homolog_groups.get(group_of[gene_id], []) if m != gene_id]
        homolog_papers = homolog_papers_for(gene_id, ctx, {p["key"] for p in own_raw})
        raw_all = own_raw + homolog_papers
        member_alias_list = [(m, aliases[m]) for m in members]
        info = {
            "symbols": symbols[gene_id],
            "n_raw": len(raw_all),
            "n_homolog": len(homolog_papers),
            "n_subject_ok": 0, "n_pheno_ok": 0,
            "rra_rank": stage2.get(gene_id, {}).get("rra_rank"),
            "final_score": gene_rank.get(gene_id, {}).get("final_score"),
            "de_log2fc": (deg_table.get(gene_id, {}) or {}).get("log2fc"),
            "de_basemean": (deg_table.get(gene_id, {}) or {}).get("basemean"),
            "regulator_flags": ";".join(final_evidence.get(gene_id, {}).get("regulator_flags", [])),
            "stage": "passed",
        }
        # Step 1: no papers (neither own nor homology group) → discard
        if not raw_all:
            info["stage"] = "no_literature"
            filter_info_by_gene[gene_id] = info
            continue
        # Step 2: subject filter (this gene or a homolog)
        subject_ok: List[Dict[str, Any]] = []
        for paper in raw_all:
            subject, hits = paper_subject_match(paper, aliases[gene_id], member_alias_list)
            paper["subject_match"] = subject
            paper["match_hits"] = hits
            if subject != "none":
                subject_ok.append(paper)
        info["n_subject_ok"] = len(subject_ok)
        if not subject_ok:
            info["stage"] = "subject_filtered"
            filter_info_by_gene[gene_id] = info
            continue
        # Step 3: phenotype filter (mentions the relevant phenotype)
        pheno_ok: List[Dict[str, Any]] = []
        for paper in subject_ok:
            pheno_ctx = paper_phenotype_ctx(paper, profile)
            paper["pheno_ctx"] = pheno_ctx
            if pheno_ctx in ("target", "related", "general"):
                pheno_ok.append(paper)
        info["n_pheno_ok"] = len(pheno_ok)
        if not pheno_ok:
            info["stage"] = "phenotype_filtered"
            filter_info_by_gene[gene_id] = info
            continue
        # Step 4: submit to the agent
        bundle = build_gene_bundle(gene_id, ctx, pheno_ok)
        bundle = apply_prompt_budget(bundle, args.prompt_max_chars)
        bundle["prompt"] = render_user_prompt(bundle, profile)
        bundle["prompt_chars"] = len(bundle["prompt"])
        bundles[gene_id] = bundle
        filter_info_by_gene[gene_id] = info

    stage_counts = {"no_literature": 0, "subject_filtered": 0,
                    "phenotype_filtered": 0, "passed": 0}
    for info in filter_info_by_gene.values():
        stage_counts[info["stage"]] += 1
    log(f"Filter pipeline: no_literature={stage_counts['no_literature']}, "
        f"subject_filtered={stage_counts['subject_filtered']}, "
        f"phenotype_filtered={stage_counts['phenotype_filtered']}, "
        f"passed_to_LLM={stage_counts['passed']}")

    llm_genes = sorted(bundles.keys(),
                       key=lambda g: (filter_info_by_gene[g]["rra_rank"] if
                                      filter_info_by_gene[g]["rra_rank"] is not None else 10 ** 9, g))
    if args.llm_max_genes > 0 and len(llm_genes) > args.llm_max_genes:
        log(f"LLM scope capped: {len(llm_genes)} -> {args.llm_max_genes}")
        llm_genes = llm_genes[:args.llm_max_genes]

    out_dir = output_base / "Mechanism_Agent" / "04_global"
    out_dir.mkdir(parents=True, exist_ok=True)
    suffix = args.out_suffix

    system_prompt = render_system_prompt(profile)
    (out_dir / f"gene_direction_system_prompt{suffix}.txt").write_text(
        system_prompt + "\n", encoding="utf-8")
    prompt_records = [{"gene_id": g, "prompt_chars": bundles[g]["prompt_chars"],
                       "user_prompt": bundles[g]["prompt"]} for g in llm_genes]
    write_jsonl(out_dir / f"gene_direction_prompts{suffix}.jsonl", prompt_records)

    # ---- LLM judgment (only genes that passed the three-step filtering) ----
    outcomes: Dict[str, Dict[str, Any]] = {}
    llm_stats = {"calls": 0, "cache_hits": 0, "failures": 0, "retries": 0}
    raw_records: List[dict] = []
    raw_lock = threading.Lock()
    cache_path = out_dir / f"gene_direction_llm_cache{suffix}.json"
    cache: Dict[str, dict] = {}
    cache_lock = threading.Lock()
    llm_ready = (not args.no_llm and args.api_url and args.api_key and args.model)
    if not args.no_llm and not llm_ready:
        log("WARNING: GLM credentials incomplete (GLM_BASE_URL/GLM_API_KEY/GLM_MODEL_NAME) "
            "-> LLM disabled, passed genes -> unknown (llm_disabled)")
    if llm_ready:
        cache = _load_cache(cache_path, args.model)

        def worker(gene_id: str) -> Dict[str, Any]:
            bundle = bundles[gene_id]
            with llm_stats_lock:
                llm_stats["calls"] += 1
            return judge_gene(bundle, system_prompt, args,
                              cache, cache_lock, cache_path, raw_records, raw_lock)

        llm_stats_lock = threading.Lock()
        with ThreadPoolExecutor(max_workers=args.llm_workers) as pool:
            futures = {pool.submit(worker, g): g for g in llm_genes}
            done = 0
            for future in as_completed(futures):
                gene_id = futures[future]
                done += 1
                try:
                    outcome = future.result()
                    outcomes[gene_id] = outcome
                    with llm_stats_lock:
                        if outcome.get("cache_hit"):
                            llm_stats["cache_hits"] += 1
                        if outcome["validation_status"] == "failed":
                            llm_stats["failures"] += 1
                        if outcome["validation_status"] == "valid_after_retry":
                            llm_stats["retries"] += 1
                except Exception as error:
                    llm_stats["failures"] += 1
                    log(f"LLM-judge[{gene_id}] failed permanently: {error}")
                if done % 20 == 0 or done == len(futures):
                    log(f"LLM judge progress: {done}/{len(futures)} "
                        f"(cache_hits={llm_stats['cache_hits']}, "
                        f"failures={llm_stats['failures']}, retries={llm_stats['retries']})")
        for gene_id in llm_genes:
            if gene_id not in outcomes:
                outcomes[gene_id] = {"gene_id": gene_id, "output": None, "flags": [],
                                     "validation_status": "failed", "attempts": 6,
                                     "cache_hit": False, "phase": "main"}
        log(f"LLM judge finished: {len(llm_genes)} genes judged")

    # ---- Consistency re-check (optional): re-judge with shuffled paper order ----
    consistency: Dict[str, str] = {g: "not_checked" for g in universe}
    if args.consistency_check and llm_ready:
        directed = [g for g in llm_genes
                    if (outcomes.get(g, {}).get("output") or {}).get("direction") in ("positive", "negative")]
        log(f"Consistency check: {len(directed)} directed genes")
        for idx, gene_id in enumerate(directed, start=1):
            bundle = bundles[gene_id]
            shuffled = deepcopy(bundle)
            shuffled["prompt"] = render_user_prompt(bundle, profile, shuffle_seed=gene_id)
            outcome2 = judge_gene(shuffled, system_prompt, args,
                                  cache, cache_lock, cache_path, raw_records, raw_lock,
                                  shuffle_seed=gene_id, phase="consistency")
            direction2 = (outcome2.get("output") or {}).get("direction")
            if outcome2["validation_status"] == "failed":
                consistency[gene_id] = "not_checked"
            elif direction2 == outcomes[gene_id]["output"]["direction"]:
                consistency[gene_id] = "stable"
            else:
                direction1 = outcomes[gene_id]["output"]["direction"]
                consistency[gene_id] = "unstable"
                outcomes[gene_id]["output"]["direction"] = "unknown"
                outcomes[gene_id]["output"]["unknown_reason"] = "insufficient_evidence"
                outcomes[gene_id]["output"]["decision_basis"] = []
                outcomes[gene_id].setdefault("flags", []).append("unstable")
                log(f"Consistency: {gene_id} unstable ({direction1} vs {direction2}) -> unknown")
            if idx % 20 == 0 or idx == len(directed):
                log(f"Consistency progress: {idx}/{len(directed)}")

    # ---- Output assembly ----
    rows: List[Dict[str, Any]] = []
    details: Dict[str, Dict[str, Any]] = {}
    for gene_id in universe:
        info = filter_info_by_gene[gene_id]
        bundle = bundles.get(gene_id)
        outcome = outcomes.get(gene_id)
        row = build_row(gene_id, bundle, outcome if info["stage"] == "passed" else None,
                        info, profile, consistency[gene_id], set())
        rows.append(row)
        details[gene_id] = {
            "filter_stage": info["stage"],
            "n_papers_raw": info["n_raw"],
            "n_papers_subject_ok": info["n_subject_ok"],
            "n_papers_pheno_ok": info["n_pheno_ok"],
            "papers": [{k: p.get(k) for k in
                        ("id", "pmid", "relation", "title", "sentences", "reasons",
                         "subject_match", "match_hits", "pheno_ctx", "donor_gene_id",
                         "donor_symbol")}
                       for p in (bundle or {}).get("papers", [])]
                       if info["stage"] == "passed"
                       else [{"note": "all discarded during filtering"}],
            "output": (outcome or {}).get("output"),
            "validation_status": (outcome or {}).get("validation_status", "skipped"),
            "consistency": consistency[gene_id],
        }
    write_csv(out_dir / f"gene_direction_prediction{suffix}.csv", CSV_COLUMNS, rows)
    write_json(out_dir / f"gene_direction_details{suffix}.json",
               {"version": SCRIPT_VERSION, "prompt_version": PROMPT_VERSION,
                "model": args.model, "trait": profile["trait"], "genes": details})
    write_jsonl(out_dir / f"gene_direction_llm_raw{suffix}.jsonl", raw_records)
    stats = compute_stats(rows)
    print_stats(stats)


if __name__ == "__main__":
    main()
