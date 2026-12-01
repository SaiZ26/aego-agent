#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Deterministic Gene Prioritizer (GPA)
====================================

The ranking path is fully local and deterministic:
  - Theme relevance: MedCPT(background, theme name + description)
  - Gene relevance: MedCPT(background, multi-view gene annotation)
  - Evidence: final_mapping confidence weighted by Theme relevance
  - Ranking: fixed weighted sum and an explicit total-order tie break

LLM, frozen scores, and LLM caches do not participate in ranking. All genes are
scored with a single two-component fusion (gene_relevance + theme_evidence,
0.50/0.50). PPI support has been extracted to main/agents/Gene_PPI_net and no
longer participates in the score. Only gene_rank.json is written (no
core/candidate split).

Usage:
  python geneprioritizer.py \
      --output_dir <pipeline-output-dir> \
      --background <background.yaml>
"""

import argparse
import hashlib
import json
import math
import os
import re
import time
import numpy as np
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Tuple

import requests
import torch
import torch.nn.functional as F
from transformers import AutoModel, AutoTokenizer

PROJECT_ROOT = Path(__file__).resolve().parent.parent
SCORE_VERSION = "deterministic-medcpt-twofactor-v3"
FUSION_WEIGHTS = {
    "gene_relevance": 0.50,
    "theme_evidence": 0.50,
}
# Degraded mode (no background): gene_relevance requires a background so it cannot be computed; scoring uses theme_evidence only
FUSION_WEIGHTS_NO_BG = {
    "theme_evidence": 1.0,
}
REASON_TOP_K = 50
REASON_BATCH_SIZE = 10
REASON_MAX_WORKERS = 10
REASON_SYSTEM = """You are a plant biologist writing evidence-grounded gene recommendation rationales.
For each supplied gene, write exactly one concise English sentence explaining why it is relevant to the experimental background. Use only the supplied gene annotations. Do not invent mechanisms, phenotypes, interactions, or literature evidence.
Return ONLY valid JSON in this exact format, with no markdown or extra text:
{"genes":[{"gene_id":"...","recommendation":"..."}]}
Each item must contain exactly the two fields gene_id and recommendation. Include every supplied gene_id exactly once."""


def log(message: str) -> None:
    print(message, flush=True)


def load_json(path: Path):
    with path.open("r", encoding="utf-8") as handle:
        return json.load(handle)


def dump_json_stable(data, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="\n") as handle:
        json.dump(data, handle, ensure_ascii=False, indent=2, sort_keys=True)
        handle.write("\n")


def file_sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def theme_sort_key(theme_id: str) -> Tuple[int, object]:
    text = str(theme_id).strip()
    match = re.fullmatch(r"T?(\d+)", text)
    return (0, int(match.group(1))) if match else (1, text)


def clean_text(value) -> str:
    if value is None:
        return ""
    text = str(value).strip()
    if not text or text.lower() in {"none", "nan", "null"}:
        return ""
    return re.sub(r"\s+", " ", text.replace(" | ", "; ").replace("|", ";"))


def clamp01(value: float) -> float:
    return max(0.0, min(1.0, float(value)))


def rounded(value: float, digits: int = 6) -> float:
    return round(float(value), digits)


# -----------------------------------------------------------------------------
# Input loading and canonicalization
# -----------------------------------------------------------------------------


def find_required_file(candidates: Iterable[Path], label: str) -> Path:
    for candidate in candidates:
        if candidate.exists():
            return candidate
    options = "\n  - ".join(str(path) for path in candidates)
    raise FileNotFoundError(f"Missing {label}; checked:\n  - {options}")


def load_gene_mapping(path: Path) -> Dict[str, List[dict]]:
    """Load final_mapping.json and deduplicate gene-Theme pairs."""
    data = load_json(path)
    entries = data.get("genes", data) if isinstance(data, dict) else data
    if not isinstance(entries, list):
        raise ValueError(f"Unsupported mapping format: {path}")

    gene_map: Dict[str, List[dict]] = {}
    for entry in entries:
        gene_id = clean_text(entry.get("Gene ID", entry.get("gene_id", "")))
        if not gene_id:
            continue
        best_by_theme: Dict[str, dict] = {}
        for match in entry.get("matches", []):
            theme_id = clean_text(match.get("theme_id", ""))
            if not theme_id:
                continue
            confidence = clamp01(match.get("confidence", 0.0) or 0.0)
            canonical = dict(match)
            canonical["theme_id"] = theme_id
            canonical["theme_name"] = clean_text(match.get("theme_name", ""))
            canonical["confidence"] = confidence
            previous = best_by_theme.get(theme_id)
            if previous is None or confidence > previous["confidence"]:
                best_by_theme[theme_id] = canonical
        if best_by_theme:
            gene_map[gene_id] = [
                best_by_theme[theme_id]
                for theme_id in sorted(best_by_theme, key=theme_sort_key)
            ]
    return dict(sorted(gene_map.items()))


def load_themes(path: Path) -> Dict[str, dict]:
    data = load_json(path)
    themes: Dict[str, dict] = {}
    for item in data:
        theme_id = clean_text(item.get("module_id", item.get("theme_id", "")))
        if not theme_id:
            continue
        themes[theme_id] = {
            "theme_id": theme_id,
            "theme_name": clean_text(item.get("theme_name", "")),
            "theme_description": clean_text(item.get("theme_description", item.get("definition", ""))),
            "term_ids": [str(t) for t in item.get("term_ids", [])],
            "kegg_pathways": item.get("kegg_pathways", []) or [],
        }
    return dict(sorted(themes.items(), key=lambda item: theme_sort_key(item[0])))


def load_annotations(path: Path) -> Dict[str, dict]:
    data = load_json(path)
    if isinstance(data, list):
        rows = data
    elif isinstance(data, dict) and isinstance(data.get("Gene ID"), dict):
        row_keys = sorted(
            data["Gene ID"],
            key=lambda key: (0, int(key)) if str(key).isdigit() else (1, str(key)),
        )
        rows = [
            {column: values.get(row_key) for column, values in data.items() if isinstance(values, dict)}
            for row_key in row_keys
        ]
    elif isinstance(data, dict):
        return {str(key): value for key, value in data.items() if isinstance(value, dict)}
    else:
        raise ValueError(f"Unsupported annotation format: {path}")

    result = {}
    for row in rows:
        gene_id = clean_text(row.get("Gene ID", ""))
        if gene_id:
            result[gene_id] = row
    return result


def build_term_name_map(enrich_dir: Path) -> Dict[str, str]:
    """Build a term_id -> functional-name map from enrich's GO/KEGG term files.

    Serves as the deterministic anchor source for compute_theme_scores (replacing
    thememiner's rewritten theme_name). Files are loaded in significance-priority order;
    the first-seen name is kept for each term.
    """
    name: Dict[str, str] = {}
    for fname in ("go_highlighted_terms.json", "go_sig_terms.json", "go_nonsig_terms.json",
                  "kegg_sig_terms.json", "kegg_nonsig_terms.json"):
        for p in (enrich_dir / "gokegg" / fname, enrich_dir / fname):
            if not p.is_file():
                continue
            for tt in load_json(p):
                native = tt.get("native")
                if native is None:
                    continue
                name.setdefault(str(native), tt.get("name") or str(native))
            break
    return name


def validate_theme_ids(gene_map: Dict[str, List[dict]], themes: Dict[str, dict]) -> None:
    mapped_ids = {match["theme_id"] for matches in gene_map.values() for match in matches}
    missing = sorted(mapped_ids - set(themes), key=theme_sort_key)
    if missing:
        preview = ", ".join(missing[:10])
        raise ValueError(
            f"Mapping contains {len(missing)} Theme IDs absent from Thememiner.json: {preview}. "
            "Do not mix final_mapping.json with a Theme file from another run."
        )


# -----------------------------------------------------------------------------
# Annotation views
# -----------------------------------------------------------------------------


def annotation_info(annotation: dict) -> dict:
    function = clean_text(annotation.get("Function", ""))
    go_text = clean_text(annotation.get("Gene Ontology", ""))
    planteome = clean_text(annotation.get("Planteome_Annotations", ""))
    other_parts = [
        clean_text(annotation.get(field, ""))
        for field in ("Family", "Domains", "Subcellular_location")
    ]
    other = "; ".join(part for part in other_parts if part)

    if function and go_text:
        return {"category": "function_go", "coefficient": 1.0,
                "views": {"function": function, "go": go_text}}
    if function:
        return {"category": "function_only", "coefficient": 0.90,
                "views": {"function": function}}
    if go_text:
        return {"category": "go_only", "coefficient": 0.90,
                "views": {"go": go_text}}
    if planteome:
        return {"category": "planteome", "coefficient": 0.85,
                "views": {"planteome": planteome}}
    if other:
        return {"category": "other", "coefficient": 0.80,
                "views": {"other": other}}
    return {"category": "empty", "coefficient": 0.0, "views": {}}


def go_terms(annotation: dict) -> List[str]:
    text = clean_text(annotation.get("Gene Ontology", ""))
    if not text:
        return []
    terms = {part.strip() for part in re.split(r"[|;]", text) if part.strip()}
    return sorted(terms)


# -----------------------------------------------------------------------------
# Deterministic MedCPT encoder
# -----------------------------------------------------------------------------


class MedCPTEncoder:
    def __init__(self, model_path: Path, batch_size: int = 64, max_length: int = 256):
        if not model_path.exists():
            raise FileNotFoundError(f"MedCPT model directory not found: {model_path}")
        self.model_path = model_path
        self.batch_size = batch_size
        self.max_length = max_length
        self.device = torch.device("cuda" if torch.cuda.is_available() else "cpu")

        torch.manual_seed(0)
        if torch.cuda.is_available():
            torch.cuda.manual_seed_all(0)
        torch.use_deterministic_algorithms(True)

        self.tokenizer = AutoTokenizer.from_pretrained(str(model_path), local_files_only=True)
        self.model = AutoModel.from_pretrained(str(model_path), local_files_only=True).to(self.device)
        self.model.eval()

    @staticmethod
    def _masked_mean(last_hidden_state: torch.Tensor, attention_mask: torch.Tensor) -> torch.Tensor:
        mask = attention_mask.unsqueeze(-1).to(last_hidden_state.dtype)
        summed = (last_hidden_state * mask).sum(dim=1)
        denominator = mask.sum(dim=1).clamp(min=1e-9)
        return summed / denominator

    def encode(self, texts: List[str], label: str = "MedCPT encoding") -> torch.Tensor:
        if not texts:
            return torch.empty((0, int(self.model.config.hidden_size)), dtype=torch.float32)
        batches = []
        total_texts = len(texts)
        total_batches = math.ceil(total_texts / self.batch_size)
        bar_width = 30
        with torch.inference_mode():
            for batch_index, start in enumerate(range(0, total_texts, self.batch_size), start=1):
                batch = texts[start:start + self.batch_size]
                inputs = self.tokenizer(
                    batch,
                    padding=True,
                    truncation=True,
                    max_length=self.max_length,
                    return_tensors="pt",
                ).to(self.device)
                output = self.model(**inputs).last_hidden_state
                pooled = self._masked_mean(output, inputs["attention_mask"])
                batches.append(F.normalize(pooled, p=2, dim=1).cpu())

                completed_texts = min(start + len(batch), total_texts)
                progress = batch_index / total_batches
                filled = int(bar_width * progress)
                bar = "#" * filled + "-" * (bar_width - filled)
                print(
                    f"\r{label:<26} [{bar}] {progress:6.1%} "
                    f"batch {batch_index}/{total_batches}, texts {completed_texts}/{total_texts}",
                    end="\n" if batch_index == total_batches else "",
                    flush=True,
                )
        return torch.cat(batches, dim=0)


# -----------------------------------------------------------------------------
# Deterministic scoring
# -----------------------------------------------------------------------------


def _text_hash(text: str) -> str:
    return hashlib.sha256(text.encode("utf-8")).hexdigest()[:16]


def load_embedding_cache(cache_path) -> dict:
    """Load the "text hash -> L2-normalized vector" cache (.npz, pre-generated by
    build_evidence_embeddings.py, stored at
    main/species/gene_rank_embedding_cache/<taxid>[_token].npz). On a hit, MedCPT encoding is skipped."""
    if not cache_path:
        return None
    p = Path(cache_path)
    if not p.is_file():
        log(f"[cache] embedding cache not found, skipping cache: {p}")
        return None
    data = np.load(p, allow_pickle=True)
    cache = dict(zip(data["keys"].tolist(), data["vectors"]))
    log(f"[cache] loaded embedding cache: {p.name} ({len(cache)} entries)")
    return cache


def _encode_texts_with_cache(texts: List[str], encoder: "MedCPTEncoder", cache) -> torch.Tensor:
    """Use L2-normalized vectors directly for cache hits; batch-encode misses. Returns [N, hidden] (normalized)."""
    if cache is None:
        return encoder.encode(texts, label="Gene annotation encoding")
    out = [None] * len(texts)
    miss_idx, miss_texts = [], []
    for i, t in enumerate(texts):
        v = cache.get(_text_hash(t))
        if v is not None:
            out[i] = np.asarray(v, dtype=np.float32)
        else:
            miss_idx.append(i)
            miss_texts.append(t)
    if miss_texts:
        new = encoder.encode(
            miss_texts,
            label=f"Gene annotation encoding (cache miss {len(miss_texts)}/{len(texts)})",
        )
        for j, i in enumerate(miss_idx):
            out[i] = new[j].detach().cpu().numpy().astype(np.float32)
    return torch.from_numpy(np.stack(out))


def compute_theme_scores(
    background_embedding: torch.Tensor,
    themes: Dict[str, dict],
    gene_map: Dict[str, List[dict]],
    encoder: MedCPTEncoder,
    term_name_map: Dict[str, str],
) -> Dict[str, dict]:
    """Theme scoring.

    Semantic similarity uses "the GO/KEGG term functional names contained in the theme"
    as **deterministic anchors** (mean cosine of each anchor against the background)
    instead of thememiner's per-run rewritten theme_name/description -- this keeps
    theme_weight fixed across repeats so downstream theme_evidence / final_score are
    fully reproducible (top-N sets, rankings, and scores are bit-identical across repeats).
    term_name_map: term_id -> functional name (built from enrich's go/kegg term files).

    If a theme's term_ids match no name in enrich gokegg, raise ValueError directly
    (no longer falling back to theme_name) to surface missing/empty enrich gokegg term files.
    """
    theme_ids = list(themes)
    no_bg = background_embedding is None  # degraded: no background
    bg = background_embedding.squeeze(0) if not no_bg else None  # [hidden], L2-normalized

    confidences: Dict[str, List[float]] = defaultdict(list)
    gene_counts: Dict[str, set] = defaultdict(set)
    for gene_id, matches in gene_map.items():
        for match in matches:
            theme_id = match["theme_id"]
            confidences[theme_id].append(match["confidence"])
            gene_counts[theme_id].add(gene_id)

    semantic: Dict[str, float] = {}
    if not no_bg:
        # Collect anchor texts per theme (GO/KEGG term functional names; dedup, order preserved)
        anchor_texts: Dict[str, List[str]] = {}
        flat: List[str] = []
        missing: List[str] = []  # themes whose term_ids have no name in enrich gokegg
        for theme_id in theme_ids:
            t = themes[theme_id]
            names: List[str] = []
            for tid in t.get("term_ids", []):
                nm = term_name_map.get(str(tid))
                if nm:
                    names.append(nm)
            kps = t.get("kegg_pathways", []) or []
            kids = ([k.get("kegg_id") for k in kps]
                    if (kps and isinstance(kps[0], dict)) else [str(k) for k in kps])
            for kid in kids:
                nm = term_name_map.get(str(kid))
                if nm:
                    names.append(nm)
            names = list(dict.fromkeys(names))
            if not names:
                # Distinguish: empty themes (no term_ids/kegg_pathways; mostly upstream placeholder/
                # fallback themes leaking through, e.g. module_id="..." / "No module provided") ->
                # skip, theme_weight defaults to 0 and they do not participate in scoring;
                # true misses (term_ids/kegg present but all unnamed) are still recorded for the error
                if not (t.get("term_ids") or kps):
                    continue
                missing.append(theme_id)
                continue
            anchor_texts[theme_id] = names
            flat.extend(names)

        if missing:  # some themes have no gokegg term name -> raise directly (no theme_name fallback)
            raise ValueError(
                f"compute_theme_scores: {len(missing)} themes have term_ids with no matching name in enrich gokegg "
                f"(themes: {', '.join(missing[:10])}{'...' if len(missing) > 10 else ''}); "
                f"check that the GO/KEGG term files under enrich_agent/gokegg exist and are non-empty."
            )

        flat_emb = encoder.encode(flat, label="Theme term-anchor encoding")
        idx = 0
        for theme_id in theme_ids:
            names = anchor_texts.get(theme_id, [])
            k = len(names)
            if k == 0:
                semantic[theme_id] = 0.0
                continue
            block = flat_emb[idx:idx + k]  # [k, hidden], normalized
            semantic[theme_id] = clamp01(float(torch.mv(block, bg).mean().item()))  # mean anchor cosine
            idx += k

    scores = {}
    for theme_id in theme_ids:
        values = confidences.get(theme_id, [])
        mean_confidence = sum(values) / len(values) if values else 0.0
        if no_bg:
            sem = 0.0
            relevance = mean_confidence  # degraded: without a background, theme relevance = mean evidence confidence
        else:
            sem = semantic.get(theme_id, 0.0)
            relevance = 0.70 * sem + 0.30 * mean_confidence
        scores[theme_id] = {
            **themes[theme_id],
            "semantic_similarity": rounded(sem),
            "mean_mapping_confidence": rounded(mean_confidence),
            "theme_relevance": rounded(relevance),
            "theme_weight": rounded(relevance),
            "gene_count": len(gene_counts.get(theme_id, set())),
        }
    return scores


def compute_gene_relevance(
    background_embedding: torch.Tensor,
    gene_ids: List[str],
    annotations: Dict[str, dict],
    encoder: MedCPTEncoder,
    cache=None,
) -> Dict[str, dict]:
    metadata = {gene_id: annotation_info(annotations.get(gene_id, {})) for gene_id in gene_ids}
    if background_embedding is None:  # degraded: no background, gene_relevance cannot be computed, set all to 0
        return {
            gene_id: {
                "evidence_category": metadata[gene_id]["category"],
                "evidence_coefficient": metadata[gene_id]["coefficient"],
                "view_similarities": {},
                "mean_similarity": 0.0,
                "relevance_score": 0.0,
            }
            for gene_id in gene_ids
        }
    tasks: List[Tuple[str, str, str]] = []
    for gene_id in gene_ids:
        for view_name, text in sorted(metadata[gene_id]["views"].items()):
            tasks.append((gene_id, view_name, text))

    view_scores: Dict[str, Dict[str, float]] = defaultdict(dict)
    if tasks:
        embeddings = _encode_texts_with_cache(
            [task[2] for task in tasks], encoder, cache,
        )
        similarities = torch.mv(embeddings, background_embedding.squeeze(0))
        for task, similarity in zip(tasks, similarities.tolist()):
            gene_id, view_name, _ = task
            view_scores[gene_id][view_name] = rounded(clamp01(similarity))

    result = {}
    for gene_id in gene_ids:
        info = metadata[gene_id]
        scores = view_scores.get(gene_id, {})
        mean_similarity = sum(scores.values()) / len(scores) if scores else 0.0
        relevance = mean_similarity * info["coefficient"]
        result[gene_id] = {
            "evidence_category": info["category"],
            "evidence_coefficient": info["coefficient"],
            "view_similarities": dict(sorted(scores.items())),
            "mean_similarity": rounded(mean_similarity),
            "relevance_score": rounded(relevance),
        }
    return result


def build_records(
    gene_map: Dict[str, List[dict]],
    annotations: Dict[str, dict],
    theme_scores: Dict[str, dict],
    gene_relevance: Dict[str, dict],
    no_background: bool = False,
) -> List[dict]:
    records = []
    for gene_id in sorted(gene_map):
        matches = gene_map[gene_id]
        weighted_evidence = [
            match["confidence"] * theme_scores[match["theme_id"]]["theme_weight"]
            for match in matches
        ]
        maximum = max(weighted_evidence) if weighted_evidence else 0.0
        mean = sum(weighted_evidence) / len(weighted_evidence) if weighted_evidence else 0.0
        theme_evidence = 0.70 * maximum + 0.30 * mean
        relevance = gene_relevance[gene_id]["relevance_score"]
        if no_background:  # degraded: no background, gene_relevance cannot be computed, use theme_evidence only
            fusion_weights = FUSION_WEIGHTS_NO_BG
            final_score = fusion_weights["theme_evidence"] * theme_evidence
        else:
            fusion_weights = FUSION_WEIGHTS
            final_score = (
                fusion_weights["gene_relevance"] * relevance
                + fusion_weights["theme_evidence"] * theme_evidence
            )

        annotation = annotations.get(gene_id, {})
        terms = go_terms(annotation)
        records.append({
            "gene_id": gene_id,
            "final_score": final_score,
            "gene_relevance": relevance,
            "theme_evidence": theme_evidence,
            "fusion_weights": fusion_weights,
            "unique_theme_count": len(matches),
            "go_count": len(terms),
            "matches": matches,
        })

    records.sort(key=lambda record: (
        -record["final_score"],
        -record["gene_relevance"],
        -record["theme_evidence"],
        record["gene_id"],
    ))
    return records


def parse_reason_response(content: str, expected_ids: set) -> Dict[str, str]:
    text = content.strip()
    if "```" in text:
        fenced = re.search(r"```(?:json)?\s*(\{.*?\})\s*```", text, flags=re.DOTALL)
        if fenced:
            text = fenced.group(1)
    parsed = json.loads(text)
    genes = parsed.get("genes") if isinstance(parsed, dict) else None
    if not isinstance(genes, list):
        raise ValueError("LLM reason response must contain a genes list")

    reasons: Dict[str, str] = {}
    for item in genes:
        if not isinstance(item, dict) or set(item) != {"gene_id", "recommendation"}:
            raise ValueError("Each reason item must contain only gene_id and recommendation")
        gene_id = clean_text(item.get("gene_id", ""))
        if gene_id not in expected_ids or gene_id in reasons:
            raise ValueError(f"Unexpected or duplicate gene_id in reason response: {gene_id}")
        reasons[gene_id] = clean_text(item.get("recommendation", ""))
    if set(reasons) != expected_ids:
        missing = sorted(expected_ids - set(reasons))
        raise ValueError(f"LLM reason response is missing gene IDs: {missing}")
    return reasons


def reason_cache_key(model: str, system: str, user: str) -> str:
    payload = json.dumps(
        {"model": model, "system": system, "user": user, "temperature": 0},
        ensure_ascii=False,
        sort_keys=True,
        separators=(",", ":"),
    )
    return hashlib.sha256(payload.encode("utf-8")).hexdigest()


def generate_recommendation_reasons(
    genes: List[dict],
    annotations: Dict[str, dict],
    background: str,
    api_url: str,
    api_key: str,
    model: str,
    cache_dir: Path,
) -> Dict[str, str]:
    """Generate reasons after ranking; these values never feed back into scores."""
    results: Dict[str, str] = {}
    cache_dir.mkdir(parents=True, exist_ok=True)
    endpoint = api_url.rstrip("/") + "/chat/completions"

    batches = [
        (batch_index, genes[start:start + REASON_BATCH_SIZE])
        for batch_index, start in enumerate(range(0, len(genes), REASON_BATCH_SIZE))
    ]

    def process_batch(batch_index: int, batch: List[dict]) -> Tuple[int, Dict[str, str]]:
        gene_payload = []
        for gene in batch:
            annotation = annotations.get(gene["gene_id"], {})
            gene_payload.append({
                "gene_id": gene["gene_id"],
                "annotations": {
                    "Function": clean_text(annotation.get("Function", "")),
                    "Gene Ontology": clean_text(annotation.get("Gene Ontology", "")),
                    "Planteome_Annotations": clean_text(annotation.get("Planteome_Annotations", "")),
                    "Family": clean_text(annotation.get("Family", "")),
                    "Domains": clean_text(annotation.get("Domains", "")),
                    "Subcellular_location": clean_text(annotation.get("Subcellular_location", "")),
                },
            })
        user_prompt = (
            "## Experimental Background\n"
            + background
            + "\n\n## Genes\n"
            + json.dumps(gene_payload, ensure_ascii=False, sort_keys=True)
        )
        key = reason_cache_key(model, REASON_SYSTEM, user_prompt)
        cache_path = cache_dir / f"{key}.json"
        parsed = None
        if cache_path.exists():
            try:
                parsed = load_json(cache_path).get("reasons")
            except Exception:
                parsed = None

        if not isinstance(parsed, dict):
            payload = {
                "model": model,
                "messages": [
                    {"role": "system", "content": REASON_SYSTEM},
                    {"role": "user", "content": user_prompt},
                ],
                "temperature": 0.0,
                "max_tokens": 32768,
            }
            if "deepseek" in api_url.lower():
                payload["extra_body"] = {"thinking": {"type": "disabled"}}

            parsed = None
            for attempt in range(3):
                try:
                    response = requests.post(
                        endpoint,
                        headers={"Authorization": f"Bearer {api_key}", "Content-Type": "application/json"},
                        json=payload,
                        timeout=120,
                    )
                    response.raise_for_status()
                    content = response.json()["choices"][0]["message"]["content"].strip()
                    expected_ids = {gene["gene_id"] for gene in batch}
                    parsed = parse_reason_response(content, expected_ids)
                    dump_json_stable({"reasons": parsed}, cache_path)
                    break
                except Exception as error:
                    log(f"LLM reason batch {batch_index + 1}, attempt {attempt + 1}/3 failed: {error}")
                    if attempt < 2:
                        time.sleep(1.5 * (attempt + 1))
            if not isinstance(parsed, dict):
                parsed = {}

        batch_results = {
            gene["gene_id"]: clean_text(parsed.get(gene["gene_id"], ""))
            for gene in batch
        }
        return batch_index, batch_results

    workers = min(REASON_MAX_WORKERS, len(batches))
    log(f"LLM reason batches: {len(batches)}, max_workers={workers}")
    ordered_results: List[Optional[Dict[str, str]]] = [None] * len(batches)
    with ThreadPoolExecutor(max_workers=workers) as executor:
        futures = {
            executor.submit(process_batch, batch_index, batch): batch_index
            for batch_index, batch in batches
        }
        completed = 0
        for future in as_completed(futures):
            batch_index, batch_results = future.result()
            ordered_results[batch_index] = batch_results
            completed += 1
            log(f"LLM reason batches completed: {completed}/{len(batches)}")

    for batch_results in ordered_results:
        if batch_results:
            results.update(batch_results)
    return results


def build_output_entry(
    record: dict,
    annotation: dict,
    relevance_detail: dict,
) -> dict:
    final_score = rounded(record["final_score"])
    theme_evidence = rounded(record["theme_evidence"])
    relevance = rounded(record["gene_relevance"])
    return {
        "gene_id": record["gene_id"],
        "final_score": final_score,
        "relevance_score": relevance,
        "theme_evidence_score": theme_evidence,
        "fusion_weights": record["fusion_weights"],
        "unique_theme_count": record["unique_theme_count"],
        "go_count": record["go_count"],
        "evidence_category": relevance_detail["evidence_category"],
        "evidence_coefficient": relevance_detail["evidence_coefficient"],
        "view_similarities": relevance_detail["view_similarities"],
        "function": clean_text(annotation.get("Function", "")),
        "gene_names": clean_text(annotation.get("Gene Names", "")),
        "entry": clean_text(annotation.get("Entry", "")),
        "themes": [
            {
                "theme_id": match["theme_id"],
                "theme_name": match.get("theme_name", ""),
                "confidence": rounded(match["confidence"], 4),
                "mapping_source": match.get("mapping_source", ""),
                "semantic_score": match.get("semantic_score"),
            }
            for match in record["matches"]
        ],
        "recommendation": "",
        "score_version": SCORE_VERSION,
    }


def load_theme_confidence(path: Path) -> Dict[str, float]:
    """evidence theme_gene_pairs.json -> {theme_id: theme_confidence}."""
    if not path.is_file():
        return {}
    data = load_json(path)
    items = data if isinstance(data, list) else data.get("themes", [])
    out: Dict[str, float] = {}
    for t in items:
        tid = clean_text(t.get("theme_id", ""))
        if not tid:
            continue
        try:
            out[tid] = float(t.get("theme_confidence", 0.0) or 0.0)
        except (TypeError, ValueError):
            out[tid] = 0.0
    return out


def annotate_top_conf_theme(ranked: List[dict], theme_conf: Dict[str, float]) -> None:
    """For each gene -> the theme it belongs to with the highest evidence theme confidence
    (theme_confidence) (in-place).

    Falls back to the first theme when theme confidence is missing.
    """
    for entry in ranked:
        th = entry.get("themes") or []
        best = None  # (theme_conf, theme_id, theme_name)
        for m in th:
            tid = m.get("theme_id", "")
            tc = theme_conf.get(tid)
            if tc is None:
                continue
            if best is None or tc > best[0]:
                best = (tc, tid, m.get("theme_name", ""))
        if best is None:
            entry["top_conf_theme_id"] = th[0]["theme_id"] if th else ""
            entry["top_conf_theme_name"] = th[0].get("theme_name", "") if th else ""
            entry["top_conf_theme_confidence"] = ""
        else:
            entry["top_conf_theme_id"] = best[1]
            entry["top_conf_theme_name"] = best[2]
            entry["top_conf_theme_confidence"] = f"{best[0]:.4f}"


# -----------------------------------------------------------------------------
# Main workflow
# -----------------------------------------------------------------------------


def resolve_inputs(output_dir: Path, background) -> dict:
    evidence_dir = output_dir / "evidence_agent"
    resolved = {
        "mapping": find_required_file(
            [evidence_dir / "final_mapping.json"],
            "Evidence 714 final_mapping.json",
        ),
        "themes": find_required_file(
            [output_dir / "thememiner_agent" / "Thememiner.json"],
            "Theme definitions",
        ),
        "annotations": find_required_file(
            [evidence_dir / "genes_with_planteome_annotations.json"],
            "evidence_agent/genes_with_planteome_annotations.json",
        ),
    }
    # background is optional (degraded mode: when missing/empty, geneprioritizer ranks by theme_evidence only)
    if background is not None and Path(background).is_file():
        resolved["background"] = Path(background)
    else:
        resolved["background"] = None
    return resolved


def build_manifest(inputs: dict, model_path: Path, args, counts: dict, no_background: bool = False) -> dict:
    model_files = [
        model_path / "config.json",
        model_path / "model.safetensors",
        model_path / "tokenizer.json",
    ]
    return {
        "score_version": SCORE_VERSION,
        "input_hashes": {name: file_sha256(path) for name, path in sorted(inputs.items()) if path is not None},
        "model_hashes": {
            path.name: file_sha256(path) for path in model_files if path.exists()
        },
        "parameters": {
            "fusion_weights": FUSION_WEIGHTS,
            "fusion_weights_no_bg": FUSION_WEIGHTS_NO_BG,
            "degraded_mode": no_background,
            "batch_size": args.batch_size,
            "max_length": args.max_length,
            "top_k": args.top_k,
            "pooling": "attention_mask_mean",
            "llm_used_for_ranking": False,
        },
        "counts": counts,
    }


def run(args) -> dict:
    started = time.time()
    output_dir = Path(args.output_dir).resolve()
    background_path = Path(args.background).resolve() if args.background else None
    model_path = Path(args.medcpt).resolve()
    gp_dir = output_dir / "geneprioritizer_agent"
    deterministic_dir = gp_dir / "deterministic"
    gp_dir.mkdir(parents=True, exist_ok=True)

    inputs = resolve_inputs(output_dir, background_path)
    no_background = inputs["background"] is None
    if no_background:
        background = ""
        log("[degrade] no background provided, degraded mode: scoring uses theme_evidence only")
    else:
        background = inputs["background"].read_text(encoding="utf-8").strip()
        if not background:
            no_background = True
            log("[degrade] background file is empty, degraded mode: scoring uses theme_evidence only")

    gene_map = load_gene_mapping(inputs["mapping"])
    themes = load_themes(inputs["themes"])
    annotations = load_annotations(inputs["annotations"])
    term_name_map = build_term_name_map(output_dir / "enrich_agent")
    validate_theme_ids(gene_map, themes)
    if not gene_map:
        raise ValueError(f"No mapped genes found in {inputs['mapping']}")

    log("=" * 68)
    log("Deterministic Gene Prioritizer")
    log("=" * 68)
    log(f"Mapping input : {inputs['mapping']}")
    log(f"Mapped genes : {len(gene_map)}")
    log(f"Themes       : {len(themes)}")
    if no_background:
        log("Ranking mode: DEGRADED (no background) -> theme_evidence only")
    else:
        log("Ranking mode: unified 0.50/0.50 (gene_relevance + theme_evidence)")

    log(f"Loading MedCPT: {model_path}")
    encoder = MedCPTEncoder(model_path, batch_size=args.batch_size, max_length=args.max_length)
    background_embedding = None if no_background else encoder.encode([background], label="Background encoding")
    gene_emb_cache = load_embedding_cache(getattr(args, "gene_emb_cache", None))

    log("Computing deterministic Theme relevance...")
    theme_scores = compute_theme_scores(background_embedding, themes, gene_map, encoder, term_name_map)
    gene_ids = sorted(gene_map)
    log(f"Computing deterministic gene relevance for {len(gene_ids)} genes...")
    relevance = compute_gene_relevance(background_embedding, gene_ids, annotations, encoder, gene_emb_cache)

    records = build_records(gene_map, annotations, theme_scores, relevance, no_background)
    ranked = [
        build_output_entry(record, annotations.get(record["gene_id"], {}), relevance[record["gene_id"]])
        for record in records
    ]
    top_k = args.top_k

    reason_targets = ranked[:REASON_TOP_K]
    if not args.no_reason:
        if not args.api_key:
            raise ValueError("Recommendation reasons require --api_key or GLM_API_KEY; use --no_reason to skip")
        log(f"Generating LLM reasons for Top-{min(REASON_TOP_K, len(ranked))}...")
        reasons = generate_recommendation_reasons(
            reason_targets,
            annotations,
            background,
            args.api_url,
            args.api_key,
            args.reason_model,
            gp_dir / "reason_cache",
        )
        for entry in ranked:
            if entry["gene_id"] in reasons:
                entry["recommendation"] = reasons[entry["gene_id"]]

    theme_weights = {theme_id: data["theme_weight"] for theme_id, data in theme_scores.items()}
    metadata = {
        "score_version": SCORE_VERSION,
        "theme_weights": theme_weights,
        "params": {
            "top_k": top_k,
            "fusion_weights": FUSION_WEIGHTS_NO_BG if no_background else FUSION_WEIGHTS,
            "degraded_mode": no_background,
            "llm_used_for_ranking": False,
            "llm_used_for_reasons": not args.no_reason,
            "reason_top_k": REASON_TOP_K,
            "reason_model": args.reason_model if not args.no_reason else None,
        },
    }

    # Annotate each gene: the theme it belongs to with the highest evidence theme confidence (theme_confidence)
    _theme_conf = load_theme_confidence(output_dir / "evidence_agent" / "theme_gene_pairs.json")
    annotate_top_conf_theme(ranked, _theme_conf)

    dump_json_stable({"ranking": ranked, **metadata}, gp_dir / "gene_rank.json")
    dump_json_stable(
        {"score_version": SCORE_VERSION, "themes": [theme_scores[key] for key in theme_scores]},
        deterministic_dir / "theme_scores.json",
    )
    dump_json_stable(
        {"score_version": SCORE_VERSION, "genes": relevance},
        deterministic_dir / "gene_relevance.json",
    )

    counts = {
        "mapped_genes": len(ranked),
        "themes": len(themes),
        "empty_annotation_genes": sum(
            1 for value in relevance.values() if value["evidence_category"] == "empty"
        ),
    }
    manifest = build_manifest(inputs, model_path, args, counts, no_background)
    dump_json_stable(manifest, deterministic_dir / "run_manifest.json")

    log(f"Ranked genes : {len(ranked)}")
    log(f"Output       : {gp_dir / 'gene_rank.json'}")
    log(f"Elapsed      : {time.time() - started:.1f}s")
    return {
        "gene_rank_path": str(gp_dir / "gene_rank.json"),
        "top_ids": [entry["gene_id"] for entry in ranked[:top_k]],
    }


def parse_args(argv: Optional[List[str]] = None):
    parser = argparse.ArgumentParser(description="Deterministic MedCPT Gene Prioritizer")
    parser.add_argument("--output_dir", required=True, help="Pipeline output directory")
    parser.add_argument("--background", default=None, help="Biological background YAML/text (optional; missing -> degraded: ranked by theme_evidence only)")
    parser.add_argument("--medcpt", default=str(PROJECT_ROOT / "medcpt"), help="Local MedCPT directory")
    parser.add_argument("--batch_size", type=int, default=64, help="MedCPT encoding batch size")
    parser.add_argument("--max_length", type=int, default=256, help="Maximum tokens per text view")
    parser.add_argument("--top_k", type=int, default=50)
    parser.add_argument(
        "--api_url",
        default=os.environ.get("GLM_BASE_URL", "https://open.bigmodel.cn/api/coding/paas/v4"),
        help="LLM API base URL for reasons (default: main/.env GLM_BASE_URL, glm-5.2)")
    parser.add_argument(
        "--api_key",
        default=os.environ.get("GLM_API_KEY", ""),
        help="API key for reasons only (default: main/.env GLM_API_KEY)",
    )
    parser.add_argument(
        "--reason_model",
        default=os.environ.get("GLM_MODEL_NAME", "glm-5.2"),
        help="LLM used only for Top-50 reasons (default: main/.env GLM_MODEL_NAME, glm-5.2)")
    parser.add_argument("--no_reason", action="store_true", help="Skip LLM recommendation reasons")
    parser.add_argument("--gene_emb_cache", default=None,
                        help="pre-generated text-hash->vector cache npz (main/species/gene_rank_embedding_cache/<taxid>[_token].npz); on a hit, skips gene-annotation MedCPT encoding")
    args = parser.parse_args(argv)
    if args.batch_size <= 0 or args.max_length <= 0 or args.top_k <= 0:
        parser.error("batch_size, max_length, and top_k must be positive")
    return args


def main() -> None:
    run(parse_args())


if __name__ == "__main__":
    main()
