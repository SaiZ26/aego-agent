#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Evidence Agent — Three-stage evidence mapping
=============================================

  Stage1_core_term            Deterministic direct mapping
      For each module in 01_term_table.csv except M00_unassigned, the genes
      of its GO/KEGG terms are mapped directly to that module's theme.
      Gene confidence reuses the original formula: 0.75 + 0.25 * logistic(-log10 p) + hit-count bonus.

  Stage1_unassigned_semantic  Semantic backfill of the unassigned-pool diff genes
      Diff genes = (gene union of M00_unassigned terms) − (gene union of the
      other modules' terms). Each diff gene is compared semantically to every
      theme's anchors and assigned to the best-matching theme (no threshold).
      By construction these genes never overlap with Stage1_core_term.

  Stage2_semantic_best        Semantic mapping of the remaining input genes
      Remaining genes are scored against every theme with MedCPT semantic
      similarity (weighted_sim). Genes whose best similarity across all themes
      is < SIM_THRESHOLD (default 0.60) are discarded; those >= 0.60 are
      assigned to the most similar theme.

Theme anchor text = the function names of all GO/KEGG terms under that theme
(THEME_TEXT_MODE="anchors"). Term names come from the ontology, so they are
stable across runs and unaffected by LLM-renamed themes.

Two theme-confidence algorithms (THEME_CONF_MODE):
  mean      mean of all gene confidences within the theme
  context   0.5 * mean gene confidence + 0.5 * cos(theme anchors, EXPERIMENT_CONTEXT)
            only available when EXPERIMENT_CONTEXT is provided

Inputs:
  <term_table>                                     01_term_table.csv
  enrich_agent/gokegg/*.json                       GO/KEGG terms (with genes)
  thememiner_agent/Thememiner.json                 theme definitions
  evidence_agent/genes_with_planteome_annotations.json

Outputs (evidence_agent/):
  stage1_core_mappings.json / stage1_mappings.json / stage2_mappings.json
  final_mapping.json / theme_mappings_result.json / theme_gene_pairs.json
"""

import json
import os
import sys
import math
import argparse
import re
import time
import uuid
import csv
from pathlib import Path
import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry
import torch
import torch.nn.functional as F
import numpy as np
from collections import defaultdict
from typing import Dict, List, Set, Tuple, Optional, Any
from concurrent.futures import ThreadPoolExecutor, as_completed

_PROJECT_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if _PROJECT_ROOT not in sys.path:
    sys.path.insert(0, _PROJECT_ROOT)


def _main_dir() -> str:
    """Locate the main/ directory (containing embedding_model/ and species/).

    Prefers the GENEAGENT_MAIN_DIR environment variable (set by geneagent.run_agent
    at startup from main_dir.txt in the snapshot root, so this package can reference
    the repo-level MedCPT model and cache from anywhere); otherwise walks up parent
    directories to detect it."""
    env_main = os.environ.get("GENEAGENT_MAIN_DIR")
    if env_main and os.path.isdir(os.path.join(env_main, "embedding_model")) \
            and os.path.isdir(os.path.join(env_main, "species")):
        return env_main
    cur = os.path.dirname(os.path.abspath(__file__))
    for _ in range(6):
        if (os.path.isdir(os.path.join(cur, "embedding_model"))
                and os.path.isdir(os.path.join(cur, "species"))):
            return cur
        cur = os.path.dirname(cur)
    return os.path.dirname(_PROJECT_ROOT)  # fallback: keep the old behavior


# =========================================================
# Global configuration
# =========================================================

SIM_THRESHOLD = 0.60          # Stage2 retention threshold: genes whose max similarity across all themes is below this are discarded
THRESHOLD_ON = "weighted_sim"  # the threshold applies to MedCPT semantic similarity (weighted_sim), no longer to the annotation-completeness-derived final_score

# Source of the theme anchor text:
#   "anchors" = function names of the theme's GO/KEGG terms (default, stable across runs)
#   "name"    = theme name only
#   "both"    = theme name + term function names
THEME_TEXT_MODE = "anchors"

# Theme confidence algorithm: "mean" or "context"
THEME_CONF_MODE = "mean"
# Experiment context description; enables THEME_CONF_MODE="context" when provided
EXPERIMENT_CONTEXT = ""
CONTEXT_WEIGHT = 0.7          # weight of semantic similarity (context) in context mode; gene-confidence weight = 1 - this = 0.3
# context mode (new): theme confidence = CORE_TERM_SIM_WEIGHT * (core-term<->context semantic similarity, min-max)
#                                    + LLM_SCORE_WEIGHT * (LLM relevance score of "core terms vs context")
CORE_TERM_SIM_WEIGHT = 0.1
LLM_SCORE_WEIGHT = 0.9
LLM_REL_MODEL = ""            # LLM relevance-scoring model; empty -> read GLM_MODEL_NAME/MODEL from .env

# Half-saturation constant in the Stage1_core_term confidence formula
CONF_HALF_SAT = 10.0

UNASSIGNED_PATTERNS = ("m00", "unassigned")

GOKEGG_FILES = (
    "go_highlighted_terms.json", "go_sig_terms.json", "go_nonsig_terms.json",
    "kegg_sig_terms.json", "kegg_nonsig_terms.json",
)

EMBED_BATCH = 32


def log(msg: str):
    print(msg, flush=True)


# =========================================================
# Data loading
# =========================================================

def load_json(path: str):
    with open(path, "r", encoding="utf-8") as f:
        return json.load(f)


def load_annotations(output_base: str) -> list:
    evidence_dir = os.path.join(output_base, "evidence_agent")
    profiler_dir = os.path.join(output_base, "geneprofiler_agent")
    for ap in (os.path.join(evidence_dir, "genes_with_planteome_annotations.json"),
               os.path.join(profiler_dir, "genes_with_planteome_annotations.json")):
        if os.path.exists(ap):
            return load_json(ap)
    raise FileNotFoundError("genes_with_planteome_annotations.json not found")


def is_unassigned_theme(t: dict) -> bool:
    mid = str(t.get("module_id", "")).lower()
    name = str(t.get("theme_name", "")).lower()
    return any(p in mid for p in UNASSIGNED_PATTERNS) or \
           any(p in name for p in UNASSIGNED_PATTERNS)


def is_unassigned_module(module: str) -> bool:
    return any(p in str(module).lower() for p in UNASSIGNED_PATTERNS)


def theme_term_ids(t: dict) -> List[str]:
    ids = [str(x) for x in t.get("term_ids", []) or []]
    kps = t.get("kegg_pathways", []) or []
    if kps and isinstance(kps[0], dict):
        ids += [str(k.get("kegg_id")) for k in kps]
    else:
        ids += [str(k) for k in kps]
    return [i for i in ids if i and i.lower() != "none"]


def load_term_gene_index(output_base: str) -> Dict[str, dict]:
    """
    term_id -> {"name": function name, "genes": set(genes)}.

    Both significant and non-significant terms are loaded: Stage1_unassigned needs
    "gene union of M00 terms" minus "gene union of other modules' terms", and both
    sides must use the same complete term-gene mapping. Loading only significant
    terms would inflate the difference set.
    """
    enrich_dir = os.path.join(output_base, "enrich_agent")
    idx: Dict[str, dict] = {}
    loaded = []
    for fn in GOKEGG_FILES:
        for p in (os.path.join(enrich_dir, "gokegg", fn), os.path.join(enrich_dir, fn)):
            if not os.path.isfile(p):
                continue
            for tt in load_json(p):
                tid = str(tt.get("native", "")).strip()
                if not tid:
                    continue
                genes = set(tt.get("genes", []) or [])
                nm = tt.get("name") or tt.get("description") or tid
                if tid in idx:
                    idx[tid]["genes"] |= genes
                else:
                    idx[tid] = {"name": nm, "genes": genes}
            loaded.append(fn)
            break
    log(f"   term index: {len(idx)} terms (from {len(loaded)} files)")
    return idx


def load_term_table(path: str) -> List[dict]:
    """
    Read the 01_term_table.csv produced by Step 1.
    Required columns: module, term_id, description, source, p_value, genes (separated by /).
    """
    rows = []
    with open(path, newline="", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            genes = [g for g in (r.get("genes") or "").split("/") if g]
            try:
                pv = float(r.get("p_value") or r.get("p_adjusted") or 1.0)
            except ValueError:
                pv = 1.0
            rows.append({
                "module": r.get("module", ""),
                "term_id": r.get("term_id", ""),
                "description": r.get("description", ""),
                "source": r.get("source", ""),
                "p_value": pv,
                "genes": genes,
            })
    log(f"   term_table: {len(rows)} rows, "
        f"{len({r['module'] for r in rows})} modules")
    return rows


def _theme_sort_key(tid: str):
    """theme_id may be '3' or 'M03'; extract the number for consistent sorting."""
    m = re.search(r"\d+", str(tid))
    return (0, int(m.group())) if m else (1, str(tid))


# =========================================================
# Text encoders
# =========================================================

# ---- evidence_embedding_cache hits (text-hash bypasses MedCPT) ----
# The cache is pre-generated by main/species/build_evidence_embeddings.py (mean/512/L2),
# stored in main/species/evidence_embedding_cache/*.npz, key = sha256(clean_text(text))[:16].
# A cache hit skips MedCPT encoding, greatly speeding up gene and theme-anchor encoding
# in Stage1_unassigned / Stage2.
_EMBED_CACHE: Optional[dict] = None


def _embed_cache_dir() -> str:
    # Cache lives in main/species/evidence_embedding_cache.
    return os.path.join(_main_dir(), "species", "evidence_embedding_cache")


def _load_embed_cache() -> dict:
    """Load all *.npz under evidence_embedding_cache, merged into {text_hash: np.float32[768]}.
    Keys match build_evidence_embeddings.py (sha256(clean_text(text))[:16])."""
    global _EMBED_CACHE
    if _EMBED_CACHE is not None:
        return _EMBED_CACHE
    cache: dict = {}
    cdir = _embed_cache_dir()
    if os.path.isdir(cdir):
        for fn in os.listdir(cdir):
            if not fn.endswith(".npz"):
                continue
            try:
                z = np.load(os.path.join(cdir, fn), allow_pickle=False)
                keys = [str(k) for k in z["keys"]]
                vecs = z["vectors"]
                for k, v in zip(keys, vecs):
                    cache[k] = v
            except Exception as e:
                log(f"  [embed-cache] skipping {fn}: {e}")
    log(f"  [embed-cache] loaded {len(cache)} precomputed vectors (from {cdir})")
    _EMBED_CACHE = cache
    return cache


def _text_hash(text: str) -> str:
    import hashlib
    return hashlib.sha256(clean_text(text).encode("utf-8")).hexdigest()[:16]


class MedCPTEncoder:
    """MedCPT sentence embeddings."""

    name = "medcpt"

    def __init__(self, model_dir: Optional[str] = None):
        from transformers import AutoTokenizer, AutoModel
        if model_dir is None:
            model_dir = os.path.join(_main_dir(), "embedding_model", "medcpt")
        log(f"\n🧠 Loading MedCPT model: {model_dir}")
        self.device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
        self.tokenizer = AutoTokenizer.from_pretrained(model_dir)
        self.model = AutoModel.from_pretrained(model_dir).to(self.device)
        self.model.eval()
        log(f"   device = {self.device}")

    @torch.no_grad()
    def encode(self, texts: List[str]) -> Optional[torch.Tensor]:
        texts = [t for t in texts if t and t.strip()]
        if not texts:
            return None
        # 1) evidence_embedding_cache hits (by clean_text hash): hit texts reuse the
        #    precomputed vectors; only misses are batch-encoded by MedCPT. Encoding is
        #    identical to build_evidence_embeddings.py, so cached and fresh vectors are
        #    interchangeable.
        cache = _load_embed_cache()
        vecs: list = [None] * len(texts)
        miss_idx: list = []
        miss_txt: list = []
        for i, t in enumerate(texts):
            cv = cache.get(_text_hash(t))
            if cv is not None:
                vecs[i] = np.asarray(cv, dtype=np.float32)
            else:
                miss_idx.append(i)
                miss_txt.append(clean_text(t))
        if miss_txt:
            outs = []
            for i in range(0, len(miss_txt), EMBED_BATCH):
                chunk = miss_txt[i:i + EMBED_BATCH]
                inputs = self.tokenizer(chunk, padding=True, truncation=True,
                                        max_length=512, return_tensors="pt").to(self.device)
                emb = self.model(**inputs).last_hidden_state.mean(dim=1)
                outs.append(F.normalize(emb, p=2, dim=1))
            miss_emb = torch.cat(outs, dim=0).cpu().numpy()
            for j, idx in enumerate(miss_idx):
                vecs[idx] = miss_emb[j].astype(np.float32)
        arr = np.stack(vecs, axis=0).astype(np.float32)
        return torch.from_numpy(arr).to(self.device)


class LexicalEncoder:
    """
    Offline fallback encoder: HashingVectorizer bag-of-words + L2 normalization;
    stateless, no weights to download.

    It only measures lexical overlap and does not understand synonyms
    ("jasmonate" vs "JA signalling" scores lower); results are not directly
    comparable to MedCPT. Used only to keep the pipeline running when MedCPT
    cannot be loaded.
    """

    name = "lexical"

    def __init__(self, n_features: int = 2 ** 14):
        from sklearn.feature_extraction.text import HashingVectorizer
        log(f"\n🔤 Using lexical fallback encoder LexicalEncoder (dim={n_features})")
        log("   ⚠️ Non-semantic model; similarity values are not comparable to MedCPT")
        self.vec = HashingVectorizer(n_features=n_features, alternate_sign=False,
                                     ngram_range=(1, 2), lowercase=True,
                                     norm=None, stop_words="english")

    def encode(self, texts: List[str]) -> Optional[torch.Tensor]:
        texts = [t for t in texts if t and t.strip()]
        if not texts:
            return None
        m = torch.tensor(self.vec.transform(texts).toarray(), dtype=torch.float32)
        return F.normalize(m, p=2, dim=1)


def build_encoder(kind: str, model_dir: Optional[str] = None):
    """kind: medcpt | lexical | auto (auto prefers MedCPT and falls back to lexical on failure)."""
    if kind == "lexical":
        return LexicalEncoder()
    try:
        return MedCPTEncoder(model_dir)
    except Exception as e:
        if kind == "medcpt":
            raise
        log(f"   ⚠️ MedCPT unavailable ({type(e).__name__}: {e}); falling back to lexical encoder")
        return LexicalEncoder()


def build_theme_embeddings(encoder, themes: List[dict],
                           term_index: Dict[str, dict]) -> Dict[str, torch.Tensor]:
    """Anchor-vector set per theme, tid -> [n_anchors, dim]."""
    embs: Dict[str, torch.Tensor] = {}
    for t in themes:
        tid = str(t["module_id"])
        name = t.get("theme_name", "") or ""
        anchors = [term_index[i]["name"] for i in theme_term_ids(t) if i in term_index]

        if THEME_TEXT_MODE == "name":
            texts = [name]
        elif THEME_TEXT_MODE == "anchors":
            texts = anchors or [name]
        else:
            texts = ([name] if name else []) + anchors
        texts = [x for x in dict.fromkeys(texts) if x]
        if not texts:
            continue
        e = encoder.encode(texts)
        if e is not None:
            embs[tid] = e
    n_anchor = sum(v.shape[0] for v in embs.values())
    log(f"   theme anchor vectors: {len(embs)} themes / {n_anchor} anchors "
        f"(mode={THEME_TEXT_MODE})")
    return embs


def build_gene_embeddings(encoder, annotations: list,
                          gene_ids: List[str]) -> Tuple[dict, dict, dict]:
    """Function / GO two-view vectors for a batch of genes."""
    func_embs, go_embs, info_map = {}, {}, {}
    func_ids, func_texts, go_ids, go_texts = [], [], [], []

    ann_index = {g["Gene ID"]: g for g in annotations}
    for gid in gene_ids:
        info = get_gene_info_fast(ann_index, gid)
        info_map[gid] = info
        if info["coeff"] == 0.0:
            continue
        ft = info["texts"].get("function", "")
        gt = info["texts"].get("go", "")
        if ft:
            func_ids.append(gid); func_texts.append(ft)
        if gt:
            go_ids.append(gid); go_texts.append(gt)

    if func_texts:
        e = encoder.encode(func_texts)
        for i, gid in enumerate(func_ids):
            func_embs[gid] = e[i:i + 1]
    if go_texts:
        e = encoder.encode(go_texts)
        for i, gid in enumerate(go_ids):
            go_embs[gid] = e[i:i + 1]

    return func_embs, go_embs, info_map


@torch.no_grad()
def score_gene_vs_themes(gid: str, info: dict, func_embs: dict, go_embs: dict,
                         theme_embs: Dict[str, torch.Tensor]) -> List[dict]:
    """Gene vs each theme: per view, average cosine over all the theme's anchors; then
    average the two views and multiply by the completeness coefficient."""
    func_emb = func_embs.get(gid)
    go_emb = go_embs.get(gid)
    has_func = func_emb is not None
    has_go = go_emb is not None
    if not (has_func or has_go):
        return []

    cat = info["cat"]
    go_source = "GO" if cat in ("func_go", "go_only") else (
        "Planteome" if cat == "planteome" else "other_fields")

    out = []
    for tid, anchors in theme_embs.items():
        sim_func = float(torch.mm(func_emb, anchors.t()).mean().item()) if has_func else 0.0
        sim_go = float(torch.mm(go_emb, anchors.t()).mean().item()) if has_go else 0.0
        weighted_sim = (sim_func * has_func + sim_go * has_go) / (has_func + has_go)
        final_score = weighted_sim * info["coeff"]

        details = {go_source: round(sim_go, 4)} if has_go else {}
        if has_func:
            details["Function"] = round(sim_func, 4)

        out.append({
            "gene_id": gid, "theme_id": tid,
            "weighted_sim": round(weighted_sim, 4),
            "coefficient": info["coeff"],
            "final_score": round(final_score, 4),
            "sim_details": details,
        })
    return out


def pick_best(scores: List[dict]) -> Optional[dict]:
    return max(scores, key=lambda r: r[THRESHOLD_ON]) if scores else None


def _fields_str(sim_details: dict) -> str:
    names = []
    for k in sim_details:
        if k == "Planteome":
            names.append("Planteome_Annotations")
        elif k == "other_fields":
            names.append("Family, Domain, Subcellular_location")
        else:
            names.append(k)
    return ", ".join(names)




# =========================================================
# Text cleaning / Planteome annotations / gene text extraction (reuses original implementation)
# =========================================================

def clean_text(text: str) -> str:
    """Clean text: replace | with commas and collapse extra whitespace."""
    if not text or text == "None":
        return ""
    text = re.sub(r"\s*\|\s*", ", ", str(text))
    text = re.sub(r"\s+", " ", text).strip()
    return text


# =========================================================
# Planteome API (for genes with both Function and GO empty)
# =========================================================

def ensure_parent_dir(p: str) -> None:
    Path(p).parent.mkdir(parents=True, exist_ok=True)


def load_cache(path: str) -> Dict[str, str]:
    if path and os.path.exists(path):
        try:
            with open(path, "r", encoding="utf-8") as f:
                data = json.load(f)
            if isinstance(data, dict):
                return {str(k): str(v) for k, v in data.items()}
        except Exception:
            pass
    return {}


def save_cache(cache: Dict[str, str], path: str) -> None:
    if not path:
        return
    ensure_parent_dir(path)
    tmp_path = f"{path}.{os.getpid()}.{uuid.uuid4().hex}.tmp"
    with open(tmp_path, "w", encoding="utf-8") as f:
        json.dump(cache, f, ensure_ascii=False, indent=2)
    os.replace(tmp_path, path)


def _normalize_gene_id(gid: str) -> str:
    return (gid or "").strip()


def _alt_gene_id_forms(gid: str) -> List[str]:
    gid = _normalize_gene_id(gid)
    cands = []
    if gid:
        cands.append(gid)
        if re.match(r"^AT\dG\d+(\.\d+)?$", gid):
            if "." in gid:
                cands.append(gid.split(".")[0])
            else:
                cands.append(gid + ".1")
    out, seen = [], set()
    for x in cands:
        ux = x.upper()
        if ux not in seen:
            seen.add(ux)
            out.append(x)
    return out


def _is_nullish(v: Any) -> bool:
    if v is None:
        return True
    if isinstance(v, (list, dict, tuple, set)):
        return len(v) == 0
    s = str(v).strip()
    if s == "":
        return True
    return s.lower() in {"null", "none", "na", "n/a", "nan"}


PLANTEOME_API_URL = "https://browser.planteome.org/api/search/annotation"


def build_requests_session(
    pool_connections: int = 20,
    pool_maxsize: int = 20,
    total_retries: int = 3,
    backoff_factor: float = 0.5,
) -> requests.Session:
    session = requests.Session()
    retry = Retry(
        total=total_retries,
        read=total_retries,
        connect=total_retries,
        backoff_factor=backoff_factor,
        status_forcelist=[429, 500, 502, 503, 504],
        allowed_methods=["GET", "POST"],
    )
    adapter = HTTPAdapter(
        pool_connections=pool_connections,
        pool_maxsize=pool_maxsize,
        max_retries=retry,
    )
    session.mount("http://", adapter)
    session.mount("https://", adapter)
    return session


def get_gene_annotations_from_planteome(
    gene_id: str,
    rows: int = 3,
    timeout: int = 20,
    session: Optional[requests.Session] = None,
) -> List[str]:
    sess = session or requests.Session()
    for qid in _alt_gene_id_forms(gene_id):
        params = {"q": qid, "rows": rows}
        try:
            r = sess.get(PLANTEOME_API_URL, params=params, timeout=timeout)
            r.raise_for_status()
            data = r.json()
            if data.get("status") != "success":
                continue
            annotations = data.get("data", []) or []
            if not annotations:
                continue
            labels: List[str] = []
            for ann in annotations[:rows]:
                label = ann.get("annotation_class_label", "")
                label = label.split(" (ID:")[0].strip()
                label = re.sub(r"^\s*Annotation:\s*", "", label)
                if label:
                    labels.append(label)
            seen, uniq = set(), []
            for x in labels:
                if x not in seen:
                    seen.add(x)
                    uniq.append(x)
            return uniq
        except (requests.exceptions.RequestException, json.JSONDecodeError):
            continue
    return []


def inject_planteome_annotations(
    genes_rows: List[Dict[str, Any]],
    *,
    rows: int = 3,
    cache_path: Optional[str] = None,
    max_workers: int = 50,
    timeout: int = 20,
    progress_every: int = 50,
) -> Tuple[List[Dict[str, Any]], int]:
    """
    Fill in Planteome annotations for each gene.
    Only queries the Planteome API when both Function and Gene Ontology are empty.
    """
    cache = {}
    if cache_path:
        cache.update(load_cache(cache_path))

    fetched = 0
    tasks_by_gid: Dict[str, List[int]] = {}

    for idx, row in enumerate(genes_rows):
        gid = _normalize_gene_id(str(row.get("Gene ID", "")))
        if not gid:
            row["Planteome_Annotations"] = "No Gene ID; skipped."
            continue

        func_v = row.get("Function", None)
        go_v = row.get("Gene Ontology", None)

        # Only query Planteome when both Function and GO are missing
        if not (_is_nullish(func_v) and _is_nullish(go_v)):
            if "Planteome_Annotations" not in row:
                row["Planteome_Annotations"] = ""
            continue

        if gid in cache:
            row["Planteome_Annotations"] = cache[gid]
            continue

        tasks_by_gid.setdefault(gid, []).append(idx)

    if not tasks_by_gid:
        if cache_path:
            save_cache(cache, cache_path)
        return genes_rows, fetched

    unique_gene_ids = list(tasks_by_gid.keys())
    log(f"🌐 Planteome API: {len(unique_gene_ids)} genes need annotations (max_workers={max_workers})")

    def worker(gid: str) -> Tuple[str, str]:
        session = build_requests_session()
        try:
            labels = get_gene_annotations_from_planteome(gid, rows=rows, timeout=timeout, session=session)
            return gid, ";".join(labels)
        finally:
            session.close()

    done_count = 0
    with ThreadPoolExecutor(max_workers=max_workers) as ex:
        future_map = {ex.submit(worker, gid): gid for gid in unique_gene_ids}
        for fut in as_completed(future_map):
            gid = future_map[fut]
            try:
                _, ann_str = fut.result()
            except Exception:
                ann_str = ""
            cache[gid] = ann_str
            for idx in tasks_by_gid.get(gid, []):
                genes_rows[idx]["Planteome_Annotations"] = ann_str
            fetched += 1
            done_count += 1
            if done_count % progress_every == 0 or done_count == len(unique_gene_ids):
                log(f"   Planteome: {done_count}/{len(unique_gene_ids)}")

    if cache_path:
        save_cache(cache, cache_path)

    return genes_rows, fetched


# =========================================================
# Gene text extraction
# =========================================================


def get_gene_text(annotations: dict, gene_id: str, view: str) -> str:
    """
    Get a gene's text for the given view.
    view: 'function' | 'go' | 'planteome' | 'other'
    """
    ann = next((g for g in annotations if g["Gene ID"] == gene_id), {})
    if not ann:
        return ""
    if view == "function":
        return clean_text(ann.get("Function", ""))
    elif view == "go":
        return clean_text(ann.get("Gene Ontology", ""))
    elif view == "planteome":
        return clean_text(ann.get("Planteome_Annotations", ""))
    elif view == "other":
        parts = []
        for f in ["Family", "Domains", "Subcellular_location"]:
            v = clean_text(ann.get(f, ""))
            if v:
                parts.append(v)
        return "; ".join(parts)
    return ""


def get_gene_info(annotations: list, gene_id: str) -> dict:
    """Return the gene's annotation-quality category."""
    func = get_gene_text(annotations, gene_id, "function")
    go = get_gene_text(annotations, gene_id, "go")
    pla = get_gene_text(annotations, gene_id, "planteome")
    other = get_gene_text(annotations, gene_id, "other")

    has_func = bool(func)
    has_go = bool(go)
    has_pla = bool(pla)
    has_other = bool(other)

    if has_func and has_go:
        return {"cat": "func_go", "coeff": 1.0, "texts": {"function": func, "go": go}}
    elif has_func:
        return {"cat": "func_only", "coeff": 0.9, "texts": {"function": func, "go": ""}}
    elif has_go:
        return {"cat": "go_only", "coeff": 0.9, "texts": {"function": "", "go": go}}
    elif has_pla:
        return {"cat": "planteome", "coeff": 0.85, "texts": {"function": "", "go": pla}}
    elif has_other:
        return {"cat": "other", "coeff": 0.8, "texts": {"function": "", "go": other}}
    else:
        return {"cat": "empty", "coeff": 0.0, "texts": {"function": "", "go": ""}}


def get_theme_text(themes: list, theme_id: str) -> str:
    """Build the embedding text for a theme: theme name only (no longer concatenates description).

    Stage2 semantic similarity uses MedCPT cosine between gene annotations and theme text;
    here the theme text is only theme_name (descriptions get rewritten by the LLM across runs,
    which would make the vectors drift).
    """
    for t in themes:
        if str(t["module_id"]) == theme_id:
            return t.get("theme_name", "")
    return ""

def get_gene_info_fast(ann_index: dict, gene_id: str) -> dict:
    """Indexed version of get_gene_info: converts the annotation table to a dict up front,
    avoiding a linear scan per gene."""
    ann = ann_index.get(gene_id, {})
    func = clean_text(ann.get("Function", ""))
    go = clean_text(ann.get("Gene Ontology", ""))
    pla = clean_text(ann.get("Planteome_Annotations", ""))
    other = "; ".join([v for v in (clean_text(ann.get(f, "")) for f in
                                   ("Family", "Domains", "Subcellular_location")) if v])
    if func and go:
        return {"cat": "func_go", "coeff": 1.0, "texts": {"function": func, "go": go}}
    if func:
        return {"cat": "func_only", "coeff": 0.9, "texts": {"function": func, "go": ""}}
    if go:
        return {"cat": "go_only", "coeff": 0.9, "texts": {"function": "", "go": go}}
    if pla:
        return {"cat": "planteome", "coeff": 0.85, "texts": {"function": "", "go": pla}}
    if other:
        return {"cat": "other", "coeff": 0.8, "texts": {"function": "", "go": other}}
    return {"cat": "empty", "coeff": 0.0, "texts": {"function": "", "go": ""}}


# =========================================================
# Stage1_core_term: genes of non-M00 terms in term_table mapped directly
# =========================================================

def run_stage1_core_term(output_base: str, term_rows: List[dict],
                         themes: List[dict]) -> dict:
    """
    For each module in 01_term_table.csv except M00_unassigned, the genes of its
    GO/KEGG terms are mapped directly to that module's theme. This is the strongest
    evidence — the gene actually appears in the hit list of one of the module's
    enriched terms — no semantic inference needed.

    Gene confidence reuses the original formula (half-saturation logistic + hit-term bonus):
        raw       = -log10(p_value)
        log_score = raw / (raw + C)          C = CONF_HALF_SAT
        bonus     = min((hit_term_count - 1) * 0.02, 0.10)
        conf      = clip(0.75 + 0.25 * log_score + bonus, 0.75, 1.00)
    """
    evidence_dir = os.path.join(output_base, "evidence_agent")
    os.makedirs(evidence_dir, exist_ok=True)

    log(f"\n{'=' * 60}")
    log("🔹 Stage1_core_term: direct mapping of module term genes")
    log(f"{'=' * 60}")

    theme_name = {str(t["module_id"]): t.get("theme_name", "") for t in themes}
    rows = [r for r in term_rows if not is_unassigned_module(r["module"])]
    skipped_m00 = len(term_rows) - len(rows)
    log(f"   terms used for direct mapping: {len(rows)} (skipped {skipped_m00} from M00)")

    # gene -> module -> evidence aggregation
    agg: Dict[str, Dict[str, dict]] = defaultdict(dict)
    for r in rows:
        mod = r["module"]
        if mod not in theme_name:
            continue
        raw = -math.log10(max(r["p_value"], 1e-300))
        log_score = raw / (raw + CONF_HALF_SAT)
        for g in r["genes"]:
            e = agg[g].get(mod)
            if e is None:
                agg[g][mod] = {"best_log_score": log_score, "best_raw": raw,
                               "hit": 1, "terms": [r["term_id"]],
                               "p_values": [r["p_value"]]}
            else:
                e["hit"] += 1
                e["terms"].append(r["term_id"])
                e["p_values"].append(r["p_value"])
                if raw > e["best_raw"]:
                    e["best_raw"] = raw
                    e["best_log_score"] = log_score

    mappings, gene_first = [], []
    for gid in sorted(agg):
        matches = []
        for mod, e in agg[gid].items():
            bonus = min((e["hit"] - 1) * 0.02, 0.10)
            conf = max(0.75, min(1.00, 0.75 + 0.25 * e["best_log_score"] + bonus))
            conf = round(conf, 4)
            terms_str = ";".join(e["terms"])
            rationale = (f"core_terms={terms_str}; source=Stage1_core_term; "
                         f"supported_by_significant_enrichment=true")
            rec = {
                "gene_id": gid, "theme_id": mod,
                "theme_name": theme_name.get(mod, ""),
                "confidence": conf,
                "evidence_terms": e["terms"],
                "best_p_value": min(e["p_values"]),
                "hit_term_count": e["hit"],
                "rationale": rationale,
                "mapping_source": "Stage1_core_term",
            }
            mappings.append(rec)
            matches.append({
                "theme_id": mod, "theme_name": theme_name.get(mod, ""),
                "confidence": conf, "evidence_terms": e["terms"],
                "mapping_source": "Stage1_core_term",
            })
        gene_first.append({"Gene ID": gid, "matches": matches})

    log(f"   mapped genes: {len(gene_first)}   gene-theme pairs: {len(mappings)}")
    multi = sum(1 for gf in gene_first if len(gf["matches"]) > 1)
    log(f"   genes hitting multiple themes: {multi}")

    out = {
        "stage1_core_mappings": mappings,
        "gene_first_mapping": gene_first,
        "summary": {
            "terms_used": len(rows), "terms_skipped_m00": skipped_m00,
            "mapped_genes": len(gene_first), "pairs": len(mappings),
            "multi_theme_genes": multi,
        },
    }
    out_path = os.path.join(evidence_dir, "stage1_core_mappings.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(out, f, ensure_ascii=False, indent=2)
    log(f"✅ Saved: {out_path}")

    if mappings:
        per = defaultdict(int)
        for m in mappings:
            per[m["theme_id"]] += 1
        log("\n📊 Stage1_core_term theme distribution (top 10):")
        for tid, n in sorted(per.items(), key=lambda x: -x[1])[:10]:
            log(f"   {tid:<6} {theme_name.get(tid, '')[:44]:<46} {n:>4} genes")
        cs = [m["confidence"] for m in mappings]
        log(f"   confidence: min {min(cs):.4f}  max {max(cs):.4f}  mean {sum(cs)/len(cs):.4f}")

    return out


# =========================================================
# Stage1_unassigned_semantic: semantic backfill of M00 diff genes
# =========================================================

def load_core_terms(output_base: str) -> Dict[str, list]:
    """02_core_terms.csv -> {module_id: [core term_id, ...]} (each theme's core terms).

    Returns term_ids (not descriptions) so run_stage1_unassigned can resolve the core
    terms' function names as anchors via term_index; see load_core_term_descriptions
    for the description view.
    """
    p = os.path.join(output_base, "thememiner_agent", "02_core_terms.csv")
    core: Dict[str, list] = {}
    if not os.path.isfile(p):
        return core
    with open(p, newline="", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            core.setdefault(r["module"], []).append(r["term_id"])
    return core


def run_stage1_unassigned(output_base: str, encoder, themes: List[dict],
                          term_rows: List[dict], term_index: Dict[str, dict],
                          annotations: list,
                          already_mapped: Set[str]) -> dict:
    """
    Stage1 second step: M00-only diff genes are semantically backfilled to the
    most similar theme based on "core terms".

    Diff genes = (gene union of each M00_unassigned term in 01_term_table.csv)
                 − (gene union of all themes' terms in Thememiner.json)
    Anchors = MedCPT vectors of each theme's "core term" (02_core_terms.csv) names;
              when a theme has no core terms, fall back to all of its term names.
    Assignment = argmax semantic similarity, no threshold (backfill all residual
    M00 genes into themes).
    Genes without annotation text are skipped (left for Stage2).
    """
    evidence_dir = os.path.join(output_base, "evidence_agent")
    real_themes = [t for t in themes if not is_unassigned_theme(t)]
    real_ids = {str(t["module_id"]) for t in real_themes}
    theme_name = {str(t["module_id"]): t.get("theme_name", "") for t in themes}

    log(f"\n{'=' * 60}")
    log("🔹 Stage1_unassigned_semantic: semantic backfill of M00 diff genes by core term")
    log(f"{'=' * 60}")

    # ---- M00 genes vs all real themes' term genes (both from 01_term_table.csv) ----
    m00_genes, theme_genes = set(), set()
    for r in term_rows:
        gs = set(r.get("genes", []))
        if is_unassigned_module(r["module"]):
            m00_genes |= gs
        elif r["module"] in real_ids:
            theme_genes |= gs
    diff_genes = m00_genes - theme_genes - already_mapped
    log(f"   M00 term gene union:          {len(m00_genes)}")
    log(f"   real-theme term gene union:   {len(theme_genes)}")
    log(f"   diff genes (M00-only, unmapped): {len(diff_genes)}")

    empty = {"stage1_mappings": [], "gene_first_mapping": [],
             "summary": {"diff_genes": 0, "mapped_genes": 0}}
    annotated = set(g["Gene ID"] for g in annotations)
    target = sorted(diff_genes & annotated)
    if len(diff_genes) - len(target):
        log(f"   ⚠️ {len(diff_genes) - len(target)} diff genes are missing from the annotation file; left to Stage2")
    log(f"   to assign (annotated): {len(target)}")
    if not target:
        with open(os.path.join(evidence_dir, "stage1_mappings.json"), "w",
                  encoding="utf-8") as f:
            json.dump(empty, f, ensure_ascii=False, indent=2)
        return empty

    # ---- per-theme "core term" anchor vectors ----
    core_terms = load_core_terms(output_base)
    core_anchors: Dict[str, torch.Tensor] = {}
    miss = 0
    for t in real_themes:
        tid = str(t["module_id"])
        cids = core_terms.get(tid, [])
        names = [term_index[c]["name"] for c in cids if c in term_index]
        miss += len(cids) - len(names)
        if not names:                       # fall back to all of the theme's term names
            names = [term_index[i]["name"] for i in theme_term_ids(t) if i in term_index]
        if not names:
            names = [t.get("theme_name", "") or tid]
        e = encoder.encode(names)
        if e is not None:
            core_anchors[tid] = e
    log(f"   core anchors: {len(core_anchors)} themes / "
        f"{sum(v.shape[0] for v in core_anchors.values())} anchors"
        + (f" (core terms missing from index: {miss})" if miss else ""))

    log(f"   computing embeddings for {len(target)} genes...")
    func_embs, go_embs, info_map = build_gene_embeddings(encoder, annotations, target)

    mappings, gene_first, no_text = [], [], []
    for gid in target:
        info = info_map[gid]
        if info["coeff"] == 0.0:
            no_text.append(gid); continue
        best = pick_best(score_gene_vs_themes(gid, info, func_embs, go_embs, core_anchors))
        if best is None:
            no_text.append(gid); continue
        tid = best["theme_id"]
        rationale = (f"semantic_score={best['weighted_sim']:.2f}; "
                     f"supported_fields={_fields_str(best['sim_details'])}; "
                     f"source=Stage1_unassigned_semantic(core_term_anchors)")
        mappings.append({
            "gene_id": gid, "theme_id": tid, "theme_name": theme_name.get(tid, ""),
            "confidence": best["final_score"], "weighted_sim": best["weighted_sim"],
            "coefficient": best["coefficient"], "final_score": best["final_score"],
            "sim_details": best["sim_details"], "rationale": rationale,
            "mapping_source": "Stage1_unassigned_semantic",
        })
        gene_first.append({"Gene ID": gid, "matches": [{
            "theme_id": tid, "theme_name": theme_name.get(tid, ""),
            "confidence": best["final_score"], "final_score": best["final_score"],
            "weighted_sim": best["weighted_sim"], "coefficient": best["coefficient"],
            "mapping_source": "Stage1_unassigned_semantic",
        }]})
    if no_text:
        log(f"   ⚠️ {len(no_text)} genes have no usable annotation text and were not assigned")

    out = {
        "stage1_mappings": mappings, "gene_first_mapping": gene_first,
        "summary": {
            "m00_term_genes": len(m00_genes),
            "theme_term_genes": len(theme_genes),
            "diff_genes": len(diff_genes), "diff_genes_annotated": len(target),
            "mapped_genes": len(mappings), "skipped_no_annotation": len(no_text),
            "anchor": "core_terms", "encoder": getattr(encoder, "name", "?"),
        },
    }
    out_path = os.path.join(evidence_dir, "stage1_mappings.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(out, f, ensure_ascii=False, indent=2)
    log(f"✅ Saved: {out_path}  ({len(mappings)} genes)")
    if mappings:
        per = defaultdict(int)
        for m in mappings:
            per[m["theme_id"]] += 1
        log("\n📊 Stage1_unassigned theme distribution (top 10):")
        for tid, n in sorted(per.items(), key=lambda x: -x[1])[:10]:
            log(f"   {tid:<6} {theme_name.get(tid, '')[:44]:<46} {n:>4} genes")
        sc = [m["weighted_sim"] for m in mappings]
        log(f"   semantic similarity: min {min(sc):.4f}  max {max(sc):.4f}  mean {sum(sc)/len(sc):.4f}")
    return out


# =========================================================
# Stage2: semantic mapping of the remaining input genes (with threshold)
# =========================================================

def run_stage2_semantic(output_base: str, encoder, themes: List[dict],
                        theme_embs: Dict[str, torch.Tensor], annotations: list,
                        already_mapped: Set[str]) -> dict:
    evidence_dir = os.path.join(output_base, "evidence_agent")
    log(f"\n{'=' * 60}")
    log(f"🔹 Stage2_semantic_best (threshold {THRESHOLD_ON} > {SIM_THRESHOLD})")
    log(f"{'=' * 60}")

    all_genes = set(g["Gene ID"] for g in annotations)
    target = sorted(all_genes - already_mapped)
    log(f"   total input genes: {len(all_genes)}")
    log(f"   mapped earlier:    {len(all_genes & already_mapped)}")
    log(f"   entering Stage2:   {len(target)}")

    empty = {"mappings": [], "gene_first_mapping": [], "rejected": [],
             "summary": {"candidates": 0}}
    if not target:
        with open(os.path.join(evidence_dir, "stage2_mappings.json"), "w",
                  encoding="utf-8") as f:
            json.dump(empty, f, ensure_ascii=False, indent=2)
        return empty

    log(f"   computing embeddings for {len(target)} genes...")
    func_embs, go_embs, info_map = build_gene_embeddings(encoder, annotations, target)
    real_ids = {str(t["module_id"]) for t in themes if not is_unassigned_theme(t)}
    cand_embs = {k: v for k, v in theme_embs.items() if k in real_ids}
    theme_name = {str(t["module_id"]): t.get("theme_name", "") for t in themes}

    mappings, gene_first, rejected, no_text = [], [], [], []
    for gid in target:
        info = info_map[gid]
        if info["coeff"] == 0.0:
            no_text.append(gid); continue
        best = pick_best(score_gene_vs_themes(gid, info, func_embs, go_embs, cand_embs))
        if best is None:
            no_text.append(gid); continue
        if best[THRESHOLD_ON] < SIM_THRESHOLD:
            rejected.append({"gene_id": gid, "best_theme_id": best["theme_id"],
                             "best_score": best[THRESHOLD_ON]})
            continue
        tid = best["theme_id"]
        rationale = (f"semantic_score={best['weighted_sim']:.2f}; "
                     f"supported_fields={_fields_str(best['sim_details'])}; "
                     f"source=Stage2_semantic_best")
        mappings.append({
            "gene_id": gid, "theme_id": tid, "theme_name": theme_name.get(tid, ""),
            "confidence": best["final_score"], "weighted_sim": best["weighted_sim"],
            "coefficient": best["coefficient"], "final_score": best["final_score"],
            "sim_details": best["sim_details"], "rationale": rationale,
            "mapping_source": "Stage2_semantic_best",
        })
        gene_first.append({"Gene ID": gid, "matches": [{
            "theme_id": tid, "theme_name": theme_name.get(tid, ""),
            "confidence": best["final_score"], "final_score": best["final_score"],
            "weighted_sim": best["weighted_sim"], "coefficient": best["coefficient"],
            "mapping_source": "Stage2_semantic_best",
        }]})

    log(f"   ✅ accepted {len(mappings)}   ❌ below threshold {len(rejected)}   "
        f"⚠️ no annotation {len(no_text)}")

    out = {
        "mappings": mappings, "gene_first_mapping": gene_first, "rejected": rejected,
        "summary": {
            "candidates": len(target), "accepted_genes": len(mappings),
            "rejected_genes": len(rejected), "skipped_no_annotation": len(no_text),
            "threshold": SIM_THRESHOLD, "threshold_on": THRESHOLD_ON,
            "theme_text_mode": THEME_TEXT_MODE, "encoder": getattr(encoder, "name", "?"),
        },
    }
    out_path = os.path.join(evidence_dir, "stage2_mappings.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(out, f, ensure_ascii=False, indent=2)
    log(f"✅ Saved: {out_path}")

    if mappings:
        per = defaultdict(int)
        for m in mappings:
            per[m["theme_id"]] += 1
        log("\n📊 Stage2 theme distribution (top 10):")
        for tid, n in sorted(per.items(), key=lambda x: -x[1])[:10]:
            log(f"   {tid:<6} {theme_name.get(tid, '')[:44]:<46} {n:>4} genes")
    return out


# =========================================================
# Theme confidence
# =========================================================

def compute_theme_context_similarity(encoder, themes: List[dict],
                                     context: str) -> Dict[str, float]:
    """cos(theme name, EXPERIMENT_CONTEXT).

    Uses the LLM-summarized theme_name (rather than term anchors) as each theme's
    representative text and computes cosine similarity against the context string.
    theme_embs (term anchor vectors) are still produced by build_theme_embeddings,
    but are used only for gene-theme matching in Stage1_unassigned / Stage2 and no
    longer participate in context similarity, so the score reflects how semantically
    close the "name the theme was given" is to the context.
    encode L2-normalizes vectors -> dot product is cosine.
    """
    if not context or not context.strip():
        return {}
    name_texts, tids = [], []
    for t in themes:
        nm = (t.get("theme_name") or "").strip()
        if nm:
            name_texts.append(nm)
            tids.append(str(t["module_id"]))
    if not name_texts:
        return {}
    name_embs = encoder.encode(name_texts)        # [n_themes, dim], normalized
    ctx = encoder.encode([context])               # [1, dim], normalized
    if name_embs is None or ctx is None:
        return {}
    sims = {}
    with torch.no_grad():
        cos = torch.mm(name_embs, ctx.t()).squeeze(1)   # [n_themes]
        for tid, c in zip(tids, cos.tolist()):
            sims[tid] = float(c)
    return sims


def load_core_term_descriptions(output_base: str) -> Dict[str, List[str]]:
    """thememiner_agent/02_core_terms.csv -> {module_id: [term_description, ...]}.

    These are the core (redundancy-filtered) GO/KEGG terms per theme — the same
    terms Thememiner fed to the LLM when naming the theme. Used only for context
    confidence (core term descriptions <-> experiment context) and LLM relevance
    scoring; for Stage1_unassigned anchor resolution use load_core_terms()
    (returns term_ids that can index term_index).

    Historical bug fix (readme/GenePrioritizer_Agent.md section 6): this function
    previously shared the name load_core_terms and, being defined later, shadowed
    it, so run_stage1_unassigned received a list of descriptions and could not hit
    term_index (keyed by term_id); the "core term anchors" almost always degenerated
    to all of the theme's term names.
    """
    path = os.path.join(output_base, "thememiner_agent", "02_core_terms.csv")
    core = defaultdict(list)
    if not os.path.exists(path):
        return core
    with open(path, encoding="utf-8") as fh:
        for row in csv.reader(fh):
            if len(row) < 4:                    # module,core_rank,term_id,description,source,...
                continue
            m = row[0]
            if not re.match(r"^M\d+$", m):
                continue
            desc = (row[3] or "").strip()
            if desc:
                core[m].append(desc)
    return core


def compute_theme_coreterm_similarity(encoder, themes, context, output_base):
    """mean cos(core_term_description, context) per theme — used RAW (no min-max).

    Replaces the old cos(theme_name, context): the score now reflects the theme's
    actual core GO/KEGG biology instead of the LLM-abstracted theme name.
    Returns (raw_dict, raw_dict): the raw mean cosine is used directly in the blend
    (no normalization / mapping to [0,1]).
    """
    if not context or not context.strip():
        return {}, {}
    core = load_core_term_descriptions(output_base)
    ctx_v = encoder.encode([context])
    if ctx_v is None:
        return {}, {}
    ctx_v = ctx_v[0]
    raw = {}
    for t in themes:
        tid = str(t.get("module_id"))
        terms = core.get(tid)
        if not terms:
            continue
        te = encoder.encode(terms)
        if te is None or te.numel() == 0:
            continue
        with torch.no_grad():
            raw[tid] = float((te @ ctx_v).mean())
    if not raw:
        return {}, {}
    return raw, raw      # use the raw cosine directly, no min-max normalization


_LLM_REL_SYSTEM = (
    "You are a plant molecular biologist. Given an experiment context and a "
    "functional module's GO/KEGG core terms, judge how biologically relevant the "
    "module is to that context, using known plant-pathogen / stress biology. "
    "Return ONLY JSON: {\"score\": <0.0-1.0>, \"reason\": \"<=18 words\"}. "
    "1.0 = directly central (the pathogen/stress process, defense signaling, the "
    "exact response); 0.5 = partially related (upstream/secondary metabolism that "
    "can contribute); 0.0 = unrelated housekeeping. Be discriminating; few modules "
    "exceed 0.8."
)


def _llm_relevance_one(api_url, api_key, model, context, tid, terms):
    """One LLM relevance call -> float score in [0,1] (or None on failure)."""
    payload = {"experiment_context": context, "theme_id": tid, "core_terms": terms}
    host = (api_url or "").lower()
    request = {
        "model": model,
        "messages": [{"role": "system", "content": _LLM_REL_SYSTEM},
                     {"role": "user", "content": json.dumps(payload, ensure_ascii=False)}],
        "temperature": 0, "max_tokens": 512,
        "response_format": {"type": "json_object"},
    }
    if "deepseek" in host:
        request["extra_body"] = {"thinking": {"type": "disabled"}}
    elif "bigmodel" in host or "glm" in host:
        request["thinking"] = {"type": "disabled"}
    url = api_url.rstrip("/") + "/chat/completions"
    for attempt in range(6):
        try:
            r = requests.post(url, headers={"Authorization": f"Bearer {api_key}",
                                            "Content-Type": "application/json"},
                              json=request, timeout=120)
            r.raise_for_status()
            content = r.json()["choices"][0]["message"]["content"] or ""
            m = re.search(r"\{.*\}", content, re.S)
            if not m:
                raise ValueError("no JSON in LLM response")
            return float(json.loads(m.group(0))["score"])
        except Exception as e:                     # noqa: BLE001
            if attempt < 5:
                time.sleep(2 ** attempt)
            else:
                log(f"   [LLM relevance] {tid} failed: {e}")
                return None


def compute_theme_llm_relevance(themes, context, output_base,
                                api_url, api_key, model):
    """LLM relevance score (0-1) per theme, from core terms vs experiment context.

    Returns {tid: score}; empty if no creds/context (caller then falls back to
    core-term similarity only).
    """
    if not (api_url and api_key and model and context and context.strip()):
        log("   [LLM relevance] missing credentials/context; skipping LLM scoring (core-term similarity only)")
        return {}
    core = load_core_term_descriptions(output_base)
    out = {}
    log(f"\n   LLM relevance scoring: {sum(1 for t in themes if core.get(str(t.get('module_id'))))} themes (model={model})")
    for t in themes:
        tid = str(t.get("module_id"))
        terms = core.get(tid)
        if not terms:
            continue
        s = _llm_relevance_one(api_url, api_key, model, context, tid, terms)
        if s is not None:
            out[tid] = s
    return out


def compute_theme_confidence(mean_gene_conf: float, tid: str,
                             ctx_sims: Dict[str, float],
                             llm_sims: Optional[Dict[str, float]] = None) -> Tuple[float, dict]:
    """
    context mode (new): conf = CORE_TERM_SIM_WEIGHT * core_sim + LLM_SCORE_WEIGHT * llm_score
      ctx_sims  now carries the min-max-normalized "core-term<->context semantic similarity"
                (falls back to mean if absent)
      llm_sims  carries the LLM relevance score (0-1); if missing, only core_sim is used
    mean mode unchanged: mean of gene confidences within the theme.
    """
    detail = {"mode": THEME_CONF_MODE, "mean_gene_confidence": round(mean_gene_conf, 4)}
    if THEME_CONF_MODE != "context" or tid not in ctx_sims:
        if THEME_CONF_MODE == "context":
            detail["note"] = "no core-term similarity; falling back to mean"
            detail["mode"] = "mean(fallback)"
        return mean_gene_conf, detail
    core_sim = ctx_sims[tid]
    detail["core_term_similarity"] = round(core_sim, 4)
    if llm_sims and tid in llm_sims:
        llm_score = llm_sims[tid]
        conf = CORE_TERM_SIM_WEIGHT * core_sim + LLM_SCORE_WEIGHT * llm_score
        detail["llm_relevance_score"] = round(llm_score, 4)
        detail["weights"] = {"core_term": CORE_TERM_SIM_WEIGHT, "llm": LLM_SCORE_WEIGHT}
        detail["mode"] = "coreterm+llm"
        return conf, detail
    detail["mode"] = "coreterm(no_llm)"
    detail["note"] = "no LLM score; core-term similarity only"
    return core_sim, detail


# =========================================================
# Aggregate -> final_mapping.json
# =========================================================

def build_final_mapping(output_base: str):
    evidence_dir = os.path.join(output_base, "evidence_agent")
    log(f"\n{'=' * 60}")
    log("🔹 Aggregating final_mapping")
    log(f"{'=' * 60}")

    def _load(name, key):
        p = os.path.join(evidence_dir, name)
        return load_json(p).get(key, []) if os.path.exists(p) else []

    records = (_load("stage1_core_mappings.json", "stage1_core_mappings")
               + _load("stage1_mappings.json", "stage1_mappings")
               + _load("stage2_mappings.json", "mappings"))

    gene_matches = defaultdict(list)
    for m in records:
        gene_matches[m["gene_id"]].append({
            "theme_id": m["theme_id"],
            "theme_name": m.get("theme_name", ""),
            "confidence": round(m.get("confidence", 0.0), 4),
            "rationale": m.get("rationale", ""),
            "mapping_source": m.get("mapping_source", ""),
            "evidence_terms": m.get("evidence_terms", []),
            "semantic_score": (round(m["weighted_sim"], 4)
                               if "weighted_sim" in m else None),
        })

    genes_output = []
    for gid in sorted(gene_matches):
        ms = gene_matches[gid]
        ms.sort(key=lambda x: _theme_sort_key(x["theme_id"]))
        genes_output.append({"Gene ID": gid, "matches": ms})

    output = {"genes": genes_output}
    out_path = os.path.join(evidence_dir, "final_mapping.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(output, f, ensure_ascii=False, indent=2)

    cnt = defaultdict(int)
    for g in genes_output:
        for m in g["matches"]:
            cnt[m["mapping_source"]] += 1
    log(f"   unique gene: {len(genes_output)}")
    log(f"   total pairs: {sum(cnt.values())}")
    for k in ("Stage1_core_term", "Stage1_unassigned_semantic", "Stage2_semantic_best"):
        log(f"   {k:<28} {cnt.get(k, 0)} pairs")
    log(f"✅ Saved: {out_path}")
    return output


# =========================================================
# Ensure the Planteome annotation file exists
# =========================================================

def ensure_planteome_annotations(output_base: str, skip: bool = False):
    """
    At the front of the pipeline, ensure genes_with_planteome_annotations.json exists.
    If it does not, read the gene list from geneprofiler_agent/gene_profiles.json and
    query the Planteome API for genes missing both Function and GO annotations.
    """
    evidence_dir = os.path.join(output_base, "evidence_agent")
    profiler_dir = os.path.join(output_base, "geneprofiler_agent")

    planteome_candidates = [
        os.path.join(evidence_dir, "genes_with_planteome_annotations.json"),
        os.path.join(profiler_dir, "genes_with_planteome_annotations.json"),
    ]
    planteome_found = any(os.path.exists(p) for p in planteome_candidates)
    if planteome_found or skip:
        return

    # Support both file names: GeneProfiler.json (original) or gene_profiles.json
    profiler_candidates = [
        os.path.join(profiler_dir, "GeneProfiler.json"),
        os.path.join(profiler_dir, "gene_profiles.json"),
    ]
    profiler_path = None
    for cp in profiler_candidates:
        if os.path.exists(cp):
            profiler_path = cp
            break
    if not profiler_path:
        log(f"  ⚠️ neither GeneProfiler.json nor gene_profiles.json exists under geneprofiler_agent/; cannot add Planteome annotations")
        return

    log(f"🌐 Querying Planteome API to add gene annotations (input: {os.path.basename(profiler_path)})...")
    profiler_data = load_json(profiler_path)
    # GeneProfiler.json is a column-oriented dict {row: value}; extract the Gene ID column into row dicts
    if isinstance(profiler_data, dict):
        # column format: { "Gene ID": {"0": "Bna...", ...}, "Function": {...} }
        gene_id_col = profiler_data.get("Gene ID", {})
        keys = sorted(gene_id_col.keys(), key=lambda k: int(k) if k.isdigit() else 9999)
        genes_rows = []
        for k in keys:
            row = {}
            for col_name, col_data in profiler_data.items():
                row[col_name] = col_data.get(k, "")
            genes_rows.append(row)
    elif isinstance(profiler_data, list):
        genes_rows = profiler_data
    else:
        genes_rows = []
    if not genes_rows:
        log(f"  ⚠️ {os.path.basename(profiler_path)} has an unsupported format or is empty; skipping Planteome queries")
        return

    cache_path = os.path.join(evidence_dir, "planteome_cache.json")
    os.makedirs(evidence_dir, exist_ok=True)
    genes_rows, fetched = inject_planteome_annotations(genes_rows, cache_path=cache_path)
    log(f"    Planteome API queries done: fetched annotations for {fetched} new genes")

    planteome_out_path = os.path.join(evidence_dir, "genes_with_planteome_annotations.json")
    with open(planteome_out_path, "w", encoding="utf-8") as f:
        json.dump(genes_rows, f, ensure_ascii=False, indent=2)
    log(f"    ✅ Saved: {planteome_out_path}")


# =========================================================
# Generate theme_mappings_result.json + theme_gene_pairs.json from final_mapping.json
# =========================================================

def generate_theme_outputs_from_final_mapping(output_base: str,
                                              ctx_sims: Optional[dict] = None,
                                              llm_sims: Optional[dict] = None):
    """
    Theme-first aggregation. Theme confidence is computed per THEME_CONF_MODE:
      mean    -- mean of gene confidences within the theme
      context -- CORE_TERM_SIM_WEIGHT*core-term similarity + LLM_SCORE_WEIGHT*LLM score
    """
    evidence_dir = os.path.join(output_base, "evidence_agent")
    theme_dir = os.path.join(output_base, "thememiner_agent")
    ctx_sims = ctx_sims or {}

    final_path = os.path.join(evidence_dir, "final_mapping.json")
    thememiner_path = os.path.join(theme_dir, "Thememiner.json")
    if not os.path.exists(final_path) or not os.path.exists(thememiner_path):
        log("  ⚠️ input files missing; skipping theme output generation")
        return

    final_data = load_json(final_path)
    thememiner_data = load_json(thememiner_path)

    theme_def_map = {str(t.get("module_id", "")): {
        "theme_name": t.get("theme_name", ""),
        "definition": t.get("theme_description", ""),
    } for t in thememiner_data}

    theme_genes_map = defaultdict(list)
    for g in final_data.get("genes", []):
        gid = g["Gene ID"]
        for m in g.get("matches", []):
            tid = m["theme_id"]
            if is_unassigned_module(tid):     # the unassigned pool is not a real theme
                continue
            theme_genes_map[tid].append({
                "Gene ID": gid,
                "confidence": m.get("confidence", 0.0),
                "rationale": m.get("rationale", ""),
                "mapping_source": m.get("mapping_source", ""),
            })

    sorted_tids = sorted(theme_genes_map.keys(), key=_theme_sort_key)

    theme_mappings, per_theme_counts = [], {}
    total_unique, total_pairs = set(), 0
    theme_conf_map = {}

    for tid in sorted_tids:
        rows = theme_genes_map[tid]
        # a gene may be supported by multiple terms; keep the highest confidence per gene
        gene_conf = {}
        for r in rows:
            gid, c = r["Gene ID"], r["confidence"]
            if gid not in gene_conf or c > gene_conf[gid]:
                gene_conf[gid] = c
        mean_conf = sum(gene_conf.values()) / len(gene_conf) if gene_conf else 0.0
        conf, detail = compute_theme_confidence(mean_conf, tid, ctx_sims, llm_sims)
        theme_conf_map[tid] = (conf, detail, gene_conf)

        td = theme_def_map.get(tid, {})
        theme_mappings.append({
            "theme_id": tid,
            "theme_name": td.get("theme_name", ""),
            "definition": td.get("definition", ""),
            "theme_confidence": round(conf, 4),
            "theme_confidence_detail": detail,
            "genes": sorted(rows, key=lambda x: x["confidence"], reverse=True),
        })
        per_theme_counts[tid] = len(gene_conf)
        total_unique.update(gene_conf)
        total_pairs += len(rows)

    profiler_dir = os.path.join(output_base, "geneprofiler_agent")
    input_total = 0
    for ap in (os.path.join(evidence_dir, "genes_with_planteome_annotations.json"),
               os.path.join(profiler_dir, "genes_with_planteome_annotations.json")):
        if os.path.exists(ap):
            d = load_json(ap)
            input_total = len(d) if isinstance(d, list) else len(d.get("Gene ID", {}))
            break

    theme_result = {
        "Theme_mapping": {"theme_mappings": theme_mappings},
        "theme_confidence_config": {
            "mode": THEME_CONF_MODE,
            "context_weight": CONTEXT_WEIGHT,
            "core_term_sim_weight": CORE_TERM_SIM_WEIGHT,
            "llm_score_weight": LLM_SCORE_WEIGHT,
            "experiment_context": EXPERIMENT_CONTEXT,
        },
        "stats": {
            "per_theme_unique_gene_counts": per_theme_counts,
            "total_unique_genes_across_themes": len(total_unique),
            "total_mapped_pairs": total_pairs,
        },
        "gene_coverage": {
            "input_total_unique_genes": input_total,
            "unique_mapped_genes": len(total_unique),
            "unmapped_computed": input_total - len(total_unique),
            "total_mapped_pairs": total_pairs,
        },
    }
    p1 = os.path.join(evidence_dir, "theme_mappings_result.json")
    with open(p1, "w", encoding="utf-8") as f:
        json.dump(theme_result, f, ensure_ascii=False, indent=2)
    log(f"  ✅ Saved: {p1}  ({len(theme_mappings)} themes, {total_pairs} pairs)")

    theme_gene_list = []
    for tid in sorted_tids:
        conf, detail, gene_conf = theme_conf_map[tid]
        td = theme_def_map.get(tid, {})
        entry = {
            "theme_id": tid,
            "theme_name": td.get("theme_name", ""),
            "gene_count": len(gene_conf),
            "theme_confidence": f"{conf:.3f}",
            "theme_confidence_mode": detail.get("mode", THEME_CONF_MODE),
            "mean_gene_confidence": f"{detail.get('mean_gene_confidence', 0.0):.3f}",
            "Gene ID": " ".join(gene_conf.keys()),
        }
        if "core_term_similarity" in detail:
            entry["core_term_similarity"] = f"{detail['core_term_similarity']:.3f}"
            entry["context_similarity"] = entry["core_term_similarity"]   # backward-compatibility alias
        if "llm_relevance_score" in detail:
            entry["llm_relevance_score"] = f"{detail['llm_relevance_score']:.3f}"
        theme_gene_list.append(entry)

    p2 = os.path.join(evidence_dir, "theme_gene_pairs.json")
    with open(p2, "w", encoding="utf-8") as f:
        json.dump(theme_gene_list, f, ensure_ascii=False, indent=2)
    log(f"  ✅ Saved: {p2}  ({len(theme_gene_list)} themes)")


# =========================================================
# Main entry
# =========================================================

def main():
    global SIM_THRESHOLD, THEME_TEXT_MODE, THEME_CONF_MODE
    global EXPERIMENT_CONTEXT, CONTEXT_WEIGHT

    parser = argparse.ArgumentParser(description="Evidence Agent — three-stage evidence mapping")
    parser.add_argument("--output_dir", required=True,
                        help="results root directory (containing enrich_agent/thememiner_agent/)")
    parser.add_argument("--term_table", default=None,
                        help="path to 01_term_table.csv (default <output_dir>/enrich_agent/01_term_table.csv)")
    parser.add_argument("--skip_planteome", action="store_true")
    parser.add_argument("--sim_threshold", type=float, default=None)
    parser.add_argument("--theme_text_mode", choices=["name", "anchors", "both"],
                        default=None, help="source of theme anchor text (default anchors)")
    parser.add_argument("--theme_conf_mode", choices=["mean", "context"],
                        default=None, help="theme confidence algorithm (default mean)")
    parser.add_argument("--experiment_context", default=None,
                        help="experiment context description; enables --theme_conf_mode context when provided")
    parser.add_argument("--context_weight", type=float, default=None,
                        help=f"weight of semantic similarity in context mode (default {CONTEXT_WEIGHT})")
    parser.add_argument("--encoder", choices=["auto", "medcpt", "lexical"],
                        default="auto")
    parser.add_argument("--api_url", default=None,
                        help="LLM base URL (theme relevance scoring; default reads GLM_BASE_URL/BASE_URL from .env)")
    parser.add_argument("--api_key", default=None, help="LLM API key (default reads .env)")
    parser.add_argument("--model", default=None,
                        help="LLM model name (default GLM_MODEL_NAME/MODEL from .env)")
    args = parser.parse_args()

    if args.sim_threshold is not None:
        SIM_THRESHOLD = args.sim_threshold
    if args.theme_text_mode is not None:
        THEME_TEXT_MODE = args.theme_text_mode
    if args.experiment_context is not None:
        EXPERIMENT_CONTEXT = args.experiment_context
    if args.context_weight is not None:
        CONTEXT_WEIGHT = args.context_weight
    if args.theme_conf_mode is not None:
        THEME_CONF_MODE = args.theme_conf_mode
    elif EXPERIMENT_CONTEXT.strip():
        THEME_CONF_MODE = "context"     # context provided -> default to the second algorithm

    output_base = args.output_dir
    term_table = args.term_table or os.path.join(
        output_base, "enrich_agent", "01_term_table.csv")

    log("🧬 Evidence Agent — three-stage evidence mapping")
    log(f"   output root:      {output_base}")
    log(f"   term_table:       {term_table}")
    log(f"   Stage2 threshold: {THRESHOLD_ON} > {SIM_THRESHOLD}")
    log(f"   theme anchor text: {THEME_TEXT_MODE}")
    log(f"   theme confidence: {THEME_CONF_MODE}"
        + (f" (context_weight={CONTEXT_WEIGHT})" if THEME_CONF_MODE == "context" else ""))
    if EXPERIMENT_CONTEXT.strip():
        log(f"   experiment context: {EXPERIMENT_CONTEXT[:80]}")

    ensure_planteome_annotations(output_base, skip=args.skip_planteome)

    log("\n📥 Loading theme definitions and term index...")
    themes = load_json(os.path.join(output_base, "thememiner_agent", "Thememiner.json"))
    log(f"   Themes: {len(themes)}")
    term_index = load_term_gene_index(output_base)
    term_rows = load_term_table(term_table)
    annotations = load_annotations(output_base)
    log(f"   annotated genes: {len(annotations)}")

    # ---- Stage1_core_term: no embeddings needed ----
    s1c = run_stage1_core_term(output_base, term_rows, themes)
    mapped = set(m["gene_id"] for m in s1c["stage1_core_mappings"])

    # ---- encoder + theme anchors (shared by the last two stages and context similarity) ----
    encoder = build_encoder(args.encoder)
    theme_embs = build_theme_embeddings(encoder, themes, term_index)

    s1u = run_stage1_unassigned(output_base, encoder, themes, term_rows, term_index,
                                annotations, mapped)
    mapped |= set(m["gene_id"] for m in s1u["stage1_mappings"])

    s2 = run_stage2_semantic(output_base, encoder, themes, theme_embs,
                             annotations, mapped)

    ctx_sims, llm_sims = {}, {}
    if THEME_CONF_MODE == "context":
        # LLM credentials (CLI > .env), used for theme relevance scoring
        llm_url = args.api_url or os.environ.get("GLM_BASE_URL") or os.environ.get("BASE_URL") or ""
        llm_key = args.api_key or os.environ.get("GLM_API_KEY") or os.environ.get("API_KEY") or ""
        llm_model = args.model or LLM_REL_MODEL or os.environ.get("GLM_MODEL_NAME") or os.environ.get("MODEL") or ""
        # core-term<->context semantic similarity (min-max normalized), replacing the old cos(theme_name, context)
        ctx_sims, _core_raw = compute_theme_coreterm_similarity(
            encoder, themes, EXPERIMENT_CONTEXT, output_base)
        log(f"\n   core-term context similarity: {len(ctx_sims)} themes")
        llm_sims = compute_theme_llm_relevance(
            themes, EXPERIMENT_CONTEXT, output_base, llm_url, llm_key, llm_model)
        log(f"   LLM relevance scores: {len(llm_sims)} themes")

    try:
        build_final_mapping(output_base)
    except Exception as e:
        log(f"  ⚠️ failed to generate the aggregated mapping file: {e}")
    try:
        generate_theme_outputs_from_final_mapping(output_base, ctx_sims, llm_sims)
    except Exception as e:
        log(f"  ⚠️ failed to generate theme output files: {e}")

    log("\n✅ Evidence Agent done.")
    return {"stage1_core": s1c, "stage1_unassigned": s1u, "stage2": s2}


if __name__ == "__main__":
    main()