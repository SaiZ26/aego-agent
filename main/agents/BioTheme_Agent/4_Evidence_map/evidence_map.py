#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Evidence Agent — 三阶段证据映射
================================

  Stage1_core_term            确定性直接映射
      读 01_term_table.csv，除 M00_unassigned 外各模块的 GO/KEGG term
      所对应的基因，直接映射到该模块的主题。
      基因置信度沿用原公式：0.75 + 0.25 * logistic(-log10 p) + 命中数加成。

  Stage1_unassigned_semantic  未分配池差异基因语义补位
      M00_unassigned 的 term 基因并集 − 其余模块 term 基因并集 = 差异基因，
      与各主题锚点算语义相似度，分配到最高的主题（不设阈值）。
      按构造，这批基因与 Stage1_core_term 天然不重叠。

  Stage2_semantic_best        其余输入基因语义映射
      剩余基因与各主题算 MedCPT 语义相似度(weighted_sim)；与所有主题的最大相似度
      < SIM_THRESHOLD(默认 0.60) 的基因直接丢弃，>= 0.60 的基因分配到相似度最高的主题。

主题锚点文本 = 该主题下所有 GO/KEGG term 的功能名（THEME_TEXT_MODE="anchors"）。
term 名来自本体，跨 run 不变，不受 LLM 改写主题名影响。

主题置信度两种算法（THEME_CONF_MODE）：
  mean      主题内所有基因置信度的均值
  context   0.5 * 基因置信度均值 + 0.5 * cos(主题锚点, EXPERIMENT_CONTEXT)
            仅在提供 EXPERIMENT_CONTEXT 时可用

输入：
  <term_table>                                     01_term_table.csv
  enrich_agent/gokegg/*.json                       GO/KEGG term（含 genes）
  thememiner_agent/Thememiner.json                 主题定义
  evidence_agent/genes_with_planteome_annotations.json

输出（evidence_agent/）：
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
    """定位 main/ 目录（含 embedding_model/ 与 species/）。

    优先读环境变量 GENEAGENT_MAIN_DIR（geneagent.run_agent 启动时按快照根的
    main_dir.txt 设置，使本包可从任意位置引用仓库级 MedCPT 模型与缓存）；
    未设置时沿父目录向上探测。"""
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
    return os.path.dirname(_PROJECT_ROOT)  # 兜底: 保持旧行为


# =========================================================
# 全局配置
# =========================================================

SIM_THRESHOLD = 0.60          # Stage2 保留阈值：与所有主题的最大语义相似度 < 此值则丢弃
THRESHOLD_ON = "weighted_sim"  # 阈值作用于 MedCPT 语义相似度(weighted_sim)，不再用注释完整度折算的 final_score

# 主题锚点文本来源：
#   "anchors" = 该主题下 GO/KEGG term 的功能名（默认，跨 run 稳定）
#   "name"    = 仅主题名称
#   "both"    = 主题名 + term 功能名
THEME_TEXT_MODE = "anchors"

# 主题置信度算法："mean" 或 "context"
THEME_CONF_MODE = "mean"
# 实验背景描述；提供后可用 THEME_CONF_MODE="context"
EXPERIMENT_CONTEXT = ""
CONTEXT_WEIGHT = 0.7          # context 模式下语义相似度(背景)权重；基因置信度权重 = 1 - 此值 = 0.3
# context 模式（新版）：主题置信度 = CORE_TERM_SIM_WEIGHT * (核心term↔背景语义相似度, min-max)
#                                    + LLM_SCORE_WEIGHT * (LLM 对「核心term 与 背景」相关性评分)
CORE_TERM_SIM_WEIGHT = 0.1
LLM_SCORE_WEIGHT = 0.9
LLM_REL_MODEL = ""            # LLM 相关性评分模型；空 -> 读 .env 的 GLM_MODEL_NAME/MODEL

# Stage1_core_term 置信度公式的半饱和常数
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
# 数据加载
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
    raise FileNotFoundError("genes_with_planteome_annotations.json 未找到")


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
    term_id -> {"name": 功能名, "genes": set(基因)}。

    显著与不显著 term 都读入：Stage1_unassigned 要算的是"M00 的 term 基因"减去
    "其余模块 term 基因"，两边必须用同一套完整的 term-基因对应关系，
    只读显著 term 会让差集虚高。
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
    log(f"   term 索引: {len(idx)} 个 term（来自 {len(loaded)} 个文件）")
    return idx


def load_term_table(path: str) -> List[dict]:
    """
    读 Step1 产出的 01_term_table.csv。
    需要的列：module, term_id, description, source, p_value, genes(以 / 分隔)。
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
    log(f"   term_table: {len(rows)} 行, "
        f"{len({r['module'] for r in rows})} 个模块")
    return rows


def _theme_sort_key(tid: str):
    """theme_id 可能是 '3' 也可能是 'M03'，统一抽数字排序。"""
    m = re.search(r"\d+", str(tid))
    return (0, int(m.group())) if m else (1, str(tid))


# =========================================================
# 文本编码器
# =========================================================

# ---- evidence_embedding_cache 命中（文本哈希跳过 MedCPT）----
# 缓存由 main/species/build_evidence_embeddings.py 预生成（mean/512/L2），存于
# main/species/evidence_embedding_cache/*.npz，key = sha256(clean_text(text))[:16]。
# 命中即跳过 MedCPT 编码，大幅加速 Stage1_unassigned / Stage2 的基因与主题锚点编码。
_EMBED_CACHE: Optional[dict] = None


def _embed_cache_dir() -> str:
    # 缓存在 main/species/evidence_embedding_cache。
    return os.path.join(_main_dir(), "species", "evidence_embedding_cache")


def _load_embed_cache() -> dict:
    """加载 evidence_embedding_cache 下所有 *.npz，合并为 {text_hash: np.float32[768]}。
    与 build_evidence_embeddings.py 的 key (sha256(clean_text(text))[:16]) 一致。"""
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
                log(f"  [embed-cache] 跳过 {fn}: {e}")
    log(f"  [embed-cache] 加载 {len(cache)} 条预计算向量 (来自 {cdir})")
    _EMBED_CACHE = cache
    return cache


def _text_hash(text: str) -> str:
    import hashlib
    return hashlib.sha256(clean_text(text).encode("utf-8")).hexdigest()[:16]


class MedCPTEncoder:
    """MedCPT 句向量。"""

    name = "medcpt"

    def __init__(self, model_dir: Optional[str] = None):
        from transformers import AutoTokenizer, AutoModel
        if model_dir is None:
            model_dir = os.path.join(_main_dir(), "embedding_model", "medcpt")
        log(f"\n🧠 加载 MedCPT 模型: {model_dir}")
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
        # 1) evidence_embedding_cache 命中（按 clean_text 哈希）：命中直接用预计算向量，
        #    未命中的才送 MedCPT 批量编码。编码方式与 build_evidence_embeddings.py 一致，
        #    故命中向量与实时编码可混用。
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
    离线回退编码器：HashingVectorizer 词袋 + L2 归一化，无状态、无需下载权重。

    只做词面重叠，不理解同义词（"jasmonate" 与 "JA signalling" 相似度会偏低），
    结果与 MedCPT 不可直接比较。仅用于无法加载 MedCPT 时跑通流程。
    """

    name = "lexical"

    def __init__(self, n_features: int = 2 ** 14):
        from sklearn.feature_extraction.text import HashingVectorizer
        log(f"\n🔤 使用词面回退编码器 LexicalEncoder (dim={n_features})")
        log("   ⚠️ 非语义模型，相似度数值与 MedCPT 不可比")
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
    """kind: medcpt | lexical | auto（auto 优先 MedCPT，失败回退词面）。"""
    if kind == "lexical":
        return LexicalEncoder()
    try:
        return MedCPTEncoder(model_dir)
    except Exception as e:
        if kind == "medcpt":
            raise
        log(f"   ⚠️ MedCPT 不可用（{type(e).__name__}: {e}），回退词面编码器")
        return LexicalEncoder()


def build_theme_embeddings(encoder, themes: List[dict],
                           term_index: Dict[str, dict]) -> Dict[str, torch.Tensor]:
    """每个主题的锚点向量集合，tid -> [n_anchors, dim]。"""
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
    log(f"   主题锚点向量: {len(embs)} 个主题 / {n_anchor} 条锚点 "
        f"(mode={THEME_TEXT_MODE})")
    return embs


def build_gene_embeddings(encoder, annotations: list,
                          gene_ids: List[str]) -> Tuple[dict, dict, dict]:
    """一批基因的 function / go 两视角向量。"""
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
    """基因 vs 各主题：每视角对该主题全部锚点取平均余弦，两视角再平均，乘完整度系数。"""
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
# 文本清洗 / Planteome 注释 / 基因文本提取（沿用原实现）
# =========================================================

def clean_text(text: str) -> str:
    """清洗文本：替换 | 为逗号，去除多余空白。"""
    if not text or text == "None":
        return ""
    text = re.sub(r"\s*\|\s*", ", ", str(text))
    text = re.sub(r"\s+", " ", text).strip()
    return text


# =========================================================
# Planteome API（补充 Function+GO 都空的基因）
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
    对每个基因补充 Planteome 注释。
    仅当 Function 和 Gene Ontology 都为空时才查询 Planteome API。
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

        # 仅当 Function 和 GO 都缺失时，才查 Planteome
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
# 基因文本提取
# =========================================================


def get_gene_text(annotations: dict, gene_id: str, view: str) -> str:
    """
    获取基因的指定视角文本。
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
    """返回基因的注释质量分类。"""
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
    """生成 Theme 的嵌入文本：仅主题名称（不再拼 description）。

    Stage2 语义相似度用 MedCPT 对基因注释 vs 主题文本算余弦；
    主题文本这里只取 theme_name（description 跨 run 被 LLM 重写会导致向量漂移）。
    """
    for t in themes:
        if str(t["module_id"]) == theme_id:
            return t.get("theme_name", "")
    return ""

def get_gene_info_fast(ann_index: dict, gene_id: str) -> dict:
    """get_gene_info 的索引版：注释表预先转成 dict，避免每个基因线性扫描。"""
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
# Stage1_core_term：term_table 中非 M00 模块的 term 基因直接映射
# =========================================================

def run_stage1_core_term(output_base: str, term_rows: List[dict],
                         themes: List[dict]) -> dict:
    """
    01_term_table.csv 中，除 M00_unassigned 外各模块的 GO/KEGG term 所对应的基因，
    直接映射到该模块对应的主题。这是最强的证据——基因确实出现在该模块某个
    富集 term 的命中列表里，不需要语义推断。

    基因置信度沿用原公式（半饱和 logistic + 命中 term 数加成）：
        raw       = -log10(p_value)
        log_score = raw / (raw + C)          C = CONF_HALF_SAT
        bonus     = min((hit_term_count - 1) * 0.02, 0.10)
        conf      = clip(0.75 + 0.25 * log_score + bonus, 0.75, 1.00)
    """
    evidence_dir = os.path.join(output_base, "evidence_agent")
    os.makedirs(evidence_dir, exist_ok=True)

    log(f"\n{'=' * 60}")
    log("🔹 Stage1_core_term：模块 term 基因直接映射")
    log(f"{'=' * 60}")

    theme_name = {str(t["module_id"]): t.get("theme_name", "") for t in themes}
    rows = [r for r in term_rows if not is_unassigned_module(r["module"])]
    skipped_m00 = len(term_rows) - len(rows)
    log(f"   参与直接映射的 term: {len(rows)}（跳过 M00 的 {skipped_m00} 个）")

    # gene -> module -> 证据聚合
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

    log(f"   映射基因: {len(gene_first)}   gene-theme pairs: {len(mappings)}")
    multi = sum(1 for gf in gene_first if len(gf["matches"]) > 1)
    log(f"   命中多个主题的基因: {multi}")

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
    log(f"✅ 已保存: {out_path}")

    if mappings:
        per = defaultdict(int)
        for m in mappings:
            per[m["theme_id"]] += 1
        log("\n📊 Stage1_core_term 主题分布 (top 10):")
        for tid, n in sorted(per.items(), key=lambda x: -x[1])[:10]:
            log(f"   {tid:<6} {theme_name.get(tid, '')[:44]:<46} {n:>4} 基因")
        cs = [m["confidence"] for m in mappings]
        log(f"   置信度: 最小 {min(cs):.4f}  最大 {max(cs):.4f}  平均 {sum(cs)/len(cs):.4f}")

    return out


# =========================================================
# Stage1_unassigned_semantic：M00 差异基因语义补位
# =========================================================

def load_core_terms(output_base: str) -> Dict[str, list]:
    """02_core_terms.csv -> {module_id: [核心 term_id, ...]}（每主题的核心 term）。

    返回 term_id（而非 description），供 run_stage1_unassigned 经 term_index
    解析核心 term 功能名作为锚点；description 视角见 load_core_term_descriptions。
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
    Stage1 第二步：M00-only 差异基因按「核心 term」语义补位到最高相似主题。

    差异基因 = (01_term_table.csv 中 M00_unassigned 各 term 的基因并集)
               − (Thememiner.json 所有主题 term 的基因并集)
    锚点 = 每个主题「核心 term」(02_core_terms.csv) 名称的 MedCPT 向量；
           某主题无核心 term 时退回该主题全部 term 名。
    分配 = argmax 语义相似度，不设阈值（把 M00 残留基因都补进主题）。
    无注释文本的基因跳过（留给 Stage2 处理）。
    """
    evidence_dir = os.path.join(output_base, "evidence_agent")
    real_themes = [t for t in themes if not is_unassigned_theme(t)]
    real_ids = {str(t["module_id"]) for t in real_themes}
    theme_name = {str(t["module_id"]): t.get("theme_name", "") for t in themes}

    log(f"\n{'=' * 60}")
    log("🔹 Stage1_unassigned_semantic：M00 差异基因按核心 term 语义补位")
    log(f"{'=' * 60}")

    # ---- M00 基因 vs 所有真实主题 term 基因（均来自 01_term_table.csv）----
    m00_genes, theme_genes = set(), set()
    for r in term_rows:
        gs = set(r.get("genes", []))
        if is_unassigned_module(r["module"]):
            m00_genes |= gs
        elif r["module"] in real_ids:
            theme_genes |= gs
    diff_genes = m00_genes - theme_genes - already_mapped
    log(f"   M00 term 基因并集:        {len(m00_genes)}")
    log(f"   真实主题 term 基因并集:   {len(theme_genes)}")
    log(f"   差异基因(仅 M00,未映射):  {len(diff_genes)}")

    empty = {"stage1_mappings": [], "gene_first_mapping": [],
             "summary": {"diff_genes": 0, "mapped_genes": 0}}
    annotated = set(g["Gene ID"] for g in annotations)
    target = sorted(diff_genes & annotated)
    if len(diff_genes) - len(target):
        log(f"   ⚠️ {len(diff_genes) - len(target)} 个差异基因不在注释文件中，交给 Stage2")
    log(f"   待分配(有注释): {len(target)}")
    if not target:
        with open(os.path.join(evidence_dir, "stage1_mappings.json"), "w",
                  encoding="utf-8") as f:
            json.dump(empty, f, ensure_ascii=False, indent=2)
        return empty

    # ---- 每主题「核心 term」锚点向量 ----
    core_terms = load_core_terms(output_base)
    core_anchors: Dict[str, torch.Tensor] = {}
    miss = 0
    for t in real_themes:
        tid = str(t["module_id"])
        cids = core_terms.get(tid, [])
        names = [term_index[c]["name"] for c in cids if c in term_index]
        miss += len(cids) - len(names)
        if not names:                       # 退回该主题全部 term 名
            names = [term_index[i]["name"] for i in theme_term_ids(t) if i in term_index]
        if not names:
            names = [t.get("theme_name", "") or tid]
        e = encoder.encode(names)
        if e is not None:
            core_anchors[tid] = e
    log(f"   核心锚点: {len(core_anchors)} 主题 / "
        f"{sum(v.shape[0] for v in core_anchors.values())} 条锚点"
        + (f" (核心 term 缺索引 {miss})" if miss else ""))

    log(f"   计算 {len(target)} 个基因的嵌入...")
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
        log(f"   ⚠️ {len(no_text)} 个基因无可用注释文本，未分配")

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
    log(f"✅ 已保存: {out_path}  ({len(mappings)} 基因)")
    if mappings:
        per = defaultdict(int)
        for m in mappings:
            per[m["theme_id"]] += 1
        log("\n📊 Stage1_unassigned 主题分布 (top 10):")
        for tid, n in sorted(per.items(), key=lambda x: -x[1])[:10]:
            log(f"   {tid:<6} {theme_name.get(tid, '')[:44]:<46} {n:>4} 基因")
        sc = [m["weighted_sim"] for m in mappings]
        log(f"   语义相似度: 最小 {min(sc):.4f}  最大 {max(sc):.4f}  平均 {sum(sc)/len(sc):.4f}")
    return out


# =========================================================
# Stage2：其余输入基因语义映射（阈值）
# =========================================================

def run_stage2_semantic(output_base: str, encoder, themes: List[dict],
                        theme_embs: Dict[str, torch.Tensor], annotations: list,
                        already_mapped: Set[str]) -> dict:
    evidence_dir = os.path.join(output_base, "evidence_agent")
    log(f"\n{'=' * 60}")
    log(f"🔹 Stage2_semantic_best（阈值 {THRESHOLD_ON} > {SIM_THRESHOLD}）")
    log(f"{'=' * 60}")

    all_genes = set(g["Gene ID"] for g in annotations)
    target = sorted(all_genes - already_mapped)
    log(f"   输入基因总数: {len(all_genes)}")
    log(f"   前序已映射:   {len(all_genes & already_mapped)}")
    log(f"   进入 Stage2:  {len(target)}")

    empty = {"mappings": [], "gene_first_mapping": [], "rejected": [],
             "summary": {"candidates": 0}}
    if not target:
        with open(os.path.join(evidence_dir, "stage2_mappings.json"), "w",
                  encoding="utf-8") as f:
            json.dump(empty, f, ensure_ascii=False, indent=2)
        return empty

    log(f"   计算 {len(target)} 个基因的嵌入...")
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

    log(f"   ✅ 接受 {len(mappings)}   ❌ 低于阈值 {len(rejected)}   "
        f"⚠️ 无注释 {len(no_text)}")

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
    log(f"✅ 已保存: {out_path}")

    if mappings:
        per = defaultdict(int)
        for m in mappings:
            per[m["theme_id"]] += 1
        log("\n📊 Stage2 主题分布 (top 10):")
        for tid, n in sorted(per.items(), key=lambda x: -x[1])[:10]:
            log(f"   {tid:<6} {theme_name.get(tid, '')[:44]:<46} {n:>4} 基因")
    return out


# =========================================================
# 主题置信度
# =========================================================

def compute_theme_context_similarity(encoder, themes: List[dict],
                                     context: str) -> Dict[str, float]:
    """cos(主题名称, EXPERIMENT_CONTEXT)。

    改用 LLM 归纳的 theme_name（而非 term 锚点）作为每个主题的代表文本，
    与背景串做余弦相似度。theme_embs（term 锚点向量）仍由 build_theme_embeddings
    产出，专供 Stage1_unassigned / Stage2 的基因-主题匹配使用，这里不再参与背景相似度，
    从而让分数取决于"主题被起的名字"对背景的语义贴近度。
    encode 已对向量 L2 归一化 -> 点积即余弦。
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
    name_embs = encoder.encode(name_texts)        # [n_themes, dim], 已归一化
    ctx = encoder.encode([context])               # [1, dim], 已归一化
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
    terms Thememiner fed to the LLM when naming the theme. 仅供 context 置信度
    (核心 term 描述 ↔ 实验背景) 与 LLM 相关性评分使用；Stage1_unassigned 的
    锚点解析请用 load_core_terms()（返回 term_id，可索引 term_index）。

    历史缺陷修复（readme/GenePrioritizer_Agent.md 第 6 节）：本函数此前与
    load_core_terms 同名，且定义在后、覆盖了前者，导致
    run_stage1_unassigned 拿到的是 description 列表而无法命中 term_index
    （按 term_id 索引），"核心 term 锚点"几乎总是退化成该主题全部 term 名。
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
    return raw, raw      # 直接用原始余弦相似度，不再做 min-max 归一化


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
        log("   [LLM relevance] 缺凭证/背景，跳过 LLM 评分（仅用 core-term 相似度）")
        return {}
    core = load_core_term_descriptions(output_base)
    out = {}
    log(f"\n   LLM 相关性评分: {sum(1 for t in themes if core.get(str(t.get('module_id'))))} 主题 (model={model})")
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
    context 模式（新版）: conf = CORE_TERM_SIM_WEIGHT * core_sim + LLM_SCORE_WEIGHT * llm_score
      ctx_sims  现携带 min-max 归一化的「核心term↔背景语义相似度」(无则回退 mean)
      llm_sims  携带 LLM 相关性评分(0-1)；缺失则仅用 core_sim
    mean 模式不变：主题内基因置信度均值。
    """
    detail = {"mode": THEME_CONF_MODE, "mean_gene_confidence": round(mean_gene_conf, 4)}
    if THEME_CONF_MODE != "context" or tid not in ctx_sims:
        if THEME_CONF_MODE == "context":
            detail["note"] = "无 core-term 相似度，回退 mean"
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
    detail["note"] = "无 LLM 评分，仅 core-term 相似度"
    return core_sim, detail


# =========================================================
# 汇总 → final_mapping.json
# =========================================================

def build_final_mapping(output_base: str):
    evidence_dir = os.path.join(output_base, "evidence_agent")
    log(f"\n{'=' * 60}")
    log("🔹 汇总 final_mapping")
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
    log(f"   总 pairs:    {sum(cnt.values())}")
    for k in ("Stage1_core_term", "Stage1_unassigned_semantic", "Stage2_semantic_best"):
        log(f"   {k:<28} {cnt.get(k, 0)} pairs")
    log(f"✅ 已保存: {out_path}")
    return output


# =========================================================
# 确保 Planteome 注释文件存在
# =========================================================

def ensure_planteome_annotations(output_base: str, skip: bool = False):
    """
    在流水线最前面确保 genes_with_planteome_annotations.json 存在。
    如果不存在，从 geneprofiler_agent/gene_profiles.json 读取基因列表，
    对 Function 和 GO 都缺失的基因查询 Planteome API 补充注释。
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

    # 兼容两种文件名：GeneProfiler.json（原版）或 gene_profiles.json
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
        log(f"  ⚠️ geneprofiler_agent/ 下 GeneProfiler.json / gene_profiles.json 均不存在，无法补充 Planteome 注释")
        return

    log(f"🌐 查询 Planteome API 补充基因注释（输入: {os.path.basename(profiler_path)}）...")
    profiler_data = load_json(profiler_path)
    # GeneProfiler.json 是列式字典结构 {row: value}，提取 Gene ID 列转为行列表
    if isinstance(profiler_data, dict):
        # 列式格式：{ "Gene ID": {"0": "Bna...", ...}, "Function": {...} }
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
        log(f"  ⚠️ {os.path.basename(profiler_path)} 格式不支持或为空，跳过 Planteome 查询")
        return

    cache_path = os.path.join(evidence_dir, "planteome_cache.json")
    os.makedirs(evidence_dir, exist_ok=True)
    genes_rows, fetched = inject_planteome_annotations(genes_rows, cache_path=cache_path)
    log(f"    Planteome API 查询完成: 新获取 {fetched} 个基因的注释")

    planteome_out_path = os.path.join(evidence_dir, "genes_with_planteome_annotations.json")
    with open(planteome_out_path, "w", encoding="utf-8") as f:
        json.dump(genes_rows, f, ensure_ascii=False, indent=2)
    log(f"    ✅ 已保存: {planteome_out_path}")


# =========================================================
# 从 final_mapping.json 生成 theme_mappings_result.json + theme_gene_pairs.json
# =========================================================

def generate_theme_outputs_from_final_mapping(output_base: str,
                                              ctx_sims: Optional[dict] = None,
                                              llm_sims: Optional[dict] = None):
    """
    theme-first 汇总。主题置信度按 THEME_CONF_MODE 计算：
      mean    —— 主题内基因置信度均值
      context —— CORE_TERM_SIM_WEIGHT*核心term相似度 + LLM_SCORE_WEIGHT*LLM评分
    """
    evidence_dir = os.path.join(output_base, "evidence_agent")
    theme_dir = os.path.join(output_base, "thememiner_agent")
    ctx_sims = ctx_sims or {}

    final_path = os.path.join(evidence_dir, "final_mapping.json")
    thememiner_path = os.path.join(theme_dir, "Thememiner.json")
    if not os.path.exists(final_path) or not os.path.exists(thememiner_path):
        log("  ⚠️ 输入文件缺失，跳过 theme 输出生成")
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
            if is_unassigned_module(tid):     # 未分配池不是真实主题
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
        # 同一基因可能由多个 term 支撑，取最高置信度去重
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
    log(f"  ✅ 已保存: {p1}  ({len(theme_mappings)} themes, {total_pairs} pairs)")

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
            entry["context_similarity"] = entry["core_term_similarity"]   # 向后兼容别名
        if "llm_relevance_score" in detail:
            entry["llm_relevance_score"] = f"{detail['llm_relevance_score']:.3f}"
        theme_gene_list.append(entry)

    p2 = os.path.join(evidence_dir, "theme_gene_pairs.json")
    with open(p2, "w", encoding="utf-8") as f:
        json.dump(theme_gene_list, f, ensure_ascii=False, indent=2)
    log(f"  ✅ 已保存: {p2}  ({len(theme_gene_list)} themes)")


# =========================================================
# 主入口
# =========================================================

def main():
    global SIM_THRESHOLD, THEME_TEXT_MODE, THEME_CONF_MODE
    global EXPERIMENT_CONTEXT, CONTEXT_WEIGHT

    parser = argparse.ArgumentParser(description="Evidence Agent — 三阶段证据映射")
    parser.add_argument("--output_dir", required=True,
                        help="结果根目录（含 enrich_agent/thememiner_agent/）")
    parser.add_argument("--term_table", default=None,
                        help="01_term_table.csv 路径（默认 <output_dir>/enrich_agent/01_term_table.csv）")
    parser.add_argument("--skip_planteome", action="store_true")
    parser.add_argument("--sim_threshold", type=float, default=None)
    parser.add_argument("--theme_text_mode", choices=["name", "anchors", "both"],
                        default=None, help="主题锚点文本来源（默认 anchors）")
    parser.add_argument("--theme_conf_mode", choices=["mean", "context"],
                        default=None, help="主题置信度算法（默认 mean）")
    parser.add_argument("--experiment_context", default=None,
                        help="实验背景描述；提供后可用 --theme_conf_mode context")
    parser.add_argument("--context_weight", type=float, default=None,
                        help=f"context 模式下语义相似度权重（默认 {CONTEXT_WEIGHT}）")
    parser.add_argument("--encoder", choices=["auto", "medcpt", "lexical"],
                        default="auto")
    parser.add_argument("--api_url", default=None,
                        help="LLM base URL（主题相关性评分；默认读 .env 的 GLM_BASE_URL/BASE_URL）")
    parser.add_argument("--api_key", default=None, help="LLM API key（默认读 .env）")
    parser.add_argument("--model", default=None,
                        help="LLM 模型名（默认 .env 的 GLM_MODEL_NAME/MODEL）")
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
        THEME_CONF_MODE = "context"     # 提供了背景就默认启用第二种算法

    output_base = args.output_dir
    term_table = args.term_table or os.path.join(
        output_base, "enrich_agent", "01_term_table.csv")

    log("🧬 Evidence Agent — 三阶段证据映射")
    log(f"   输出根目录:   {output_base}")
    log(f"   term_table:   {term_table}")
    log(f"   Stage2 阈值:  {THRESHOLD_ON} > {SIM_THRESHOLD}")
    log(f"   主题锚点文本: {THEME_TEXT_MODE}")
    log(f"   主题置信度:   {THEME_CONF_MODE}"
        + (f" (context_weight={CONTEXT_WEIGHT})" if THEME_CONF_MODE == "context" else ""))
    if EXPERIMENT_CONTEXT.strip():
        log(f"   实验背景:     {EXPERIMENT_CONTEXT[:80]}")

    ensure_planteome_annotations(output_base, skip=args.skip_planteome)

    log("\n📥 加载主题定义与 term 索引...")
    themes = load_json(os.path.join(output_base, "thememiner_agent", "Thememiner.json"))
    log(f"   Themes: {len(themes)}")
    term_index = load_term_gene_index(output_base)
    term_rows = load_term_table(term_table)
    annotations = load_annotations(output_base)
    log(f"   注释基因: {len(annotations)}")

    # ---- Stage1_core_term：不需要嵌入 ----
    s1c = run_stage1_core_term(output_base, term_rows, themes)
    mapped = set(m["gene_id"] for m in s1c["stage1_core_mappings"])

    # ---- 编码器 + 主题锚点（后两阶段与 context 相似度共用）----
    encoder = build_encoder(args.encoder)
    theme_embs = build_theme_embeddings(encoder, themes, term_index)

    s1u = run_stage1_unassigned(output_base, encoder, themes, term_rows, term_index,
                                annotations, mapped)
    mapped |= set(m["gene_id"] for m in s1u["stage1_mappings"])

    s2 = run_stage2_semantic(output_base, encoder, themes, theme_embs,
                             annotations, mapped)

    ctx_sims, llm_sims = {}, {}
    if THEME_CONF_MODE == "context":
        # LLM 凭证 (CLI > .env)，用于主题相关性评分
        llm_url = args.api_url or os.environ.get("GLM_BASE_URL") or os.environ.get("BASE_URL") or ""
        llm_key = args.api_key or os.environ.get("GLM_API_KEY") or os.environ.get("API_KEY") or ""
        llm_model = args.model or LLM_REL_MODEL or os.environ.get("GLM_MODEL_NAME") or os.environ.get("MODEL") or ""
        # 核心 term↔背景语义相似度 (min-max 归一化)，替代旧 cos(theme_name, context)
        ctx_sims, _core_raw = compute_theme_coreterm_similarity(
            encoder, themes, EXPERIMENT_CONTEXT, output_base)
        log(f"\n   核心 term-背景相似度: {len(ctx_sims)} 主题")
        llm_sims = compute_theme_llm_relevance(
            themes, EXPERIMENT_CONTEXT, output_base, llm_url, llm_key, llm_model)
        log(f"   LLM 相关性评分: {len(llm_sims)} 主题")

    try:
        build_final_mapping(output_base)
    except Exception as e:
        log(f"  ⚠️ 汇总映射文件生成失败: {e}")
    try:
        generate_theme_outputs_from_final_mapping(output_base, ctx_sims, llm_sims)
    except Exception as e:
        log(f"  ⚠️ Theme 输出文件生成失败: {e}")

    log("\n✅ Evidence Agent 完成。")
    return {"stage1_core": s1c, "stage1_unassigned": s1u, "stage2": s2}


if __name__ == "__main__":
    main()