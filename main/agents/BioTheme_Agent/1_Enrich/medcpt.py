"""Shared MedCPT text encoder for the Baseenricher agents.

Single source of truth for MedCPT encoding: mean-pool the last hidden state over
the attention mask, then L2-normalize. Used by both

  - ``enrich.py`` — term-term semantic similarity (``Enrich._encode_medcpt``),
  - ``rescue.py`` — the KEGG semantic gate (cosine over ``"{name}. {description}"``
    text embeddings).

``torch`` / ``transformers`` are imported lazily inside ``_load`` so the GO-only
code path stays importable without them. ``encode`` returns an L2-normalized
``torch.Tensor`` (the model's native output); KEGG callers that need ``numpy``
do ``.cpu().numpy()`` at the call site — the same contract ``run_kegg_rescue``
already uses for its ``encode_fn`` callback.

GO/KEGG *名称* 命中预计算缓存: ``encode`` 先按 ``sha256(clean_text(text))[:16]``
查 ``species/evidence_embedding_cache/{go_term_names,kegg_pathway_names}.npz``
(由 build_evidence_embeddings.py 生成), 命中直接用预计算向量、跳过 MedCPT;
未命中按原掩码均值编码。故 enrich/thememiner 在编码裸 GO/KEGG 名时复用缓存。
"""
from __future__ import annotations

import hashlib
import re
from pathlib import Path
from typing import Union


# ---- GO/KEGG 名称 MedCPT 预计算缓存 -----------------------------------------
_NAME_CACHE: Union[dict, None] = None


def _clean_text(t) -> str:
    """与 build_evidence_embeddings.py / Evidence Agent.clean_text 一致。"""
    if not t or t == "None":
        return ""
    t = re.sub(r"\s*\|\s*", ", ", str(t))
    return re.sub(r"\s+", " ", t).strip()


def _text_hash(t) -> str:
    return hashlib.sha256(_clean_text(t).encode("utf-8")).hexdigest()[:16]


def _load_name_cache() -> dict:
    """加载 go_term_names.npz + kegg_pathway_names.npz → {text_hash: np.float32[d]}。"""
    global _NAME_CACHE
    if _NAME_CACHE is not None:
        return _NAME_CACHE
    import numpy as np  # type: ignore

    cache: dict = {}
    cdir = Path(__file__).resolve().parents[2] / "species" / "evidence_embedding_cache"
    for fn in ("go_term_names.npz", "kegg_pathway_names.npz", "go_term_name_def.npz"):
        p = cdir / fn
        if not p.is_file():
            continue
        try:
            z = np.load(p, allow_pickle=False)
            for k, v in zip(z["keys"], z["vectors"]):
                cache[str(k)] = v
        except Exception:
            pass
    _NAME_CACHE = cache
    return cache


class MedCPTEncoder:
    """L2-normalized MedCPT embeddings for term / pathway text.

    Unifies the encoding previously duplicated in ``enrich.py`` and ``rescue.py``
    (mean-pool last hidden state over the attention mask, then L2 normalize).
    ``encode`` returns a ``torch.Tensor``; pass ``batch_size`` to control
    throughput. GO/KEGG 名称命中预计算缓存时跳过 MedCPT。
    """

    def __init__(self, model_path: Union[str, Path], device: str | None = None,
                 batch_size: int = 64):
        self.model_path = str(model_path)
        self.batch_size = max(1, int(batch_size))
        self.device = device
        self._loaded = None

    def _load(self):
        """Lazily import torch/transformers and load the model (cached)."""
        if self._loaded is not None:
            return self._loaded
        import torch  # type: ignore
        from transformers import AutoModel, AutoTokenizer  # type: ignore

        device = self.device or ("cuda" if torch.cuda.is_available() else "cpu")
        tokenizer = AutoTokenizer.from_pretrained(self.model_path)
        model = AutoModel.from_pretrained(self.model_path).to(device)
        model.eval()
        self._loaded = (torch, tokenizer, model, device)
        return self._loaded

    def encode(self, texts):
        """Return an ``(len(texts), d)`` L2-normalized ``torch.Tensor`` (float32).

        GO/KEGG 名称命中预计算缓存 (按 ``clean_text`` 哈希) 的直接用缓存向量、跳过
        MedCPT; 未命中的按原掩码均值 (attention-mask mean pool + L2 norm) 编码。
        Empty input yields an empty ``(0, 1)`` tensor (defensive).
        """
        import numpy as np  # type: ignore
        import torch  # type: ignore
        import torch.nn.functional as F  # type: ignore

        if not texts:
            return torch.zeros((0, 1), dtype=torch.float32)

        cache = _load_name_cache()
        n = len(texts)
        out: list = [None] * n
        miss_idx: list = []
        miss_txt: list = []
        for i, t in enumerate(texts):
            cv = cache.get(_text_hash(t))
            if cv is not None:
                out[i] = ("__cached__", np.asarray(cv, dtype=np.float32))
            else:
                miss_idx.append(i)
                miss_txt.append(t)

        if miss_txt:
            torch_t, tokenizer, model, device = self._load()
            for start in range(0, len(miss_txt), self.batch_size):
                batch = miss_txt[start:start + self.batch_size]
                inputs = tokenizer(
                    batch, padding=True, truncation=True, return_tensors="pt"
                ).to(device)
                with torch_t.no_grad():
                    hidden = model(**inputs).last_hidden_state
                    mask = inputs["attention_mask"].unsqueeze(-1).type_as(hidden)
                    embedded = (hidden * mask).sum(dim=1) / mask.sum(dim=1).clamp(min=1)
                batch_vecs = F.normalize(embedded, p=2, dim=1)
                for j, vec in enumerate(batch_vecs):
                    out[miss_idx[start + j]] = ("__live__", vec, device)
        else:
            device = self.device or ("cuda" if torch.cuda.is_available() else "cpu")

        # 组装 [N, d]: 缓存行 numpy→tensor(到 device); 现算行已在 device。
        rows = []
        for entry in out:
            if entry[0] == "__cached__":
                rows.append(torch.from_numpy(entry[1]).to(device))
            else:
                rows.append(entry[1])
        return torch.stack(rows, dim=0)
