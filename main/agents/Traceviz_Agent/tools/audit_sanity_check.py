# -*- coding: utf-8 -*-
"""Phase 0: verify whether ranking gene names can hit the genes lists of enrichment terms.

Usage: python tools/audit_sanity_check.py <dataset_root>

Interpretation rules (Plan A):
  norm match >= 90%  -> go straight to Phase 1
  70%-90%            -> alias-mapping problem; add an alias table in provenance.normalize_gene
  < 70%              -> do not continue: unsupported would only reflect ID-system mismatch,
                        not LLM quality
"""
from __future__ import annotations

import json
import re
import sys
from pathlib import Path

# relative locations of input files inside the dataset (matching data_loading._DIRS, current layout)
RANK_REL = "GenePrioritizer_Agent/2_Gene_evidence/gene_rank.json"
GO_DIR_REL = "BioTheme_Agent/2_Enrich"
GO_DIR_FALLBACKS = ("BioTheme_Agent/1_Enrich", "enrich_agent")
TERM_FILES = [
    "gokegg/go_nonsig_terms.json",
    "gokegg/go_highlighted_terms.json",
    "gokegg/go_sig_terms.json",
    "rescue_filter/go_sig_merged.json",
    "gokegg/kegg_sig_terms.json",
    "gokegg/kegg_nonsig_terms.json",
]

ISOFORM = re.compile(r"\.\d+$")


def norm(g):
    return ISOFORM.sub("", str(g).strip().upper())


def main(out_dir):
    out = Path(out_dir)
    rank = json.loads((out / RANK_REL).read_text(encoding="utf-8"))
    genes = [r["gene_id"] for r in rank["ranking"]]

    universe_raw, universe_norm = set(), set()
    go_dir = next((out / rel for rel in (GO_DIR_REL, *GO_DIR_FALLBACKS) if (out / rel).is_dir()), out / GO_DIR_REL)
    for f in TERM_FILES:
        p = go_dir / f
        if not p.exists():
            print(f"[skip] {f}")
            continue
        data = json.loads(p.read_text(encoding="utf-8"))
        items = data if isinstance(data, list) else data.get("terms", data.values())
        for t in items:
            if not isinstance(t, dict):
                continue
            for g in (t.get("genes") or []):
                universe_raw.add(str(g).strip())
                universe_norm.add(norm(g))

    hit_raw = sum(1 for g in genes if str(g).strip() in universe_raw)
    hit_norm = sum(1 for g in genes if norm(g) in universe_norm)
    n = len(genes)
    print(f"ranking genes: {n}")
    print(f"raw  match: {hit_raw}/{n} = {hit_raw/n:.1%}")
    print(f"norm match: {hit_norm}/{n} = {hit_norm/n:.1%}")
    print(f"term-universe size: raw={len(universe_raw)} norm={len(universe_norm)}")
    miss = [g for g in genes if norm(g) not in universe_norm][:20]
    print("miss samples:", miss)
    print("universe samples:", list(universe_raw)[:10])


if __name__ == "__main__":
    main(sys.argv[1])
