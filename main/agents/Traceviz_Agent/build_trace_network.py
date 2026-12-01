# -*- coding: utf-8 -*-
"""build_trace_network.py — Traceviz agent CLI.

Usage (any Python env with the dependencies installed; or the project-root run_Traceviz_Agent.py):
  python build_trace_network.py \
      --dataset out/new \
      [--top 20] [--no-llm] [--llm-genes 20] [--open] [--refresh-echarts] [--skip-checks]

--dataset is the dataset root: both the new layout (BioTheme_Agent//GenePrioritizer_Agent/
step subdirectories, e.g. out/new) and the old layout (flat *_agent dirs) load directly
(data_loading.resolve).

Rank-aware sync (2026-10, aligned with the other 3 agents' updates):
  - Gene ranking uniformly uses the RRA rank (GenePrioritizer_Agent/3_Gene_Rank/
    stage2_final_ranking.csv, old numbering 5_Gene_Rank fallback): payload.rank is the
    rra_rank; the "sum scores then sort" (final_score) rank is no longer used. Gene
    order/Top-N also follow the RRA rank, matching Mechanism_Agent's top-N anchored set;
    without that file, genes fall to the genes_order tail as fallback (no longer the
    final_score sorting logic).
  - When Mechanism_Agent/03_final is available, mechanism edges (gene<->gene) are merged
    into the provenance network: evidence edges solid, rank_boost guidance edges dashed
    light gray (zero evidence, only keeps top genes central).

Outputs <dataset>/Traceviz_Agent/{trace_network.html, llm_cache.json, build_meta.json}
(--out-dir can point at another result directory, e.g. regenerate out/bnapus/Traceviz_Agent
from test data)
"""
from __future__ import annotations

import argparse
import json
import time
import webbrowser
from datetime import datetime, timezone
from pathlib import Path

from data_loading import load_dataset
from graph_builder import (CAT_GENE, CAT_GOKEGG, CAT_LIT, CAT_MECH, CAT_SCORE,
                           CAT_PPI, CAT_THEME, attach_card_nodes, build_graph)
from html_renderer import ensure_echarts, render_html
import provenance as prov
from llm_explain import run_llm_stage


def _verify_provenance(graph: dict, data: dict, lines: list[str]) -> None:
    """Plan A appended self-checks ⑫–⑯ (keeps the [OK]/[WARN] output style, does not change return-value semantics)."""
    audit = graph["audit"]

    # ⑫ every node/edge carries a prov field
    bad_n = [n["id"] for n in graph["nodes"] if not n.get("prov")]
    bad_e = [f'{e["source"]}->{e["target"]}' for e in graph["edges"] if not e.get("prov")]
    if bad_n or bad_e:
        lines.append(f"[WARN] ⑫ provenance missing: {len(bad_n)} nodes / {len(bad_e)} edges, "
                     f"sample {(bad_n + bad_e)[:3]}")
    else:
        lines.append(f"[OK]   ⑫ provenance fully covered ({len(graph['nodes'])} nodes / "
                     f"{len(graph['edges'])} edges)")

    # ⑬ gene_theme support distribution
    s = audit["gene_theme_support"]
    ratio = s["unsupported"] / s["total"] if s["total"] else 0.0
    msg = (f"⑬ gene_theme statistical support: corroborated={s['corroborated']} "
           f"weak={s['weak']} unsupported={s['unsupported']} unknown={s['unknown']} "
           f"(unsupported rate {ratio:.1%})")
    lines.append(("[WARN] " if ratio > prov.UNSUPPORTED_WARN_RATIO else "[OK]   ") + msg)
    if s["unknown"] > s["total"] * 0.1:
        lines.append("[WARN] ⑬b unknown share is high — the term index may not cover theme entries; "
                     "first check whether go_stats_all contains all Thememiner term_ids")

    # ⑭ list high-confidence unsupported edges one by one
    fl = audit["flagged_edges"]
    if fl:
        lines.append(f"[WARN] ⑭ gene→theme assertions with high confidence (≥{prov.FLAG_CONFIDENCE}) "
                     f"but zero enrichment hits: {len(fl)}:")
        for e in fl[:15]:
            lines.append(f"         {e['gene']:<14} → {e['theme']}  "
                         f"conf={e['confidence']:.2f}  checked={e['n_checked']} terms")
        if len(fl) > 15:
            lines.append(f"         ... remaining {len(fl) - 15} entries in build_meta.json")
    else:
        lines.append("[OK]   ⑭ no high-confidence zero-support assertions")

    # ⑮ theme statistical grounding
    bad_themes = {t: a for t, a in audit["themes"].items() if a["flags"]}
    if bad_themes:
        lines.append(f"[WARN] ⑮ {len(bad_themes)} themes carry statistical grounding warnings:")
        for t, a in list(bad_themes.items())[:10]:
            lines.append(f"         {t}: {','.join(a['flags'])} "
                         f"(rescued {a['rescued_ratio']:.0%}, sig {a['sig_ratio']:.0%})")
    else:
        lines.append("[OK]   ⑮ all themes' statistical grounding normal")

    # ⑯ LLM dependency of Top-N genes
    d = audit["llm_dependency"]
    heavy = [g for g in d["top"] if g["dependency"] > prov.DEPENDENCY_WARN]
    lines.append(f"[OK]   ⑯ LLM dependency mean={d['mean']:.2f} median={d['median']:.2f} "
                 f"p90={d['p90']:.2f}; genes >{prov.DEPENDENCY_WARN}: {len(heavy)}")


def verify_bundle(graph: dict, data: dict) -> bool:
    """Build-time self-checks: print [OK]/[WARN], return whether all passed."""
    ok = True

    def check(cond, msg):
        nonlocal ok
        print(("[OK]   " if cond else "[WARN] ") + msg)
        if not cond:
            ok = False

    c = graph["meta"]["counts"]
    check(c["genes"] == data["counts"]["genes_ranked"], f"gene nodes {c['genes']} == ranking {data['counts']['genes_ranked']}")
    check(c["components"] == 2 * c["genes"],
          f"component nodes {c['components']} == 2×{c['genes']} (display layer: each gene connects only Score + PPI)")
    check(c["themes"] == len(data["themes"]), f"theme nodes {c['themes']} == Thememiner themes {len(data['themes'])}")
    check(c["gene_theme_edges"] == data["counts"]["gene_theme_pairs"],
          f"gene_theme edges {c['gene_theme_edges']} == final_mapping pairs {data['counts']['gene_theme_pairs']}")

    # per-theme GO aggregate count must equal Thememiner.json term_ids (GO-only authority, not CSV row count)
    # GO/KEGG merged into a single gokegg node: check payload.go / payload.kegg respectively
    theme_terms = {t["theme_id"]: len(t["term_ids"]) for t in data["themes"]}
    gokegg_nodes = [n for n in graph["nodes"] if n["category"] == CAT_GOKEGG]
    for n in gokegg_nodes:
        tid = n["id"].split(":", 1)[1]
        check(n["payload"]["go"]["count"] == theme_terms.get(tid),
              f"{tid} GO terms {n['payload']['go']['count']} == Thememiner term_ids {theme_terms.get(tid)}")

    # GO term row stats completeness (stats from the go_sig_merged chain, n_gene/rescued from term_table)
    missing_stats = sum(1 for n in gokegg_nodes for t in n["payload"]["go"]["terms"]
                        if t["p_adjusted"] is None or t["n_gene"] is None or t["rescued"] is None)
    total_go = sum(n["payload"]["go"]["count"] for n in gokegg_nodes)
    check(missing_stats == 0, f"GO term row stats complete {total_go - missing_stats}/{total_go}")

    anchors = {n["id"].split(":", 1)[1]: sum(1 for t in n["payload"]["kegg"]["terms"] if t.get("anchor"))
               for n in gokegg_nodes}
    anchors_nz = {k: v for k, v in anchors.items() if v > 0}
    expected_anchors = {t["theme_id"]: len(t["kegg_pathways"]) for t in data["themes"] if t["kegg_pathways"]}
    check(anchors_nz == expected_anchors, f"KEGG anchors {anchors_nz} == Thememiner kegg_pathways {expected_anchors}")
    no_kegg = [n["id"].split(":", 1)[1] for n in gokegg_nodes if n["payload"]["kegg"]["count"] == 0]
    check(len(gokegg_nodes) == len(data["themes"]),
          f"gokegg merged nodes {len(gokegg_nodes)} == theme count {len(data['themes'])}"
          + (f" (themes without KEGG terms: {no_kegg})" if no_kegg else ""))

    # string-float parsing spot check
    g0 = next(n for n in graph["nodes"] if n["category"] == CAT_GENE)
    tcc = g0["payload"]["top_conf_theme_confidence"]
    check(isinstance(tcc, (int, float)) or tcc is None, f"top_conf_theme_confidence converted to number ({tcc!r})")

    # required payload fields per node category
    required = {
        CAT_GENE: ["final_score", "profiler", "fusion_weights"],
        # Score node: formulas + data records (terms/gene_relevance) + analysis result (analysis)
        CAT_SCORE: ["formulas", "terms", "gene_relevance", "analysis"],
        # PPI degree node: RRA connection degree + mini PPI network partners (degree may be None without RRA, falls back to score)
        CAT_PPI: ["gene_id", "partners", "degree_source"],
        CAT_THEME: ["weight", "member_genes", "rationale"],
        # merged GO/KEGG node: two term tables (kegg may be empty but the key must exist)
        CAT_GOKEGG: ["go", "kegg"],
        # card nodes: hover looks up the gene node payload at render time; only pointer fields needed
        CAT_LIT: ["gene_id"], CAT_MECH: ["gene_id"],
    }
    bad = [n["id"] for n in graph["nodes"] if any(n["payload"].get(k) is None for k in required.get(n["category"], []))]
    check(not bad, "all node payload required fields non-null" + (f", missing: {bad[:5]}" if bad else ""))

    # theme ids should be display form Txx (M->T rename applied)
    import re as _re
    stray_m = [n["id"] for n in graph["nodes"]
               if n["category"] in (CAT_THEME, CAT_GOKEGG) and _re.match(r"^(theme|gokegg):M\d+$", n["id"])]
    check(not stray_m, "all theme ids renamed M->T" + (f", stragglers: {stray_m[:5]}" if stray_m else ""))

    # ⑰ new edge design: literature/mechanism card nodes with card_link edges; top-N gene interaction edges (mechanism edges) on canvas
    ra = graph["meta"].get("rank_aware") or {}
    if ra.get("mechanism_available"):
        check(c["mechanism_edges"] == ra.get("mechanism_network_edges", 0),
              f"mechanism interaction edges on canvas {c['mechanism_edges']} == loaded {ra.get('mechanism_network_edges', 0)}"
              " (both endpoints in ranking; evidence edges solid / rank_boost dashed light gray)")
        n_rb = sum(1 for e in graph["edges"]
                   if e["etype"] == "mechanism" and e.get("rb"))
        check(n_rb == ra.get("mechanism_rank_boost", 0),
              f"rank_boost guidance edges {n_rb} == loaded {ra.get('mechanism_rank_boost', 0)} (zero evidence, dashed light gray)")
        print(f"[OK]   ⑰b mechanism network {ra.get('mechanism_network_edges', 0)} edges on canvas"
              f" (rank_boost {ra.get('mechanism_rank_boost', 0)}, "
              f"skipped unranked endpoints {ra.get('mechanism_skipped_unranked', 0)})")
    else:
        print("[OK]   ⑰ Mechanism_Agent output missing — mechanism data not loaded (optional input, skipped)")
    llm_cards = sum(1 for n in graph["nodes"]
                    if n["category"] == CAT_GENE and n["payload"].get("llm"))
    check(c.get("lit_cards") == llm_cards and c.get("mech_cards") == llm_cards,
          f"literature/mechanism card nodes {c.get('lit_cards')}/{c.get('mech_cards')} == genes with LLM explanation {llm_cards}")
    check(c.get("card_edges") == 3 * llm_cards,
          f"card_link edges {c.get('card_edges')} == 3×{llm_cards} (mechanism→gene / mechanism→literature / literature→gene)")
    bad_cards = [n["id"] for n in graph["nodes"]
                 if n["category"] in (CAT_LIT, CAT_MECH)
                 and not any(e["etype"] == "card_link" and n["id"] in (e["source"], e["target"])
                             for e in graph["edges"])]
    check(not bad_cards, "all card nodes have card_link edges" + (f", isolated: {bad_cards[:3]}" if bad_cards else ""))
    if ra.get("rra_available"):
        n_order = len(graph["genes_order"])
        check(n_order == data["counts"]["genes_ranked"],
              f"genes_order after RRA sort {n_order} == ranking gene count {data['counts']['genes_ranked']}")

    # Plan A: audit self-checks ⑫–⑯ (print-only; does not affect the existing ①–⑪ ok semantics)
    lines: list[str] = []
    _verify_provenance(graph, data, lines)
    for ln in lines:
        print(ln)
    return ok


def _strip_lit_payloads(graph: dict) -> int:
    """Strip gene nodes' payload.literature wholesale before rendering (returns the number of stripped gene nodes).

    literature (papers + summary) only feeds the LLM input (basis of the Reported
    evidence summary); the hover's citations come from llm.literature (kept). Stripping
    the block wholesale both controls the self-contained HTML size and ensures retrieved
    raw text (possibly with non-Latin characters) never enters the page (English-only HTML).
    """
    n = 0
    for node in graph["nodes"]:
        pl = node.get("payload") or {}
        if isinstance(pl.get("literature"), dict):
            del pl["literature"]
            n += 1
    return n


def main():
    ap = argparse.ArgumentParser(description="Build the gene provenance explainable-network HTML")
    ap.add_argument("--dataset", required=True,
                    help="dataset root directory (new layout BioTheme_Agent//GenePrioritizer_Agent/ or old *_agent layout)")
    ap.add_argument("--top", type=int, default=20, help="default HTML Top-N (10/20/50/-1 all)")
    ap.add_argument("--no-llm", action="store_true", help="skip the LLM explanation stage (cache untouched)")
    ap.add_argument("--llm-cache-only", action="store_true",
                    help="replay the existing llm_cache only, no LLM calls (reuse existing explanation data)")
    ap.add_argument("--llm-genes", type=int, default=20, help="number of gene-level LLM explanations (by RRA rank)")
    ap.add_argument("--open", action="store_true", help="open in a browser after the build")
    ap.add_argument("--refresh-echarts", action="store_true", help="force re-download of echarts.min.js")
    ap.add_argument("--skip-checks", action="store_true", help="skip the verify_bundle self-checks")
    ap.add_argument("--mechanism-dir", default=None,
                    help="mechanism result directory name (relative to dataset root, default Mechanism_Agent; "
                         "can point at another mechanism output such as mechanism_new)")
    ap.add_argument("--out-dir", default=None,
                    help="output directory (default <dataset>/Traceviz_Agent; "
                         "can point at another result directory, e.g. regenerate out/bnapus/Traceviz_Agent from test data)")
    args = ap.parse_args()

    t0 = time.time()
    ds = Path(args.dataset)
    print(f"[traceviz] dataset: {ds}")
    data = load_dataset(ds, mechanism_dir=args.mechanism_dir)
    mech_src = args.mechanism_dir or "Mechanism_Agent"
    print(f"[traceviz] loaded (mechanism source: {mech_src}): {data['counts']}")

    graph = build_graph(data)
    print(f"[traceviz] graph built: {graph['meta']['counts']}")
    ra = graph["meta"].get("rank_aware") or {}
    print(f"[traceviz] rank-aware: genes_order by {ra.get('genes_order_by', '?')}"
          f" (RRA covers {ra.get('rra_genes', 0)} genes)"
          f" · mechanism network loaded {ra.get('mechanism_network_edges', 0)} edges"
          f" (rank_boost {ra.get('mechanism_rank_boost', 0)}, "
          f"skipped unranked endpoints {ra.get('mechanism_skipped_unranked', 0)}; top-N gene interaction edges on canvas)")

    out_dir = Path(args.out_dir) if args.out_dir else ds / "Traceviz_Agent"
    out_dir.mkdir(parents=True, exist_ok=True)

    if not args.no_llm:
        stats = run_llm_stage(graph, out_dir / "llm_cache.json", llm_genes=args.llm_genes,
                              cache_only=args.llm_cache_only,
                              phenotype_terms=data.get("phenotype_terms"))
        tag = "cache replay" if args.llm_cache_only else "newly generated"
        print(f"[traceviz] LLM: {tag} {stats['new']} · cache hits {stats['hits']} · failures {stats['failures']}"
              + (f" · skipped (no cache) {stats['misses']}" if args.llm_cache_only else ""))
    else:
        graph["meta"]["llm_genes"] = 0
        print("[traceviz] --no-llm: LLM stage skipped")

    # new edge design: attach literature/mechanism card nodes and card_link edges for genes with LLM explanations
    cards = attach_card_nodes(graph)
    print(f"[traceviz] card nodes: literature {cards['lit']} · mechanism {cards['mech']}"
          f" (card_link edges {cards['edges']})")

    if not args.skip_checks:
        print("[traceviz] self-checks:")
        verify_bundle(graph, data)

    echarts = ensure_echarts(refresh=args.refresh_echarts)
    # the raw literature block only feeds the LLM input; strip it wholesale before rendering (size control + English-only HTML)
    n_lit = _strip_lit_payloads(graph)
    if n_lit:
        print(f"[traceviz] stripped raw literature data from {n_lit} gene nodes before rendering (LLM input only, not in HTML)")
    out_html = out_dir / "trace_network.html"
    render_html(graph, echarts, args.top, out_html)

    meta_out = {
        **graph["meta"],
        "default_top": args.top,
        "llm_used": not args.no_llm,
        "mechanism_dir": mech_src,
        # Plan A: audit section — diffable without opening a browser; flagged-edge set changes between runs can feed CI assertions
        "audit": {**graph["audit"], "schema_version": 1},
        "html_bytes": out_html.stat().st_size,
        "elapsed_sec": round(time.time() - t0, 1),
        "generated_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
    }
    (out_dir / "build_meta.json").write_text(
        json.dumps(meta_out, ensure_ascii=False, indent=2), encoding="utf-8")

    print(f"[traceviz] output: {out_html}  ({out_html.stat().st_size / 1e6:.2f} MB, elapsed {meta_out['elapsed_sec']}s)")
    if args.open:
        webbrowser.open(out_html.resolve().as_uri())


if __name__ == "__main__":
    main()
