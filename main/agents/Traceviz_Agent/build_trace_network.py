# -*- coding: utf-8 -*-
"""build_trace_network.py — Traceviz agent CLI.

用法（任意已装依赖的 Python 环境; 或项目根目录的 run_Traceviz_Agent.py）:
  python build_trace_network.py \
      --dataset out/new \
      [--top 20] [--no-llm] [--llm-genes 20] [--open] [--refresh-echarts] [--skip-checks]

--dataset 是数据集根目录: 新布局 (BioTheme_Agent//GenePrioritizer_Agent/ 各步骤
子目录, 如 out/new) 与旧布局 (扁平 *_agent 目录) 均可直接加载 (data_loading.resolve)。

排序感知同步 (2026-10, 与其他 3 个 agent 的更新对齐):
  - 基因排名统一用 RRA 排名 (GenePrioritizer_Agent/3_Gene_Rank/
    stage2_final_ranking.csv, 旧编号 5_Gene_Rank 回退): payload.rank 即 rra_rank,
    不再使用「各打分相加后排序」(final_score) 的名次。基因顺序/Top-N 亦按 RRA
    排名, 与 Mechanism_Agent 的 top-N 锚定集合一致; 无该文件时按 genes_order
    顺序垫底回退 (不再是 final_score 排序逻辑)。
  - Mechanism_Agent/03_final 可用时, 机制边 (gene<->gene) 并入溯源网络:
    证据边实线, rank_boost 引导边虚线浅灰 (零证据, 仅维持 top 基因中心性)。

输出 <dataset>/Traceviz_Agent/{trace_network.html, llm_cache.json, build_meta.json}
（--out-dir 可指向另一份结果目录，如用 test 数据重生成 out/bnapus/Traceviz_Agent）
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
    """方案 A 追加自检 ⑫–⑯（保持 [OK]/[WARN] 输出风格，不改变返回值语义）。"""
    audit = graph["audit"]

    # ⑫ 每个 node/edge 都有 prov 字段
    bad_n = [n["id"] for n in graph["nodes"] if not n.get("prov")]
    bad_e = [f'{e["source"]}->{e["target"]}' for e in graph["edges"] if not e.get("prov")]
    if bad_n or bad_e:
        lines.append(f"[WARN] ⑫ provenance 缺失：{len(bad_n)} 节点 / {len(bad_e)} 边，"
                     f"样例 {(bad_n + bad_e)[:3]}")
    else:
        lines.append(f"[OK]   ⑫ provenance 覆盖完整（{len(graph['nodes'])} 节点 / "
                     f"{len(graph['edges'])} 边）")

    # ⑬ gene_theme 支撑度分布
    s = audit["gene_theme_support"]
    ratio = s["unsupported"] / s["total"] if s["total"] else 0.0
    msg = (f"⑬ gene_theme 统计支撑：corroborated={s['corroborated']} "
           f"weak={s['weak']} unsupported={s['unsupported']} unknown={s['unknown']} "
           f"（无支撑率 {ratio:.1%}）")
    lines.append(("[WARN] " if ratio > prov.UNSUPPORTED_WARN_RATIO else "[OK]   ") + msg)
    if s["unknown"] > s["total"] * 0.1:
        lines.append("[WARN] ⑬b unknown 占比偏高，可能是 term 索引未覆盖主题条目，"
                     "先检查 go_stats_all 是否包含 Thememiner 全部 term_ids")

    # ⑭ 高置信无支撑边逐条列出
    fl = audit["flagged_edges"]
    if fl:
        lines.append(f"[WARN] ⑭ 高置信(≥{prov.FLAG_CONFIDENCE})但零富集命中的 "
                     f"gene→theme 断言 {len(fl)} 条：")
        for e in fl[:15]:
            lines.append(f"         {e['gene']:<14} → {e['theme']}  "
                         f"conf={e['confidence']:.2f}  checked={e['n_checked']} terms")
        if len(fl) > 15:
            lines.append(f"         ... 其余 {len(fl) - 15} 条见 build_meta.json")
    else:
        lines.append("[OK]   ⑭ 无高置信零支撑断言")

    # ⑮ 主题统计根基
    bad_themes = {t: a for t, a in audit["themes"].items() if a["flags"]}
    if bad_themes:
        lines.append(f"[WARN] ⑮ {len(bad_themes)} 个主题存在统计根基告警：")
        for t, a in list(bad_themes.items())[:10]:
            lines.append(f"         {t}: {','.join(a['flags'])} "
                         f"(rescued {a['rescued_ratio']:.0%}, sig {a['sig_ratio']:.0%})")
    else:
        lines.append("[OK]   ⑮ 全部主题统计根基正常")

    # ⑯ Top-N 基因的 LLM 依赖度
    d = audit["llm_dependency"]
    heavy = [g for g in d["top"] if g["dependency"] > prov.DEPENDENCY_WARN]
    lines.append(f"[OK]   ⑯ LLM 依赖度 mean={d['mean']:.2f} median={d['median']:.2f} "
                 f"p90={d['p90']:.2f}；>{prov.DEPENDENCY_WARN} 的基因 {len(heavy)} 个")


def verify_bundle(graph: dict, data: dict) -> bool:
    """构建期自检：打印 [OK]/[WARN]，返回是否全部通过。"""
    ok = True

    def check(cond, msg):
        nonlocal ok
        print(("[OK]   " if cond else "[WARN] ") + msg)
        if not cond:
            ok = False

    c = graph["meta"]["counts"]
    check(c["genes"] == data["counts"]["genes_ranked"], f"基因节点 {c['genes']} == ranking {data['counts']['genes_ranked']}")
    check(c["components"] == 2 * c["genes"],
          f"分量节点 {c['components']} == 2×{c['genes']}（展示层：每个基因只连 Score + PPI 两个点）")
    check(c["themes"] == len(data["themes"]), f"主题节点 {c['themes']} == Thememiner 主题数 {len(data['themes'])}")
    check(c["gene_theme_edges"] == data["counts"]["gene_theme_pairs"],
          f"gene_theme 边 {c['gene_theme_edges']} == final_mapping 对数 {data['counts']['gene_theme_pairs']}")

    # 每主题 GO 聚合计数必须等于 Thememiner.json term_ids（GO-only 权威，非 CSV 行数）
    # GO/KEGG 已合并为单个 gokegg 节点：payload.go / payload.kegg 各自查
    theme_terms = {t["theme_id"]: len(t["term_ids"]) for t in data["themes"]}
    gokegg_nodes = [n for n in graph["nodes"] if n["category"] == CAT_GOKEGG]
    for n in gokegg_nodes:
        tid = n["id"].split(":", 1)[1]
        check(n["payload"]["go"]["count"] == theme_terms.get(tid),
              f"{tid} GO 条目 {n['payload']['go']['count']} == Thememiner term_ids {theme_terms.get(tid)}")

    # GO term 行统计完整性（stats 来自 go_sig_merged 链，n_gene/rescued 来自 term_table）
    missing_stats = sum(1 for n in gokegg_nodes for t in n["payload"]["go"]["terms"]
                        if t["p_adjusted"] is None or t["n_gene"] is None or t["rescued"] is None)
    total_go = sum(n["payload"]["go"]["count"] for n in gokegg_nodes)
    check(missing_stats == 0, f"GO term 行统计完整 {total_go - missing_stats}/{total_go}")

    anchors = {n["id"].split(":", 1)[1]: sum(1 for t in n["payload"]["kegg"]["terms"] if t.get("anchor"))
               for n in gokegg_nodes}
    anchors_nz = {k: v for k, v in anchors.items() if v > 0}
    expected_anchors = {t["theme_id"]: len(t["kegg_pathways"]) for t in data["themes"] if t["kegg_pathways"]}
    check(anchors_nz == expected_anchors, f"KEGG 锚定 {anchors_nz} == Thememiner kegg_pathways {expected_anchors}")
    no_kegg = [n["id"].split(":", 1)[1] for n in gokegg_nodes if n["payload"]["kegg"]["count"] == 0]
    check(len(gokegg_nodes) == len(data["themes"]),
          f"gokegg 合并节点 {len(gokegg_nodes)} == 主题数 {len(data['themes'])}"
          + (f"（无 KEGG 条目的主题: {no_kegg}）" if no_kegg else ""))

    # 字符串浮点解析抽查
    g0 = next(n for n in graph["nodes"] if n["category"] == CAT_GENE)
    tcc = g0["payload"]["top_conf_theme_confidence"]
    check(isinstance(tcc, (int, float)) or tcc is None, f"top_conf_theme_confidence 已转数值（{tcc!r}）")

    # 每类节点 payload 必需字段
    required = {
        CAT_GENE: ["final_score", "profiler", "fusion_weights"],
        # Score 节点：公式 + 数据记录（terms/gene_relevance）+ 分析结果（analysis）
        CAT_SCORE: ["formulas", "terms", "gene_relevance", "analysis"],
        # PPI degree 节点：RRA 连接度 + 迷你 PPI 网络伙伴（degree 无 RRA 时可为 None，回退 score）
        CAT_PPI: ["gene_id", "partners", "degree_source"],
        CAT_THEME: ["weight", "member_genes", "rationale"],
        # GO/KEGG 合并节点：两份条目表（kegg 可为空表但键必须在）
        CAT_GOKEGG: ["go", "kegg"],
        # 卡片节点：悬浮窗运行时回查基因节点 payload 渲染，只需携带指位字段
        CAT_LIT: ["gene_id"], CAT_MECH: ["gene_id"],
    }
    bad = [n["id"] for n in graph["nodes"] if any(n["payload"].get(k) is None for k in required.get(n["category"], []))]
    check(not bad, "全部节点 payload 必需字段非空" + (f"，缺失: {bad[:5]}" if bad else ""))

    # 主题 id 应为显示形式 Txx（M->T 重命名生效）
    import re as _re
    stray_m = [n["id"] for n in graph["nodes"]
               if n["category"] in (CAT_THEME, CAT_GOKEGG) and _re.match(r"^(theme|gokegg):M\d+$", n["id"])]
    check(not stray_m, "主题 id 已全部 M->T 重命名" + (f"，残留: {stray_m[:5]}" if stray_m else ""))

    # ⑰ 新连线设计：文献/机制卡片节点与 card_link 边；top-N 基因互作边（机制边）上画布
    ra = graph["meta"].get("rank_aware") or {}
    if ra.get("mechanism_available"):
        check(c["mechanism_edges"] == ra.get("mechanism_network_edges", 0),
              f"机制互作边上画布 {c['mechanism_edges']} == 加载量 {ra.get('mechanism_network_edges', 0)}"
              "（两端均入 ranking；证据边实线 / rank_boost 虚线浅灰）")
        n_rb = sum(1 for e in graph["edges"]
                   if e["etype"] == "mechanism" and e.get("rb"))
        check(n_rb == ra.get("mechanism_rank_boost", 0),
              f"rank_boost 引导边 {n_rb} == 加载量 {ra.get('mechanism_rank_boost', 0)}（零证据，虚线浅灰）")
        print(f"[OK]   ⑰b 机制网络 {ra.get('mechanism_network_edges', 0)} 条上画布"
              f"（rank_boost {ra.get('mechanism_rank_boost', 0)}，"
              f"跳过未排名端点 {ra.get('mechanism_skipped_unranked', 0)}）")
    else:
        print("[OK]   ⑰ Mechanism_Agent 输出缺失——机制数据未加载（可选输入，跳过）")
    llm_cards = sum(1 for n in graph["nodes"]
                    if n["category"] == CAT_GENE and n["payload"].get("llm"))
    check(c.get("lit_cards") == llm_cards and c.get("mech_cards") == llm_cards,
          f"文献/机制卡片节点 {c.get('lit_cards')}/{c.get('mech_cards')} == 有 LLM 解释的基因 {llm_cards}")
    check(c.get("card_edges") == 3 * llm_cards,
          f"card_link 边 {c.get('card_edges')} == 3×{llm_cards}（机制→基因/机制→文献/文献→基因）")
    bad_cards = [n["id"] for n in graph["nodes"]
                 if n["category"] in (CAT_LIT, CAT_MECH)
                 and not any(e["etype"] == "card_link" and n["id"] in (e["source"], e["target"])
                             for e in graph["edges"])]
    check(not bad_cards, "卡片节点全部有 card_link 连线" + (f"，孤立: {bad_cards[:3]}" if bad_cards else ""))
    if ra.get("rra_available"):
        n_order = len(graph["genes_order"])
        check(n_order == data["counts"]["genes_ranked"],
              f"RRA 排序后 genes_order {n_order} == ranking 基因数 {data['counts']['genes_ranked']}")

    # 方案 A：审计自检 ⑫–⑯（只打印，不影响 ok 的既有 ①–⑪ 语义）
    lines: list[str] = []
    _verify_provenance(graph, data, lines)
    for ln in lines:
        print(ln)
    return ok


def _strip_lit_payloads(graph: dict) -> int:
    """渲染前整体剥掉基因节点的 payload.literature（返回剥离的基因节点数）。

    literature（papers + summary）只进 LLM 输入（Reported evidence 总结的
    依据）；悬浮窗展示的引用来自 llm.literature（保留）。整块剥离既控制自包含
    HTML 体积，也保证检索原文（可能含非拉丁文字）不进入页面（HTML 全英文）。
    """
    n = 0
    for node in graph["nodes"]:
        pl = node.get("payload") or {}
        if isinstance(pl.get("literature"), dict):
            del pl["literature"]
            n += 1
    return n


def main():
    ap = argparse.ArgumentParser(description="构建基因溯源可解释网络 HTML")
    ap.add_argument("--dataset", required=True,
                    help="数据集根目录 (新布局 BioTheme_Agent//GenePrioritizer_Agent/ 或旧 *_agent 布局)")
    ap.add_argument("--top", type=int, default=20, help="HTML 默认 Top-N（10/20/50/-1 全部）")
    ap.add_argument("--no-llm", action="store_true", help="跳过 LLM 解释阶段（不动缓存）")
    ap.add_argument("--llm-cache-only", action="store_true",
                    help="只回放已有 llm_cache，不发起任何 LLM 调用（复用原有解释数据）")
    ap.add_argument("--llm-genes", type=int, default=20, help="基因级 LLM 解释数量（按 RRA 排名）")
    ap.add_argument("--open", action="store_true", help="构建完成后用浏览器打开")
    ap.add_argument("--refresh-echarts", action="store_true", help="强制重新下载 echarts.min.js")
    ap.add_argument("--skip-checks", action="store_true", help="跳过 verify_bundle 自检")
    ap.add_argument("--mechanism-dir", default=None,
                    help="机制结果目录名（相对数据集根，默认 Mechanism_Agent；"
                         "可指向 mechanism_new 等另一份机制输出）")
    ap.add_argument("--out-dir", default=None,
                    help="输出目录（默认 <dataset>/Traceviz_Agent；"
                         "可指向另一份结果目录，如用 test 数据重生成 out/bnapus/Traceviz_Agent）")
    args = ap.parse_args()

    t0 = time.time()
    ds = Path(args.dataset)
    print(f"[traceviz] 数据集: {ds}")
    data = load_dataset(ds, mechanism_dir=args.mechanism_dir)
    mech_src = args.mechanism_dir or "Mechanism_Agent"
    print(f"[traceviz] 加载完成 (机制源: {mech_src}): {data['counts']}")

    graph = build_graph(data)
    print(f"[traceviz] 图构建: {graph['meta']['counts']}")
    ra = graph["meta"].get("rank_aware") or {}
    print(f"[traceviz] 排序感知: genes_order 按 {ra.get('genes_order_by', '?')}"
          f" (RRA 覆盖 {ra.get('rra_genes', 0)} 基因)"
          f" · 机制网络加载 {ra.get('mechanism_network_edges', 0)} 条"
          f" (rank_boost {ra.get('mechanism_rank_boost', 0)}, "
          f"跳过未排名端点 {ra.get('mechanism_skipped_unranked', 0)}；top-N 基因互作边上画布)")

    out_dir = Path(args.out_dir) if args.out_dir else ds / "Traceviz_Agent"
    out_dir.mkdir(parents=True, exist_ok=True)

    if not args.no_llm:
        stats = run_llm_stage(graph, out_dir / "llm_cache.json", llm_genes=args.llm_genes,
                              cache_only=args.llm_cache_only,
                              phenotype_terms=data.get("phenotype_terms"))
        tag = "缓存复用" if args.llm_cache_only else "新生成"
        print(f"[traceviz] LLM: {tag} {stats['new']} · 缓存命中 {stats['hits']} · 失败 {stats['failures']}"
              + (f" · 跳过(无缓存) {stats['misses']}" if args.llm_cache_only else ""))
    else:
        graph["meta"]["llm_genes"] = 0
        print("[traceviz] --no-llm：跳过 LLM 阶段")

    # 新连线设计：为带 LLM 解释的基因补挂文献/机制卡片节点与 card_link 边
    cards = attach_card_nodes(graph)
    print(f"[traceviz] 卡片节点: literature {cards['lit']} · mechanism {cards['mech']}"
          f" (card_link 边 {cards['edges']})")

    if not args.skip_checks:
        print("[traceviz] 自检:")
        verify_bundle(graph, data)

    echarts = ensure_echarts(refresh=args.refresh_echarts)
    # literature 原始块只进 LLM 输入，渲染前整块剥掉（控制体积 + HTML 全英文）
    n_lit = _strip_lit_payloads(graph)
    if n_lit:
        print(f"[traceviz] 渲染前剥离文献原始数据 {n_lit} 个基因节点（只进 LLM 输入，不进 HTML）")
    out_html = out_dir / "trace_network.html"
    render_html(graph, echarts, args.top, out_html)

    meta_out = {
        **graph["meta"],
        "default_top": args.top,
        "llm_used": not args.no_llm,
        "mechanism_dir": mech_src,
        # 方案 A：审计段——不开浏览器即可 diff；两次运行间 flagged 边集合变化可入 CI 断言
        "audit": {**graph["audit"], "schema_version": 1},
        "html_bytes": out_html.stat().st_size,
        "elapsed_sec": round(time.time() - t0, 1),
        "generated_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
    }
    (out_dir / "build_meta.json").write_text(
        json.dumps(meta_out, ensure_ascii=False, indent=2), encoding="utf-8")

    print(f"[traceviz] 输出: {out_html}  ({out_html.stat().st_size / 1e6:.2f} MB, 用时 {meta_out['elapsed_sec']}s)")
    if args.open:
        webbrowser.open(out_html.resolve().as_uri())


if __name__ == "__main__":
    main()
