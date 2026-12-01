#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Step 2 | 模块内去冗余，挑出核心 term（方案 2A：贪婪最大独立集）
==============================================================
输入：step1 的 results/01_term_table.csv + results/01_kappa_matrix.csv.gz
输出：
    results/02_core_terms.csv           每个模块保留的核心 term
    results/02_module_core_summary.csv  模块 -> 核心 term 一行式汇总
    results/02_redundancy_dropped.csv   被去掉的 term 及其代表（可追溯）

方法
----
按打分降序遍历模块内候选 term，逐个尝试加入核心集：
若与已入选的任一核心 term kappa > KAPPA_REDUNDANT 则跳过，否则收入。
这样可保证**核心集内两两 kappa 都低于阈值**——clusterProfiler::simplify()
的局部邻居判定做不到这一点（链式 A-B-C 会同时留下 A 和 C）。

三条关键规则
------------
1. 核心 term 原则上必须是 significant。rescued（不显著）term 在 step1 用来支撑
   模块结构，但不能代表模块去命名主题；否则会把统计上站不住的 term 写进结论。
   仅当某模块一个显著 term 都没有时，才降级启用 rescued term 并打上标记。
2. 打分用 -log10(padj) x log2(1+相对富集倍数) 的复合分数。只按 padj 排会一律
   偏向基因多的宽泛 term，只按富集倍数排又会偏向 3 个基因的小 term。
3. 阈值分两级：kappa>=0.30 才进同一模块（step1），kappa>0.50 才算"同一件事"
   （本步）。两级阈值不同是有意的——同模块不等于同义。
"""

import gzip
from pathlib import Path

import numpy as np
import pandas as pd

# ============================== CONFIG ==============================
# 与 step1/step3 一致：锚定到 Evidencemap/res/thememiner_agent（供 Evidence Agent 消费）
_RES = Path(__file__).resolve().parent.parent / "Evidencemap" / "res"
OUTDIR = _RES / "thememiner_agent"
TERM_TABLE   = OUTDIR / "01_term_table.csv"
KAPPA_MATRIX = OUTDIR / "01_kappa_matrix.csv.gz"

KAPPA_REDUNDANT = 0.50   # 模块内判定"同一件事"的 kappa 阈值
N_CORE_MAX      = 5      # 每模块核心 term 上限（4-6 为宜，太多会稀释主题）
CORE_MUST_BE_SIG = True  # 核心 term 必须显著；模块无显著 term 时自动降级
ENSURE_KEGG     = True   # 模块含显著 KEGG 但核心集没选中时，补一个非冗余的
SCORE_MODE      = "composite"   # composite | padj | fe
UNASSIGNED      = "M00_unassigned"
# ====================================================================


def compute_score(df):
    """
    复合打分。
    相对富集倍数 relFE ∝ n_gene / term_size（查询基因数与背景基因组大小对所有
    term 是同一个常数，比较排序时可以约掉），再除以中位数做无量纲化。
    """
    ratio = df["n_gene"] / df["term_size"]
    rel_fe = ratio / ratio.median()
    neglog = -np.log10(df["p_adjusted"].clip(lower=1e-300))
    if SCORE_MODE == "padj":
        score = neglog
    elif SCORE_MODE == "fe":
        score = rel_fe
    else:
        score = neglog * np.log2(1 + rel_fe)
    return score, rel_fe


def greedy_independent_set(sub, K, kappa_cut, n_max):
    """按 score 降序贪婪选取两两 kappa <= kappa_cut 的 term。"""
    keep, dropped = [], []
    for tid in sub.sort_values("score", ascending=False)["term_id"]:
        if not keep:
            keep.append(tid)
            continue
        sims = K.loc[tid, keep]
        if sims.max() > kappa_cut:
            rep = sims.idxmax()
            dropped.append({"term_id": tid, "represented_by": rep,
                            "kappa_with_rep": round(float(sims.max()), 4)})
        elif len(keep) < n_max:
            keep.append(tid)
        else:
            dropped.append({"term_id": tid, "represented_by": "",
                            "kappa_with_rep": np.nan})
    return keep, dropped


def run(outdir, kappa_redundant=None, n_core_max=None):
    """Pipeline entry point: read step1 outputs from ``outdir`` and write step2
    outputs there. Re-derives the OUTDIR-derived path constants, and optionally
    overrides the in-module redundancy threshold / core-term cap for this run."""
    global OUTDIR, TERM_TABLE, KAPPA_MATRIX, KAPPA_REDUNDANT, N_CORE_MAX
    OUTDIR = Path(outdir)
    TERM_TABLE = OUTDIR / "01_term_table.csv"
    KAPPA_MATRIX = OUTDIR / "01_kappa_matrix.csv.gz"
    if kappa_redundant is not None:
        KAPPA_REDUNDANT = kappa_redundant
    if n_core_max is not None:
        N_CORE_MAX = n_core_max
    main()


def main():
    df = pd.read_csv(TERM_TABLE)
    with gzip.open(KAPPA_MATRIX, "rt") as fh:
        K = pd.read_csv(fh, index_col=0)
    K.index = K.index.astype(str); K.columns = K.columns.astype(str)

    df["score"], df["rel_fold_enrichment"] = compute_score(df)

    core_rows, drop_rows, notes = [], [], []
    for module, g in df.groupby("module"):
        # 未参与聚类的 term 没有 kappa 值，不能进贪婪流程，直接记为非核心
        elig = g[g.get("clustering_eligible", True).astype(bool)]
        for r in g[~g["term_id"].isin(elig["term_id"])].itertuples():
            drop_rows.append({"module": module, "term_id": r.term_id,
                              "drop_reason": f"not_clustered({r.exclusion_reason})",
                              "represented_by": "", "kappa_with_rep": np.nan})

        # --- 候选池：优先只用显著 term ---
        cand = elig[elig["significant"]] if CORE_MUST_BE_SIG else elig
        degraded = False
        if len(cand) == 0:
            cand, degraded = elig, True    # 无显著 term，降级启用 rescued
        if len(cand) == 0:
            notes.append({"module": module, "degraded_to_rescued": False,
                          "kegg_rule_applied": False})
            continue

        keep, dropped = greedy_independent_set(cand, K, KAPPA_REDUNDANT, N_CORE_MAX)

        # --- 可选：保证 KEGG 证据不被丢掉 ---
        kegg_added = ""
        if ENSURE_KEGG:
            kegg = cand[(cand["source"] == "KEGG") & (~cand["term_id"].isin(keep))]
            if len(kegg) and not (cand[cand["term_id"].isin(keep)]["source"] == "KEGG").any():
                best = kegg.sort_values("score", ascending=False).iloc[0]
                if K.loc[best["term_id"], keep].max() <= KAPPA_REDUNDANT:
                    keep.append(best["term_id"])
                    kegg_added = best["term_id"]
                    dropped = [d for d in dropped if d["term_id"] != best["term_id"]]

        # 未进入候选池的 rescued term 一并记录为已丢弃
        for tid in elig.loc[~elig["term_id"].isin(cand["term_id"]), "term_id"]:
            sims = K.loc[tid, keep]
            drop_rows.append({"module": module, "term_id": tid,
                              "drop_reason": "not_significant",
                              "represented_by": sims.idxmax(),
                              "kappa_with_rep": round(float(sims.max()), 4)})
        for d in dropped:
            d.update({"module": module,
                      "drop_reason": "redundant" if d["represented_by"] else "over_n_core_max"})
            drop_rows.append(d)

        sel = elig[elig["term_id"].isin(keep)].copy()
        sel["core_rank"] = sel["score"].rank(ascending=False, method="first").astype(int)
        sel["core_via_kegg_rule"] = sel["term_id"] == kegg_added
        core_rows.append(sel)
        notes.append({"module": module, "degraded_to_rescued": degraded,
                      "kegg_rule_applied": bool(kegg_added)})

    core = pd.concat(core_rows).sort_values(
        ["module", "core_rank"], key=lambda s: s.replace(UNASSIGNED, "M99"))
    dropped_df = pd.DataFrame(drop_rows)
    notes = pd.DataFrame(notes)

    keep_cols = ["module", "core_rank", "term_id", "description", "source",
                 "term_size", "n_gene", "p_adjusted", "rel_fold_enrichment",
                 "score", "significant", "rescued", "core_via_kegg_rule", "genes"]
    core = core[[c for c in keep_cols if c in core.columns] +
                [c for c in core.columns if c not in keep_cols]]
    core[keep_cols].to_csv(OUTDIR / "02_core_terms.csv", index=False)
    dropped_df.to_csv(OUTDIR / "02_redundancy_dropped.csv", index=False)

    summ = []
    for m, g in core.groupby("module"):
        allg = df[df["module"] == m]
        gene_union = sorted({x for s in g["genes"] for x in str(s).split("/")})
        n = notes[notes["module"] == m].iloc[0]
        summ.append({
            "module": m,
            "n_term_total": len(allg),
            "n_core": len(g),
            "compression": f"{len(allg)}->{len(g)}",
            "core_sources": ",".join(f"{k}:{v}" for k, v in g["source"].value_counts().items()),
            "best_p_adjusted": g["p_adjusted"].min(),
            "n_core_gene": len(gene_union),
            "degraded_to_rescued": bool(n["degraded_to_rescued"]),
            "core_terms": " | ".join(g.sort_values("core_rank")["description"]),
        })
    summ = (pd.DataFrame(summ)
            .sort_values("module", key=lambda s: s.replace(UNASSIGNED, "M99")))
    summ.to_csv(OUTDIR / "02_module_core_summary.csv", index=False)

    print(f"[OK] {len(df)} term -> {len(core)} 个核心 term，跨 {core['module'].nunique()} 个模块")
    nc = dropped_df["drop_reason"].str.startswith("not_clustered").sum()
    print(f"     压缩率 {len(core) / len(df):.1%}；"
          f"冗余去除 {(dropped_df['drop_reason'] == 'redundant').sum()}，"
          f"不显著剔除 {(dropped_df['drop_reason'] == 'not_significant').sum()}，"
          f"超出上限 {(dropped_df['drop_reason'] == 'over_n_core_max').sum()}，"
          f"未聚类({nc}, 全在 M00)")
    if summ["degraded_to_rescued"].any():
        bad = summ.loc[summ["degraded_to_rescued"], "module"].tolist()
        print(f"     [!] 无显著 term、已降级用 rescued 的模块: {bad}")
    print()
    print(summ[["module", "compression", "n_core", "core_sources", "core_terms"]]
          .to_string(index=False, max_colwidth=95))


if __name__ == "__main__":
    main()
