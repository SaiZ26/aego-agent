#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Step 1 | GO + KEGG term 的 kappa 聚类（方案 1A）
================================================
输入：gprofiler2 风格 JSON（含 significant 与 rescued 两类 term）
输出：
    results/01_term_table.csv        每个 term 的元信息 + module 归属
    results/01_module_summary.csv    module 级汇总
    results/01_kappa_matrix.csv.gz   kappa 相似度矩阵（step2 复用）
    results/01_not_clustered_terms.csv  未参与聚类、已归入 M00 的 term 及原因
    results/01_resolution_scan.csv   Louvain 分辨率稳定性扫描
    results/01_kappa_heatmap.png     按 module 排序的 kappa 热图

设计要点
--------
1. 显著与不显著（rescued）term 全部参与聚类。非显著 term 提供"桥接"，让本来
   分散的显著 term 连成模块；但它们在 step2 不能当核心 term。
2. kappa 只看基因重叠、不依赖 GO DAG，所以 GO 与 KEGG 能放进同一个矩阵直接
   聚类——这是选 kappa 而非语义相似度的核心理由。
3. 超宽泛 term（binding、cellular anatomical structure）与几乎所有 term 高重叠，
   会把整张图连成一坨，必须在算 kappa 之前剔除。
4. 定簇数用 Louvain 模块度优化，不用轮廓系数：在稀疏 kappa 图上 silhouette 随
   k 单调递增（实测 k=80 仍在涨），给不出拐点。Louvain 由图结构自行决定粒度，
   并用 RESOLUTION_SCAN 报告稳定性。
"""

import gzip
import json
import warnings
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import networkx as nx
import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")

# ============================== CONFIG ==============================
# 输入/输出锚定到 Evidencemap/res 工作区：读 enrich_agent/rescue_filter 的
# sig+rescued 富集 term，结果写到 Evidencemap/res/thememiner_agent，供 Evidence Agent.py 消费。
_RES = Path(__file__).resolve().parent.parent / "Evidencemap" / "res"
IN_FILES = {
    "GO":   _RES / "enrich_agent" / "rescue_filter" / "go_sig_merged.json",
    "KEGG": _RES / "enrich_agent" / "rescue_filter" / "kegg_sig_merged.json",
}
OUTDIR = _RES / "thememiner_agent"

MIN_INTERSECTION = 3      # term 命中基因数下限，<3 统计上不可靠
MAX_TERM_SIZE    = 2000   # term 背景大小上限，剔除 root 附近的超宽泛 term
KAPPA_EDGE       = 0.30   # 建边阈值（DAVID 0.35 / Metascape 0.30 惯例）
RESOLUTION       = 1.0    # Louvain 分辨率，越大簇越多
RESOLUTION_SCAN  = [0.6, 0.8, 1.0, 1.2, 1.5, 2.0]
MIN_MODULE_SIZE  = 3      # 小于此值的簇并入未分配池 M00
UNASSIGNED_LABEL = "M00_unassigned"
SEED             = 0

# --- 递归细分：只拆内部仍有显著子结构的模块 ---
SPLIT_REFINE       = True
MIN_SPLIT_SIZE     = 6     # 小于此规模的模块不再尝试拆分
Q_SPLIT_THRESHOLD  = 0.35  # 子图模块度超过此值才认为"内部仍有结构"
MAX_SPLIT_DEPTH    = 3     # 递归深度上限
# ====================================================================


def load_terms():
    """读入 JSON，展平 rescue 字段，统一成一张表。"""
    rows = []
    for tag, path in IN_FILES.items():
        for r in json.load(open(path)):
            rescue = r.get("rescue") or {}
            rows.append({
                "term_id":     r["native"],
                "description": r["description"],
                "source":      r["source"],           # BP / MF / CC / KEGG
                "category":    tag,
                "term_size":   r["term_size"],
                "n_gene":      r["intersection_size"],
                "p_value":     r["p_value"],
                "p_adjusted":  r["p_adjusted"],
                "significant": bool(r.get("significant", False)),
                "rescued":     bool(r.get("rescued", False)),
                "rescue_anchor": rescue.get("anchor_native", ""),
                "rescue_kappa":  rescue.get("kappa", np.nan),
                "genes":       sorted(set(r["genes"])),
            })
    df = pd.DataFrame(rows)
    # 确定性平局裁决: p 值打平的 term 按 term_id 排序。上游 enrich 的行序受
    # set/dict 迭代顺序 (PYTHONHASHSEED) 影响, 不稳定排序会把这种任意顺序带进
    # kappa 矩阵列序; Louvain(seed 固定) 对节点顺序敏感 → 模块划分不可复现。
    df = (df.sort_values(["p_adjusted", "term_id"], kind="mergesort")
            .drop_duplicates("term_id", keep="first"))
    return df.reset_index(drop=True)


def qc_filter(df):
    """
    标注哪些 term 参与聚类。

    过宽泛（term_size 过大）与过小（n_gene 过少）的 term 不参与 kappa 聚类：
    前者与几乎所有 term 高重叠、会把整张图连成一坨，后者 kappa 极不稳定。
    但它们是真实的富集结果，**不丢弃**——聚类结束后统一归入 M00_unassigned，
    只是不参与模块划分与主题命名。

    返回 (参与聚类的, 不参与聚类的)。
    """
    reason = pd.Series("", index=df.index)
    reason[df["n_gene"] < MIN_INTERSECTION] = f"n_gene<{MIN_INTERSECTION}"
    big = df["term_size"] > MAX_TERM_SIZE
    reason[big & (reason == "")] = f"term_size>{MAX_TERM_SIZE}"
    keep = reason == ""
    return (df[keep].reset_index(drop=True),
            df[~keep].reset_index(drop=True).assign(exclusion_reason=reason[~keep].values))


def kappa_matrix(gene_lists):
    """
    Cohen's kappa 相似度矩阵（全向量化）。

    背景 N 取所有保留 term 的基因并集，即"研究基因池"，与 DAVID 用用户基因
    列表长度作背景的做法一致。

        a = |Gi n Gj|,  b = |Gi| - a,  c = |Gj| - a,  d = N - a - b - c
        Po    = (a + d) / N
        Pe    = [(a+b)(a+c) + (c+d)(b+d)] / N^2
        kappa = (Po - Pe) / (1 - Pe)
    """
    universe = sorted({g for gs in gene_lists for g in gs})
    idx = {g: i for i, g in enumerate(universe)}
    N = len(universe)

    M = np.zeros((len(gene_lists), N), dtype=np.int8)
    for i, gs in enumerate(gene_lists):
        M[i, [idx[g] for g in gs]] = 1

    a = (M.astype(np.int32) @ M.T.astype(np.int32)).astype(np.float64)
    size = np.diag(a).copy()
    b = size[:, None] - a
    c = size[None, :] - a
    d = N - a - b - c

    Po = (a + d) / N
    Pe = ((a + b) * (a + c) + (c + d) * (b + d)) / (N ** 2)
    with np.errstate(divide="ignore", invalid="ignore"):
        K = (Po - Pe) / (1 - Pe)
    K[~np.isfinite(K)] = 0.0          # Pe==1 的退化情形
    np.fill_diagonal(K, 1.0)
    return (K + K.T) / 2              # 消除浮点不对称


def refine(nodes, G, Ksub, depth, log, root):
    """
    递归细分：对一个社区重跑 Louvain，若子图模块度 Q_sub 仍高，说明内部是几股
    独立信号被并在一起，接受拆分并继续递归。

    为什么不用全局提高 resolution：Louvain 用同一个分辨率对待所有社区，对密度
    不同的模块并不公平。实测提高分辨率会先把已经紧实的模块（kappa≈0.9）切碎，
    而大而稀疏的模块仍然拆不开。Q_sub 是针对每个模块自身的局部判据，能只动
    该动的那几个。

    小于 MIN_MODULE_SIZE 的碎片不丢弃，按平均 kappa 归入最近的子簇。
    """
    n = len(nodes)
    H = G.subgraph(nodes)
    if n < MIN_SPLIT_SIZE or depth >= MAX_SPLIT_DEPTH or H.number_of_edges() == 0:
        return [nodes]

    cs = nx.community.louvain_communities(H, weight="weight",
                                          resolution=RESOLUTION, seed=SEED)
    Q = nx.community.modularity(H, cs, weight="weight", resolution=RESOLUTION)
    big = [set(c) for c in cs if len(c) >= MIN_MODULE_SIZE]
    accept = (Q >= Q_SPLIT_THRESHOLD) and (len(big) >= 2)
    log.append({"root_cluster": root, "depth": depth, "n_term": n,
                "Q_sub": round(float(Q), 4), "n_subcluster_ge3": len(big),
                "accepted": accept})
    if not accept:
        return [nodes]

    for f in set(nodes) - set().union(*big):          # 碎片就近归并
        big[int(np.argmax([Ksub[f, list(b)].mean() for b in big]))].add(f)

    out = []
    for b in big:
        out += refine(sorted(b), G, Ksub, depth + 1, log, root)
    return out


def run(outdir, go_path=None, kegg_path=None, resolution=None, kappa_edge=None,
        q_split_threshold=None, min_intersection=None, max_term_size=None):
    """Pipeline entry point: override the default Evidencemap/res workspace with
    ``outdir`` and read the GO/KEGG sig-merged JSON from the given paths.
    Any of the clustering knobs (Louvain resolution, kappa edge threshold,
    recursive-split Q threshold, term-size/n_gene gates) that are not None
    override the module defaults for this run. ``main()`` (no-arg) is untouched
    and still usable for standalone runs."""
    global OUTDIR, IN_FILES
    global RESOLUTION, KAPPA_EDGE, Q_SPLIT_THRESHOLD, MIN_INTERSECTION, MAX_TERM_SIZE
    OUTDIR = Path(outdir)
    files = {}
    if go_path and Path(go_path).is_file():
        files["GO"] = Path(go_path)
    if kegg_path and Path(kegg_path).is_file():
        files["KEGG"] = Path(kegg_path)
    if files:
        IN_FILES = files
    if resolution is not None:
        RESOLUTION = resolution
    if kappa_edge is not None:
        KAPPA_EDGE = kappa_edge
    if q_split_threshold is not None:
        Q_SPLIT_THRESHOLD = q_split_threshold
    if min_intersection is not None:
        MIN_INTERSECTION = min_intersection
    if max_term_size is not None:
        MAX_TERM_SIZE = max_term_size
    main()


def main():
    OUTDIR.mkdir(parents=True, exist_ok=True)

    # ---------- 1. 读入 + 标注 ----------
    raw = load_terms()
    df, excluded = qc_filter(raw)
    # 防御: 参与聚类的 term 太少 (<2) 无法建 kappa 矩阵 -> 写 _NO_THEMES, 跳过 thememiner 及后续阶段
    # (基因集太小 / 无显著 term; run_pipeline 与 rerun_stages 检测 _NO_THEMES 跳过 evidence 及之后)
    if len(df) < 2:
        (OUTDIR / "_NO_THEMES").write_text(
            f"kappa 聚类跳过: 仅 {len(df)} 个 term 参与聚类 (<2), 无法构建 kappa 矩阵; "
            f"基因集太小或无显著 term。\n", encoding="utf-8")
        print(f"[skip] 仅 {len(df)} 个 term 参与聚类 (<2), 无法 kappa 聚类 -> "
              f"_NO_THEMES 已写, 跳过 thememiner 后续 + evidence/geneprioritizer/mechanism")
        return
    print(f"[1] 读入 {len(raw)} term -> {len(df)} 个参与聚类，"
          f"{len(excluded)} 个不参与（稍后归入 M00）")
    print(f"    参与聚类的: 显著 {df['significant'].sum()} / rescued {df['rescued'].sum()}")
    print("    不参与的原因: " + ", ".join(
        f"{k} {v}个" for k, v in excluded["exclusion_reason"].value_counts().items()))

    # ---------- 2. kappa ----------
    K = kappa_matrix(df["genes"].tolist())
    off = K[np.triu_indices_from(K, k=1)]
    print(f"[2] kappa 矩阵 {K.shape}；kappa>={KAPPA_EDGE} 的 term 对占 "
          f"{np.mean(off >= KAPPA_EDGE):.2%}")

    # ---------- 3. 建图（孤立点进 M00） ----------
    Koff = K.copy()
    np.fill_diagonal(Koff, -np.inf)
    conn = Koff.max(axis=1) >= KAPPA_EDGE
    # 防御: 参与聚类的 term >=2 但两两 kappa 均低于建边阈值 -> 全部孤立,
    # 建图后 0 节点会让 louvain 返回空社区 (sz[0] IndexError)。与 <2 term
    # 同等对待: 写 _NO_THEMES 跳过 thememiner 及后续阶段。
    if not conn.any():
        (OUTDIR / "_NO_THEMES").write_text(
            f"kappa 聚类跳过: {len(df)} 个 term 两两 kappa 均低于 "
            f"{KAPPA_EDGE}, 无可建边的模块。\n", encoding="utf-8")
        print(f"[skip] {len(df)} 个 term 全部孤立 (kappa 建边阈值 {KAPPA_EDGE}) "
              f"-> _NO_THEMES 已写, 跳过 thememiner 后续 + evidence/geneprioritizer/mechanism")
        return
    Ksub = K[np.ix_(conn, conn)]
    A = np.where(Ksub >= KAPPA_EDGE, Ksub, 0.0)
    np.fill_diagonal(A, 0.0)
    G = nx.from_numpy_array(A)
    print(f"[3] 图: {G.number_of_nodes()} 节点 / {G.number_of_edges()} 边；"
          f"孤立 term {(~conn).sum()} 进入 M00")

    # ---------- 4. Louvain + 分辨率稳定性 ----------
    scan = []
    for res in RESOLUTION_SCAN:
        cs = nx.community.louvain_communities(G, weight="weight",
                                              resolution=res, seed=SEED)
        sz = sorted((len(c) for c in cs), reverse=True)
        scan.append({"resolution": res, "n_cluster": len(sz),
                     "n_cluster_ge3": sum(s >= MIN_MODULE_SIZE for s in sz),
                     "n_term_covered": sum(s for s in sz if s >= MIN_MODULE_SIZE),
                     "max_size": sz[0],
                     "modularity": nx.community.modularity(
                         G, cs, weight="weight", resolution=res)})
    pd.DataFrame(scan).to_csv(OUTDIR / "01_resolution_scan.csv", index=False)

    comms = nx.community.louvain_communities(G, weight="weight",
                                             resolution=RESOLUTION, seed=SEED)
    Q = nx.community.modularity(G, comms, weight="weight", resolution=RESOLUTION)
    print(f"[4] Louvain res={RESOLUTION}: {len(comms)} 簇, 模块度 Q={Q:.3f}")
    print("    分辨率稳定性 " + " | ".join(
        f"res{r['resolution']}:{r['n_cluster_ge3']}簇" for r in scan))

    # ---------- 4b. 递归细分 ----------
    split_log = []
    if SPLIT_REFINE:
        final_comms = []
        for ri, c in enumerate(sorted(comms, key=len, reverse=True), start=1):
            final_comms += refine(sorted(c), G, Ksub, 0, split_log, f"L0_{ri}")
        n_split = sum(1 for r in split_log if r["accepted"])
        print(f"[4b] 递归细分: {len(comms)} -> {len(final_comms)} 簇"
              f"（接受 {n_split} 次拆分，Q_sub 阈值 {Q_SPLIT_THRESHOLD}）")
        for r in split_log:
            if r["accepted"]:
                print(f"     拆分 {r['root_cluster']} depth{r['depth']} "
                      f"n={r['n_term']} Q_sub={r['Q_sub']} -> {r['n_subcluster_ge3']} 子簇")
        comms = final_comms
        pd.DataFrame(split_log).to_csv(OUTDIR / "01_split_log.csv", index=False)

    lab = np.zeros(len(df), dtype=int)
    pos = np.where(conn)[0]
    for ci, c in enumerate(comms, start=1):
        lab[pos[list(c)]] = ci
    df["raw_cluster"] = lab

    sizes = df["raw_cluster"].value_counts()
    small = sizes[(sizes.index != 0) & (sizes < MIN_MODULE_SIZE)].index
    df.loc[df["raw_cluster"].isin(small), "raw_cluster"] = 0
    print(f"[5] {len(small)} 个 size<{MIN_MODULE_SIZE} 的小簇并入 M00")

    # ---------- 5. 按最显著 p 值排序命名 ----------
    order = (df[df["raw_cluster"] != 0].groupby("raw_cluster")["p_adjusted"]
             .min().sort_values().index.tolist())
    # 防御: kappa 聚类后无有效 module (所有 term 并入 M00) -> 写 _NO_THEMES, 跳过后续
    # (term 间 kappa 全 < 建边阈值, 聚不出连通社区; run_pipeline 检测 _NO_THEMES 跳过 evidence 及之后)
    if not order:
        (OUTDIR / "_NO_THEMES").write_text(
            "kappa 聚类跳过: 聚类后无有效 module (term 间 kappa 全 < 阈值, 全并入 M00); "
            "基因集 term 过泛/无显著聚类。\n", encoding="utf-8")
        print("[skip] kappa 聚类无有效 module (全并入 M00) -> "
              "_NO_THEMES 已写, 跳过 thememiner 后续 + evidence/geneprioritizer/mechanism")
        return
    mapping = {c: f"M{i + 1:02d}" for i, c in enumerate(order)}
    mapping[0] = UNASSIGNED_LABEL
    df["module"] = df["raw_cluster"].map(mapping)

    # ---------- 6. 把不参与聚类的 term 并入 M00 ----------
    df["clustering_eligible"] = True
    df["exclusion_reason"] = ""
    excluded["module"] = "M00_unassigned"
    excluded["clustering_eligible"] = False
    full = pd.concat([df, excluded], ignore_index=True)
    print(f"[6] {len(excluded)} 个未聚类 term 并入 M00 -> "
          f"M00 共 {(full['module'] == 'M00_unassigned').sum()} 个 term "
          f"（其中显著 {full[full['module'] == 'M00_unassigned']['significant'].sum()} 个）")

    # ---------- 7. 输出 ----------
    with gzip.open(OUTDIR / "01_kappa_matrix.csv.gz", "wt") as fh:
        pd.DataFrame(K, index=df["term_id"], columns=df["term_id"]).to_csv(
            fh, float_format="%.4f")

    out = full.copy()
    out["genes"] = out["genes"].apply("/".join)
    cols = ["module", "term_id", "description", "source", "category", "term_size",
            "n_gene", "p_value", "p_adjusted", "significant", "rescued",
            "clustering_eligible", "exclusion_reason",
            "rescue_anchor", "rescue_kappa", "genes"]
    out[cols].sort_values(["module", "clustering_eligible", "p_adjusted"],
                          ascending=[True, False, True]).to_csv(
        OUTDIR / "01_term_table.csv", index=False)

    excl_out = excluded.copy()
    excl_out["genes"] = excl_out["genes"].apply("/".join)
    excl_out[["term_id", "description", "source", "term_size", "n_gene",
              "p_adjusted", "significant", "exclusion_reason"]].sort_values(
        ["exclusion_reason", "term_size"], ascending=[True, False]).to_csv(
        OUTDIR / "01_not_clustered_terms.csv", index=False)

    rows = []
    kpos = {t: i for i, t in enumerate(df["term_id"])}
    for m, g in full.groupby("module"):
        elig = g[g["clustering_eligible"]]
        ii = [kpos[t] for t in elig["term_id"]]
        sub = K[np.ix_(ii, ii)]
        intra = sub[np.triu_indices_from(sub, k=1)]
        rows.append({
            "module": m, "n_term": len(g),
            "n_clustered": len(elig),
            "n_not_clustered": int((~g["clustering_eligible"]).sum()),
            "n_significant": int(g["significant"].sum()),
            "n_rescued": int(g["rescued"].sum()),
            "sources": ",".join(f"{k}:{v}" for k, v in g["source"].value_counts().items()),
            "has_kegg": bool((g["source"] == "KEGG").any()),
            "best_p_adjusted": g["p_adjusted"].min(),
            "n_gene_union": len({x for gs in g["genes"] for x in gs}),
            "mean_intra_kappa": float(np.mean(intra)) if len(intra) else np.nan,
            "top_term": g.sort_values("p_adjusted")["description"].iloc[0],
        })
    summ = (pd.DataFrame(rows)
            .sort_values("module", key=lambda s: s.replace(UNASSIGNED_LABEL, "M99")))
    summ.to_csv(OUTDIR / "01_module_summary.csv", index=False)

    # ---------- 8. 热图（只画参与聚类的 272 个） ----------
    ordv = df.sort_values(["module", "p_adjusted"]).index.values
    fig, ax = plt.subplots(figsize=(9.5, 8.5))
    im = ax.imshow(K[np.ix_(ordv, ordv)], cmap="YlGnBu", vmin=0, vmax=1,
                   interpolation="nearest")
    mods = df.loc[ordv, "module"].values
    bounds = np.where(mods[:-1] != mods[1:])[0] + 0.5
    for b in bounds:
        ax.axhline(b, color="crimson", lw=0.5)
        ax.axvline(b, color="crimson", lw=0.5)
    edges = np.concatenate([[0], bounds, [len(ordv)]])
    ax.set_xticks([])
    ax.set_yticks([(edges[i] + edges[i + 1]) / 2 for i in range(len(edges) - 1)])
    ax.set_yticklabels(pd.unique(mods), fontsize=7)
    ax.set_title(f"kappa similarity | {len(df)} GO+KEGG terms | "
                 f"{summ['module'].nunique() - 1} modules | Q={Q:.3f}", fontsize=10)
    fig.colorbar(im, ax=ax, shrink=0.7, label="kappa")
    fig.tight_layout()
    fig.savefig(OUTDIR / "01_kappa_heatmap.png", dpi=180)

    n_mod = summ["module"].nunique() - 1
    m00 = full["module"] == UNASSIGNED_LABEL
    print(f"\n[OK] {n_mod} 个模块 + M00({m00.sum()} term = "
          f"{(m00 & full['clustering_eligible']).sum()} 孤立 + "
          f"{(m00 & ~full['clustering_eligible']).sum()} 未聚类)")
    print(summ.drop(columns=["n_rescued", "has_kegg"]).to_string(index=False, max_colwidth=38))


if __name__ == "__main__":
    main()
