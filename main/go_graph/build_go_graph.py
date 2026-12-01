#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
从 go-basic.obo 构建 GO 知识图谱，并提供：

1. 全局 GO 图谱绘制（论文用 PNG/PDF）。
2. 按 GO ID 查询邻接关系（文本）。
3. 按 GO ID 绘制局部网络图（彩色关系边）。

依赖：
    - networkx
    - matplotlib

使用示例：
    # 仅构建图并缓存到本地 pickle（可选）
    python build_go_graph.py --build

    # 构建 + 生成三大类全局图（BP/CC/MF）
    python build_go_graph.py --build-global

    # 查询某个 GO term 的所有相邻通路及关系类型
    python build_go_graph.py --query GO:0008150

    # 查询并绘制局部网络图
    python build_go_graph.py --query GO:0008150 --draw-local
"""

import argparse
import os
import pickle
from typing import Dict, List, Tuple, Optional

import matplotlib.pyplot as plt
import networkx as nx

HERE = os.path.dirname(os.path.abspath(__file__))
DEFAULT_OBO = os.path.join(HERE, "go-basic.obo")
PICKLE_PATH = os.path.join(HERE, "go_graph.pkl")


def parse_obo(obo_path: str) -> nx.DiGraph:
    """
    解析 go-basic.obo，返回一个有向图 DiGraph。

    约定：
        - 节点：GO term（id），属性包含：
            * id: GO:xxxxxxx
            * name: term 名称
            * namespace: biological_process / cellular_component / molecular_function
        - 边方向：child -> parent（子 term 指向更上层 / 更一般的 term）
        - 边属性：
            * rel_type: 关系类型，例如 "is_a", "part_of", "regulates" 等
    """
    G = nx.DiGraph()

    current_term: Dict[str, object] = {}
    relationships: List[Tuple[str, str, str]] = []  # (child, parent, rel_type)

    def flush_term():
        nonlocal current_term
        if not current_term:
            return
        go_id = current_term.get("id")
        if not go_id:
            current_term = {}
            return
        name = current_term.get("name", "")
        namespace = current_term.get("namespace", "")
        G.add_node(go_id, id=go_id, name=name, namespace=namespace)
        # 添加 is_a / relationship 关系
        for rel_type, targets in current_term.get("rels", []):
            for target_id in targets:
                # 先在图中保证父节点存在（至少有 id）
                if not G.has_node(target_id):
                    G.add_node(target_id, id=target_id)
                # child -> parent
                G.add_edge(go_id, target_id, rel_type=rel_type)
        current_term = {}

    with open(obo_path, "r", encoding="utf-8") as f:
        in_term = False
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line == "[Term]":
                # 进入新的 term block
                flush_term()
                in_term = True
                current_term = {"rels": []}
                continue
            if line.startswith("[") and line.endswith("]") and line != "[Term]":
                # 其他 block（如 [Typedef]），忽略当前 term
                flush_term()
                in_term = False
                continue
            if not in_term:
                continue

            if line.startswith("id:"):
                current_term["id"] = line.split("id:", 1)[1].strip()
            elif line.startswith("name:"):
                current_term["name"] = line.split("name:", 1)[1].strip()
            elif line.startswith("namespace:"):
                current_term["namespace"] = line.split("namespace:", 1)[1].strip()
            elif line.startswith("is_a:"):
                # is_a: GO:0009987 ! cellular process
                rest = line.split("is_a:", 1)[1].strip()
                target_id = rest.split()[0]
                current_term.setdefault("rels", []).append(("is_a", [target_id]))
            elif line.startswith("relationship:"):
                # relationship: part_of GO:0008150 ! biological_process
                rest = line.split("relationship:", 1)[1].strip()
                parts = rest.split()
                if len(parts) >= 2:
                    rel_type = parts[0]
                    target_id = parts[1]
                    current_term.setdefault("rels", []).append((rel_type, [target_id]))

        # 最后一个 term
        flush_term()

    return G


def build_go_graph(obo_path: str = DEFAULT_OBO, use_cache: bool = True) -> nx.DiGraph:
    """构建（或从缓存加载）GO 图。"""
    if use_cache and os.path.exists(PICKLE_PATH):
        with open(PICKLE_PATH, "rb") as f:
            return pickle.load(f)
    G = parse_obo(obo_path)
    if use_cache:
        with open(PICKLE_PATH, "wb") as f:
            pickle.dump(G, f, protocol=pickle.HIGHEST_PROTOCOL)
    return G


def select_topk_per_namespace(G: nx.DiGraph, k: int = 1000) -> Dict[str, List[str]]:
    """
    为全局网络图选择每个 namespace 的前 k 个代表性节点。

    简化策略（兼顾速度与可读性）：
        - 按 namespace 划分为 BP/CC/MF 三类。
        - 对每一类，按节点度数（无向度）从高到低排序，取前 k 个。
    这样可以避免节点过多导致绘图卡死，同时尽量保留“枢纽”节点。
    """
    result: Dict[str, List[str]] = {}
    for ns in ["biological_process", "cellular_component", "molecular_function"]:
        nodes_ns = [n for n, d in G.nodes(data=True) if d.get("namespace") == ns]
        if not nodes_ns:
            result[ns] = []
            continue
        # 使用无向度衡量重要性
        undirected = G.to_undirected()
        degrees = {n: undirected.degree(n) for n in nodes_ns}
        top_nodes = sorted(nodes_ns, key=lambda n: degrees.get(n, 0), reverse=True)[:k]
        result[ns] = top_nodes
    return result


def _get_namespace_label(ns: Optional[str]) -> str:
    if ns is None:
        return "all"
    mapping = {
        "biological_process": "BP",
        "cellular_component": "CC",
        "molecular_function": "MF",
    }
    return mapping.get(ns, ns)


def draw_go_graph(G: nx.DiGraph, out_prefix: str, title: Optional[str] = None, draw_labels: bool = True) -> None:
    """
    绘制全局 / 较大子图。

    - 节点按 namespace 着色。
    - draw_labels=True 时显示节点名称（name），以减少拥挤；False 时不显示。
    """
    if G.number_of_nodes() == 0:
        print("子图为空，跳过绘制:", out_prefix)
        return

    # 颜色映射
    ns_color = {
        "biological_process": "#1f77b4",
        "cellular_component": "#2ca02c",
        "molecular_function": "#d62728",
    }
    node_colors = []
    labels = {}
    for n, d in G.nodes(data=True):
        ns = d.get("namespace")
        node_colors.append(ns_color.get(ns, "#7f7f7f"))
        labels[n] = d.get("name", n)

    # 使用 spring_layout 作为通用布局（层级布局对大图易过密）
    pos = nx.spring_layout(G, k=0.3, iterations=100)

    plt.figure(figsize=(18, 14))
    nx.draw_networkx_edges(G, pos, edge_color="#cccccc", arrows=False, alpha=0.5, width=0.5)
    nx.draw_networkx_nodes(G, pos, node_color=node_colors, node_size=50, alpha=0.9)
    if draw_labels:
        nx.draw_networkx_labels(G, pos, labels=labels, font_size=6)
    if title:
        plt.title(title, fontsize=14)

    # 为 BP/CC/MF 添加图例
    from matplotlib.lines import Line2D

    legend_handles = []
    for ns, color in ns_color.items():
        legend_handles.append(Line2D([0], [0], marker="o", color="w", label=_get_namespace_label(ns), markerfacecolor=color, markersize=8))
    if legend_handles:
        plt.legend(
            handles=legend_handles,
            title="Namespace",
            fontsize=8,
            title_fontsize=9,
            loc="best",
        )
    plt.axis("off")
    plt.tight_layout()

    png_path = out_prefix + ".png"
    pdf_path = out_prefix + ".pdf"
    plt.savefig(png_path, dpi=300)
    plt.savefig(pdf_path)
    plt.close()
    print(f"全局图已保存: {png_path}, {pdf_path}")


def get_neighbors_with_relations(G: nx.DiGraph, go_id: str) -> List[Dict[str, str]]:
    """
    返回与指定 GO term 直接相连的所有通路及关系类型。

    返回列表，每个元素包含：
        - source_id, source_name
        - target_id, target_name
        - rel_type
        - direction: 'out'（go_id -> other）或 'in'（other -> go_id）
    """
    if go_id not in G:
        raise KeyError(f"GO term 不存在于图中: {go_id}")

    results: List[Dict[str, str]] = []

    # 出边：go_id -> other
    for _, tgt, data in G.out_edges(go_id, data=True):
        tgt_data = G.nodes[tgt]
        results.append(
            {
                "source_id": go_id,
                "source_name": G.nodes[go_id].get("name", ""),
                "target_id": tgt,
                "target_name": tgt_data.get("name", ""),
                "rel_type": data.get("rel_type", "unknown"),
                "direction": "out",
            }
        )

    # 入边：other -> go_id
    for src, _, data in G.in_edges(go_id, data=True):
        src_data = G.nodes[src]
        results.append(
            {
                "source_id": src,
                "source_name": src_data.get("name", ""),
                "target_id": go_id,
                "target_name": G.nodes[go_id].get("name", ""),
                "rel_type": data.get("rel_type", "unknown"),
                "direction": "in",
            }
        )

    return results


def build_local_subgraph(G: nx.DiGraph, center_go_id: str, radius: int = 1) -> nx.DiGraph:
    """
    构建以 center_go_id 为中心、距离 <= radius 的局部子图。
    距离定义为无向最短路径长度。
    """
    if center_go_id not in G:
        raise KeyError(f"GO term 不存在于图中: {center_go_id}")
    undirected = G.to_undirected()
    ego = nx.ego_graph(undirected, center_go_id, radius=radius)
    # 保留原始方向和边属性
    nodes = list(ego.nodes())
    sub = G.subgraph(nodes).copy()
    return sub


RELATION_COLOR = {
    "is_a": "black",
    "part_of": "blue",
    "regulates": "red",
    "positively_regulates": "green",
    "negatively_regulates": "orange",
}


def draw_local_go_network(G_local: nx.DiGraph, center_go_id: str, out_prefix: str) -> None:
    """
    绘制局部网络图：
        - 节点：显示 name 和 id（\"name\\n(id)\"），中心节点高亮。
        - 边：根据 rel_type 上色，不同关系类型使用不同颜色。
    """
    if G_local.number_of_nodes() == 0:
        print("局部子图为空，跳过绘制:", out_prefix)
        return

    # 节点标签
    labels = {}
    node_colors = []
    for n, d in G_local.nodes(data=True):
        name = d.get("name", "")
        labels[n] = f"{name}\n({n})" if name else n
        if n == center_go_id:
            node_colors.append("#ff7f0e")  # 橙色高亮中心节点
        else:
            node_colors.append("#1f77b4")  # 蓝色

    pos = nx.spring_layout(G_local, k=0.8, iterations=200)

    plt.figure(figsize=(10, 8))

    # 按关系类型分边，分别画线以控制颜色和图例
    handled_types = set()
    for u, v, data in G_local.edges(data=True):
        rel = data.get("rel_type", "other")
        color = RELATION_COLOR.get(rel, "#7f7f7f")
        nx.draw_networkx_edges(
            G_local,
            pos,
            edgelist=[(u, v)],
            edge_color=color,
            arrows=True,
            arrowstyle="-|>",
            arrowsize=10,
            width=1.2,
        )
        handled_types.add(rel)

    nx.draw_networkx_nodes(G_local, pos, node_color=node_colors, node_size=800, alpha=0.9)
    nx.draw_networkx_labels(G_local, pos, labels=labels, font_size=6)

    # 构造图例
    from matplotlib.lines import Line2D

    legend_handles = []
    for rel, color in RELATION_COLOR.items():
        if rel in handled_types:
            legend_handles.append(Line2D([0], [0], color=color, lw=2, label=rel))
    if legend_handles:
        plt.legend(
            handles=legend_handles,
            title="Edge type",
            fontsize=8,
            title_fontsize=9,
            loc="best",
        )

    plt.axis("off")
    plt.tight_layout()

    png_path = out_prefix + ".png"
    pdf_path = out_prefix + ".pdf"
    plt.savefig(png_path, dpi=300)
    plt.savefig(pdf_path)
    plt.close()
    print(f"局部图已保存: {png_path}, {pdf_path}")


def main():
    parser = argparse.ArgumentParser(description="从 go-basic.obo 构建 GO 知识图谱并进行可视化与查询。")
    parser.add_argument("--obo", type=str, default=DEFAULT_OBO, help="go-basic.obo 文件路径")
    parser.add_argument("--no-cache", action="store_true", help="不使用/更新缓存 pickle")
    parser.add_argument("--build", action="store_true", help="仅构建 GO 图（并写入缓存）")
    parser.add_argument("--build-global", action="store_true", help="构建 GO 图并绘制全局图（按 namespace）")
    parser.add_argument("--query", type=str, help="需要查询的 GO ID，例如 GO:0008150")
    parser.add_argument("--draw-local", action="store_true", help="在查询时同时绘制局部网络图")
    parser.add_argument("--radius", type=int, default=1, help="局部网络图的半径（默认 1，仅直接邻居）")

    args = parser.parse_args()

    use_cache = not args.no_cache
    G = build_go_graph(args.obo, use_cache=use_cache)
    print(f"GO 图构建完成：节点数={G.number_of_nodes()}, 边数={G.number_of_edges()}")

    if args.build and not args.build_global and not args.query:
        # 仅构建
        return

    if args.build_global:
        # 为每个 namespace 分别选取前 1000 个节点，并分别绘制三张全局网络图
        topk = select_topk_per_namespace(G, k=1000)
        for ns, nodes in topk.items():
            if not nodes:
                print(f"跳过 namespace {ns}：无节点")
                continue
            G_sub = G.subgraph(nodes).copy()
            label = _get_namespace_label(ns)
            out_prefix = os.path.join(HERE, f"global_{label}_top1000")
            title = f"GO {label} network (1000 nodes)"
            # 全局图不显示节点名称，避免拥挤
            draw_go_graph(G_sub, out_prefix=out_prefix, title=title, draw_labels=False)

    if args.query:
        go_id = args.query.strip()
        if go_id not in G:
            print(f"指定 GO ID 不在图中：{go_id}")
        else:
            print(f"\n与 {go_id} ({G.nodes[go_id].get('name', '')}) 直接相连的通路及关系：")
            neighbors = get_neighbors_with_relations(G, go_id)
            if not neighbors:
                print("  无直接相连的通路。")
            else:
                print("  出边（该 term 指向上级/相关 term）:")
                for row in neighbors:
                    if row["direction"] == "out":
                        print(
                            f"    {row['source_id']} ({row['source_name']}) "
                            f"-[{row['rel_type']}]-> "
                            f"{row['target_id']} ({row['target_name']})"
                        )
                print("  入边（下级/相关 term 指向该 term）:")
                for row in neighbors:
                    if row["direction"] == "in":
                        print(
                            f"    {row['source_id']} ({row['source_name']}) "
                            f"-[{row['rel_type']}]-> "
                            f"{row['target_id']} ({row['target_name']})"
                        )

            if args.draw_local:
                local = build_local_subgraph(G, go_id, radius=args.radius)
                out_prefix = os.path.join(HERE, f"local_{go_id.replace(':', '_')}")
                draw_local_go_network(local, center_go_id=go_id, out_prefix=out_prefix)


if __name__ == "__main__":
    main()

