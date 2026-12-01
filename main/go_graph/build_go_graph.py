#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
Build the GO knowledge graph from go-basic.obo, and provide:

1. Global GO graph drawing (publication-grade PNG/PDF).
2. Adjacency queries by GO ID (text).
3. Local network drawing by GO ID (colored relation edges).

Dependencies:
    - networkx
    - matplotlib

Usage examples:
    # Only build the graph and cache it to a local pickle (optional)
    python build_go_graph.py --build

    # Build + generate the three namespace-wide global graphs (BP/CC/MF)
    python build_go_graph.py --build-global

    # Query all adjacent pathways and relation types of a GO term
    python build_go_graph.py --query GO:0008150

    # Query and draw the local network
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
    Parse go-basic.obo, returning a directed DiGraph.

    Conventions:
        - Nodes: GO terms (id), with attributes:
            * id: GO:xxxxxxx
            * name: term name
            * namespace: biological_process / cellular_component / molecular_function
        - Edge direction: child -> parent (child term points to the higher-level / more general term)
        - Edge attributes:
            * rel_type: relation type, e.g. "is_a", "part_of", "regulates", etc.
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
        # add is_a / relationship relations
        for rel_type, targets in current_term.get("rels", []):
            for target_id in targets:
                # ensure the parent node exists in the graph first (at least with an id)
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
                # entering a new term block
                flush_term()
                in_term = True
                current_term = {"rels": []}
                continue
            if line.startswith("[") and line.endswith("]") and line != "[Term]":
                # other blocks (e.g. [Typedef]); ignore the current term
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

        # the last term
        flush_term()

    return G


def build_go_graph(obo_path: str = DEFAULT_OBO, use_cache: bool = True) -> nx.DiGraph:
    """Build (or load from cache) the GO graph."""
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
    Select the top-k representative nodes per namespace for the global network graph.

    Simplified strategy (balancing speed and readability):
        - Split into BP/CC/MF by namespace.
        - For each class, sort nodes by degree (undirected) descending and take the top k.
    This avoids plotting freezes from too many nodes while preserving "hub" nodes as much as possible.
    """
    result: Dict[str, List[str]] = {}
    for ns in ["biological_process", "cellular_component", "molecular_function"]:
        nodes_ns = [n for n, d in G.nodes(data=True) if d.get("namespace") == ns]
        if not nodes_ns:
            result[ns] = []
            continue
        # use undirected degree as the importance measure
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
    Draw a global / larger subgraph.

    - Nodes colored by namespace.
    - With draw_labels=True, node names are shown to reduce crowding; with False they are not.
    """
    if G.number_of_nodes() == 0:
        print("Subgraph is empty, skipping drawing:", out_prefix)
        return

    # color mapping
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

    # spring_layout as the generic layout (hierarchical layouts get too dense on large graphs)
    pos = nx.spring_layout(G, k=0.3, iterations=100)

    plt.figure(figsize=(18, 14))
    nx.draw_networkx_edges(G, pos, edge_color="#cccccc", arrows=False, alpha=0.5, width=0.5)
    nx.draw_networkx_nodes(G, pos, node_color=node_colors, node_size=50, alpha=0.9)
    if draw_labels:
        nx.draw_networkx_labels(G, pos, labels=labels, font_size=6)
    if title:
        plt.title(title, fontsize=14)

    # add a legend for BP/CC/MF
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
    print(f"Global graphs saved: {png_path}, {pdf_path}")


def get_neighbors_with_relations(G: nx.DiGraph, go_id: str) -> List[Dict[str, str]]:
    """
    Return all pathways directly connected to the specified GO term and their relation types.

    Returns a list where each element contains:
        - source_id, source_name
        - target_id, target_name
        - rel_type
        - direction: 'out' (go_id -> other) or 'in' (other -> go_id)
    """
    if go_id not in G:
        raise KeyError(f"GO term not present in graph: {go_id}")

    results: List[Dict[str, str]] = []

    # out-edges: go_id -> other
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

    # in-edges: other -> go_id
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
    Build a local subgraph centered on center_go_id with distance <= radius.
    Distance is defined as the undirected shortest-path length.
    """
    if center_go_id not in G:
        raise KeyError(f"GO term not present in graph: {center_go_id}")
    undirected = G.to_undirected()
    ego = nx.ego_graph(undirected, center_go_id, radius=radius)
    # keep the original directions and edge attributes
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
    Draw a local network graph:
        - Nodes: show name and id ("name\n(id)"); the center node is highlighted.
        - Edges: colored by rel_type; different relation types use different colors.
    """
    if G_local.number_of_nodes() == 0:
        print("Local subgraph is empty, skipping drawing:", out_prefix)
        return

    # node labels
    labels = {}
    node_colors = []
    for n, d in G_local.nodes(data=True):
        name = d.get("name", "")
        labels[n] = f"{name}\n({n})" if name else n
        if n == center_go_id:
            node_colors.append("#ff7f0e")  # highlight the center node in orange
        else:
            node_colors.append("#1f77b4")  # blue

    pos = nx.spring_layout(G_local, k=0.8, iterations=200)

    plt.figure(figsize=(10, 8))

    # split edges by relation type, drawing each separately to control color and legend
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

    # build the legend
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
    print(f"Local graphs saved: {png_path}, {pdf_path}")


def main():
    parser = argparse.ArgumentParser(description="Build a GO knowledge graph from go-basic.obo, with visualization and queries.")
    parser.add_argument("--obo", type=str, default=DEFAULT_OBO, help="Path to the go-basic.obo file")
    parser.add_argument("--no-cache", action="store_true", help="Do not use/update the cached pickle")
    parser.add_argument("--build", action="store_true", help="Only build the GO graph (and write the cache)")
    parser.add_argument("--build-global", action="store_true", help="Build the GO graph and draw global graphs (per namespace)")
    parser.add_argument("--query", type=str, help="GO ID to query, e.g. GO:0008150")
    parser.add_argument("--draw-local", action="store_true", help="Also draw the local network when querying")
    parser.add_argument("--radius", type=int, default=1, help="Radius of the local network graph (default 1, direct neighbors only)")

    args = parser.parse_args()

    use_cache = not args.no_cache
    G = build_go_graph(args.obo, use_cache=use_cache)
    print(f"GO graph built: nodes={G.number_of_nodes()}, edges={G.number_of_edges()}")

    if args.build and not args.build_global and not args.query:
        # build only
        return

    if args.build_global:
        # select the top 1000 nodes per namespace and draw three separate global network graphs
        topk = select_topk_per_namespace(G, k=1000)
        for ns, nodes in topk.items():
            if not nodes:
                print(f"Skipping namespace {ns}: no nodes")
                continue
            G_sub = G.subgraph(nodes).copy()
            label = _get_namespace_label(ns)
            out_prefix = os.path.join(HERE, f"global_{label}_top1000")
            title = f"GO {label} network (1000 nodes)"
            # global graphs hide node names to avoid crowding
            draw_go_graph(G_sub, out_prefix=out_prefix, title=title, draw_labels=False)

    if args.query:
        go_id = args.query.strip()
        if go_id not in G:
            print(f"The specified GO ID is not in the graph: {go_id}")
        else:
            print(f"\nPathways directly connected to {go_id} ({G.nodes[go_id].get('name', '')}) and their relations:")
            neighbors = get_neighbors_with_relations(G, go_id)
            if not neighbors:
                print("  No directly connected pathways.")
            else:
                print("  Out-edges (this term pointing to higher-level/related terms):")
                for row in neighbors:
                    if row["direction"] == "out":
                        print(
                            f"    {row['source_id']} ({row['source_name']}) "
                            f"-[{row['rel_type']}]-> "
                            f"{row['target_id']} ({row['target_name']})"
                        )
                print("  In-edges (lower-level/related terms pointing to this term):")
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

