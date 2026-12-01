## GO Knowledge Graph Construction and Visualization

This directory builds a GO pathway knowledge graph from `go-basic.obo`, and provides:

- **Global GO graphs**: for paper display, generates separate global network graphs for the three classes BP/CC/MF (PNG/PDF), with 1000 representative nodes selected per namespace.
- **Query by GO ID**: given a GO ID, returns all pathways directly connected to it and their relation types.
- **Local network graphs**: draws a local network centered on a GO term (nodes show name + ID; edges use different colors for different relation types).

### Dependencies

The required dependencies are already included in the repository root's `requirements.txt`:

- `networkx`
- `matplotlib`

Install the dependencies in your Python environment (run at the repository root):

```bash
pip install -r requirements.txt
```

### Script Overview

`build_go_graph.py` provides:

- **Building the GO graph from OBO** (nodes are GO terms, edges are hierarchical/semantic relations between terms).
- **Generating global graphs**: extracts high-level subgraphs for BP/CC/MF separately and draws them.
- **Query by GO ID and local network visualization**.

The OBO file defaults to the one in the current directory:

- `go-basic.obo`

To use another path, specify it via the `--obo` argument.

### Basic Usage

Run inside the `go_graph` directory:

```bash
cd main/go_graph   # from the repository root
```

1. **Only build the GO graph (and generate a reusable cache pickle)**

```bash
python build_go_graph.py --build
```

2. **Build and generate the three global GO knowledge graphs (BP/CC/MF drawn separately, 1000 nodes each)**

```bash
python build_go_graph.py --build-global
```

Example generated files (in the current directory):

- `global_BP_top1000.png` / `global_BP_top1000.pdf`
- `global_CC_top1000.png` / `global_CC_top1000.pdf`
- `global_MF_top1000.png` / `global_MF_top1000.pdf`

In each graph:

- The 1000 highest-degree nodes of that namespace are selected, avoiding plotting freezes from oversized networks.
- Node colors are uniform per namespace:
  - BP (`biological_process`): blue
  - CC (`cellular_component`): green
  - MF (`molecular_function`): red
- **Node names are not shown**, reducing clutter and highlighting network structure.
- Each graph carries a legend indicating its namespace.

3. **Query all directly connected pathways and relation types by GO ID**

```bash
python build_go_graph.py --query GO:0008150
```

Output includes:

- Out-edges: the higher-level/related terms that `GO:0008150` points to, with their relation types.
- In-edges: the lower-level/related terms pointing to `GO:0008150`, with their relation types.

4. **Query and draw a local network graph (nodes are terms, edges are relations)**

```bash
python build_go_graph.py --query GO:0008150 --draw-local
```

The default radius is `radius=1`, i.e. direct neighbors only. Adjust the scope via `--radius`, e.g.:

```bash
python build_go_graph.py --query GO:0008150 --draw-local --radius 2
```

Example generated files (in the current directory):

- `local_GO_0008150.png`
- `local_GO_0008150.pdf`

In the local network graph:

- **Nodes**: show `name` and `id` (`name\n(id)`); the center GO term is highlighted in orange.
- **Edges**: colored by `rel_type`, e.g.:
  - `is_a`: black
  - `part_of`: blue
  - `regulates`: red
  - `positively_regulates`: green
  - `negatively_regulates`: orange

The graph includes a legend mapping colors to relation types, convenient for annotation in papers.
