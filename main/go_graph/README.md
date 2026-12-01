## GO 知识图谱构建与可视化

本目录基于 `go-basic.obo` 构建 GO 通路知识图谱，并提供：

- **全局 GO 图谱**：为论文展示生成 BP/CC/MF 三大类分别的全局网络图（PNG/PDF），每个 namespace 选取 1000 个代表性节点。
- **按 GO ID 查询**：给定 GO ID，返回与其直接相连的所有通路及关系类型。
- **局部网络图**：以某个 GO term 为中心绘制局部网络图（节点展示名称+ID，不同关系类型用不同颜色的边）。

### 依赖

所需依赖已包含在仓库根目录的 `requirements.txt` 中：

- `networkx`
- `matplotlib`

请在你的 Python 环境中安装依赖（在仓库根目录执行）：

```bash
pip install -r requirements.txt
```

### 脚本说明

`build_go_graph.py` 提供以下功能：

- **从 OBO 构建 GO 图**（节点为 GO term，边为 term 间层级/语义关系）。
- **生成全局图**：为 BP/CC/MF 分别抽取高层子图并绘制。
- **按 GO ID 查询与可视化局部网络**。

OBO 文件默认使用当前目录下的：

- `go-basic.obo`

如需使用其他路径，可以通过 `--obo` 参数指定。

### 基本用法

在 `go_graph` 目录下运行：

```bash
cd main/go_graph   # 在仓库根目录下
```

1. **仅构建 GO 图（并生成缓存 pickle，可复用）**

```bash
python build_go_graph.py --build
```

2. **构建并生成三大类全局 GO 知识图谱（BP/CC/MF 分别绘制，每类 1000 节点）**

```bash
python build_go_graph.py --build-global
```

生成文件示例（位于当前目录）：

- `global_BP_top1000.png` / `global_BP_top1000.pdf`
- `global_CC_top1000.png` / `global_CC_top1000.pdf`
- `global_MF_top1000.png` / `global_MF_top1000.pdf`

每张图中：

- 该 namespace 选取度数最高的 1000 个节点，避免过大网络导致绘图卡死。
- 节点颜色统一为该 namespace 的颜色：
  - BP（`biological_process`）：蓝色
  - CC（`cellular_component`）：绿色
  - MF（`molecular_function`）：红色
- **不显示节点名称**，以减少图的拥挤度，突出网络结构。
- 图中带有图例（legend），说明该图对应的 namespace。

3. **按 GO ID 查询所有直接相连的通路及关系类型**

```bash
python build_go_graph.py --query GO:0008150
```

输出包含：

- 出边：`GO:0008150` 指向的上级/相关 term 及其关系类型。
- 入边：指向 `GO:0008150` 的下级/相关 term 及其关系类型。

4. **查询并绘制局部网络图（节点为 term，边为关系）**

```bash
python build_go_graph.py --query GO:0008150 --draw-local
```

默认半径 `radius=1`，即仅包含直接邻居。可以通过 `--radius` 调整范围，例如：

```bash
python build_go_graph.py --query GO:0008150 --draw-local --radius 2
```

生成文件示例（位于当前目录）：

- `local_GO_0008150.png`
- `local_GO_0008150.pdf`

在局部网络图中：

- **节点**：展示 `name` 与 `id`（`name\n(id)`），中心 GO term 用橙色高亮。
- **边**：根据 `rel_type` 使用不同颜色，例如：
  - `is_a`: 黑色
  - `part_of`: 蓝色
  - `regulates`: 红色
  - `positively_regulates`: 绿色
  - `negatively_regulates`: 橙色

图中附带图例说明“颜色-关系类型”的对应关系，方便论文中标注说明。

