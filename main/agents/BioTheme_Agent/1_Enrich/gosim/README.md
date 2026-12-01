# gosim — goSim + Wang 方法 + IC 方法(Resnik/Lin/Rel) 的独立 Python 移植

把 GOSemSim 的 `R/goSim.R`、`R/WangMethod.R`、`R/computeIC.R` + `src/ICmethod.cpp` 转换为自包含的 Python 代码。

## 文件与 R 源码对应

| Python 文件 | 对应 R | 内容 |
|------|------|------|
| `gosim.py` | `R/goSim.R` | `go_sim()`：两 GO 术语的语义相似度（调用 `term_sim` → 方法 → `round(3)`）；`godata()` 扩展支持 `annotations`/`compute_ic` |
| `wang.py` | `R/WangMethod.R` | `get_sv()` / `wang_method()` / `wang_method_internal()`：Wang 法语义值与成对相似度 |
| `ic.py` | `R/computeIC.R` + `src/ICmethod.cpp` | `resnik()` / `lin()` / `rel()`（Schlicker）：IC 法；`ic_method()` 矩阵；`ic_pair()` 单对 |
| `ontology.py` | `R/utilities.R` | OBO 解析、`relation_df()`（rel_df）、`ancestors()`/`offspring()`、`compute_ic()` |
| `example.py` | — | 内置小型 MF 本体的离线自测（Wang + IC） |
| `__init__.py` | — | 包导出 |

## 算法要点

### Wang 法（边权 `is_a=0.8 / part_of=0.6 / other=0.7`）
- `sv[parent] = weight[rel(parent)] × sv[child]`（BFS 向上累加，同名仅保留首次出现）
- `sim = Σ(sv_a ∩ sv_b) / (Σ sv_a + Σ sv_b)`，相同术语 = `1`
- 虚拟根 `"all"` 的 SV 强制为 `0`

### IC 法（信息量，严格复刻 `ICmethod.cpp`）
- 原始 IC = `−ln(p)`，`p = cnt/total`；`cnt = 直接计数 + 全部后代的直接计数之和`（后代传播）
- 归一化 IC = `原始 IC / mic`（mic = 最大原始 IC），根节点 IC 置 `0`，值落在 `[0,1]`
- 对两个术语求共同祖先，取归一化 IC 最大者为 **MICA**：
  - **Resnik** = `MICA`
  - **Lin** = `2·MICA / (IC₁ + IC₂)`
  - **Schlicker (Rel)** = `2·MICA / (IC₁ + IC₂) · (1 − e^(−MICA·mic))`
    （`MICA·mic` 即原始 IC，`e^(−原始IC)` 即术语出现概率，与 Schlicker 原论文一致）
- 任一术语无有效 IC（根为 0 或未注释）则整体返回 `None`（对应 R 的 `NA`）

## 使用

```python
from gosim import godata, go_sim

# Wang (无需注释)
sd_w = godata("go-basic.obo", ont="MF")
go_sim("GO:0004022", "GO:0005515", sd_w, measure="Wang")        # 0.34

# IC 法 (需要注释术语列表)
annotations = ["GO:0004022", "GO:0004024", "GO:0009055", ...]
sd_i = godata("go-basic.obo", ont="MF", annotations=annotations, compute_ic=True)
go_sim("GO:0004022", "GO:0004024", sd_i, measure="Resnik")      # 0.5
go_sim("GO:0004022", "GO:0004024", sd_i, measure="Lin")         # 0.667
go_sim("GO:0004022", "GO:0004024", sd_i, measure="Rel")         # 0.333
```

离线自测：`python -m gosim.example`（在 `gosemsim-py/` 目录下）

> 本模块实现 **Wang / Resnik / Lin / Rel** 四种 method（依需求，IC 法额外包含 Jiang，同族可选）。`term_sim` 对其它 `method` 显式抛 `NotImplementedError`。
