# gosim — Standalone Python port of goSim + the Wang method + IC methods (Resnik/Lin/Rel)

Converts GOSemSim's `R/goSim.R`, `R/WangMethod.R`, `R/computeIC.R` + `src/ICmethod.cpp` into self-contained Python code.

## File-to-R-source Mapping

| Python file | Corresponding R | Content |
|------|------|------|
| `gosim.py` | `R/goSim.R` | `go_sim()`: semantic similarity of two GO terms (calls `term_sim` → method → `round(3)`); `godata()` extended with `annotations`/`compute_ic` |
| `wang.py` | `R/WangMethod.R` | `get_sv()` / `wang_method()` / `wang_method_internal()`: Wang-method semantic values and pairwise similarity |
| `ic.py` | `R/computeIC.R` + `src/ICmethod.cpp` | `resnik()` / `lin()` / `rel()` (Schlicker): IC methods; `ic_method()` matrix; `ic_pair()` single pair |
| `ontology.py` | `R/utilities.R` | OBO parsing, `relation_df()` (rel_df), `ancestors()`/`offspring()`, `compute_ic()` |
| `example.py` | — | Offline self-test with a built-in small MF ontology (Wang + IC) |
| `__init__.py` | — | Package exports |

## Algorithm Essentials

### Wang method (edge weights `is_a=0.8 / part_of=0.6 / other=0.7`)
- `sv[parent] = weight[rel(parent)] × sv[child]` (BFS upward accumulation; for duplicate names only the first occurrence is kept)
- `sim = Σ(sv_a ∩ sv_b) / (Σ sv_a + Σ sv_b)`; identical terms = `1`
- The SV of the virtual root `"all"` is forced to `0`

### IC methods (information content, strictly mirroring `ICmethod.cpp`)
- Raw IC = `−ln(p)`, `p = cnt/total`; `cnt = direct count + sum of direct counts over all descendants` (descendant propagation)
- Normalized IC = `raw IC / mic` (mic = maximum raw IC); root-node IC set to `0`; values fall in `[0,1]`
- For two terms, take common ancestors and pick the one with the maximum normalized IC as the **MICA**:
  - **Resnik** = `MICA`
  - **Lin** = `2·MICA / (IC₁ + IC₂)`
  - **Schlicker (Rel)** = `2·MICA / (IC₁ + IC₂) · (1 − e^(−MICA·mic))`
    (`MICA·mic` is the raw IC; `e^(−raw IC)` is the term occurrence probability, consistent with Schlicker's original paper)
- If either term has no valid IC (root = 0 or unannotated), the whole result is `None` (corresponding to R's `NA`)

## Usage

```python
from gosim import godata, go_sim

# Wang (no annotations needed)
sd_w = godata("go-basic.obo", ont="MF")
go_sim("GO:0004022", "GO:0005515", sd_w, measure="Wang")        # 0.34

# IC methods (needs a list of annotated terms)
annotations = ["GO:0004022", "GO:0004024", "GO:0009055", ...]
sd_i = godata("go-basic.obo", ont="MF", annotations=annotations, compute_ic=True)
go_sim("GO:0004022", "GO:0004024", sd_i, measure="Resnik")      # 0.5
go_sim("GO:0004022", "GO:0004024", sd_i, measure="Lin")         # 0.667
go_sim("GO:0004022", "GO:0004024", sd_i, measure="Rel")         # 0.333
```

Offline self-test: `python -m gosim.example` (run in the `gosemsim-py/` directory)

> This module implements four methods: **Wang / Resnik / Lin / Rel** (per the requirements; the IC methods additionally include Jiang as an optional member of the same family). `term_sim` raises `NotImplementedError` explicitly for other `method` values.
