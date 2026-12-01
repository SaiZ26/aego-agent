# GO/KEGG Enrichment Analysis Guide (go_enrich Module)

This directory implements a GO/KEGG enrichment analysis pipeline that is a **local replica of g:Profiler gost/profile**, while also keeping the entry point for calling the online g:Profiler REST API. This document explains the full analysis process and the mathematical formulas behind each step, mapped one-to-one to the code implementation (functions/line numbers) for traceability and maintenance.

---

## Table of Contents

1. [Module Overview](#1-module-overview)
2. [Overall Flow](#2-overall-flow)
3. [Data Preparation: Wide-Table Expansion and Gene Set Construction](#3-data-preparation-wide-table-expansion-and-gene-set-construction)
4. [GO-Specific Steps: True Path Rule and Ontology Handling](#4-go-specific-steps-true-path-rule-and-ontology-handling)
5. [Core Statistical Test: Cumulative Hypergeometric Test](#5-core-statistical-test-cumulative-hypergeometric-test)
6. [Multiple-Testing Correction: Bonferroni / BH-FDR / g:SCS](#6-multiple-testing-correction-bonferroni--bh-fdr--gscs)
7. [Two-Stage Driver Term Filtering (highlight, GO only)](#7-two-stage-driver-term-filtering-highlight-go-only)
8. [KEGG Flow and Pathway Name Resolution](#8-kegg-flow-and-pathway-name-resolution)
9. [Output Column Reference](#9-output-column-reference)
10. [Caching Mechanism](#10-caching-mechanism)
11. [Online Route: g:Profiler API](#11-online-route-gprofiler-api)
12. [Usage Example](#12-usage-example)
13. [References](#13-references)
13. [References](#13-references)

---

## 1. Module Overview

| File | Responsibility |
|---|---|
| [enrich_core.py](enrich_core.py) | Core algorithm library: true path rule, cumulative hypergeometric test, three multiple-testing corrections (fdr/bonferroni/g_SCS), main enrichment flow `enrich`, two-stage driver term filter `GODriverTermFilter` |
| [local_go_enrich.py](local_go_enrich.py) | Thin wrapper for local GO enrichment: loads GO annotations and GO DAG, input ID mapping, namespace filtering, calls `enrich`, attaches go_name/namespace/highlighted columns |
| [local_kegg_enrich.py](local_kegg_enrich.py) | Thin wrapper for local KEGG enrichment: KEGG pathways have no ontology hierarchy, so no true-path propagation and no highlight; calls `enrich` directly |
| [gokegg_adapter.py](gokegg_adapter.py) | Dual-schema-aware adapter: expands the wide table under `species/gokegg` (gene_id, GO, KEGG...) into the 2-column long tables `[go_id, gene_id]` / `[pathway_id, gene_id]` required by enrichment |
| [gproflier.py](gproflier.py) | Online route: POSTs to `https://biit.cs.ut.ee/gprofiler/api/gost/profile/`, with parameters mirroring local defaults |
| [gprofiler_species_inputs.json](gprofiler_species_inputs.json) | Species taxid → g:Profiler organism code (e.g. 3702 → athaliana) plus sample-gene/availability verification records |
| [kegg_names.py](kegg_names.py) | KEGG pathway id → human-readable name resolution (rest.kegg.jp), with persistent JSON cache and polite rate limiting |
| [cache/](cache/) | Caches of various intermediate results (see [Section 10](#10-caching-mechanism)) |

---

## 2. Overall Flow

```
                    ┌────────────────────────────────────────────────┐
                    │  species/gokegg wide table (gene_id, GO, KEGG) │
                    └───────────────────────┬────────────────────────┘
                                            │ gokegg_adapter expansion (wide → long)
                     ┌──────────────────────┴──────────────────────┐
                     ▼                                            ▼
          [go_id, gene_id] long table                  [pathway_id, gene_id] long table
                     │                                            │
                     ▼                                            ▼
        local_go_enrichment()                        local_kegg_enrichment()
        1. Input ID mapping (multi-col map → primary key)   1. query = input ∩ background
        2. Load GO DAG (go-basic.obo)                2. pathway → gene sets (no ontology, no propagation)
        3. True path rule propagation (is_a + part_of)          │
        4. Namespace filtering (BP/MF/CC)                       │
        5. alt_id completion                                    │
                     │                                            │
                     └──────────────────┬─────────────────────────┘
                                        ▼
                          enrich_core.enrich()  ← core statistics
                          A. Per-term cumulative hypergeometric test P(X≥k)
                          B. Multiple-testing correction (fdr / bonferroni / g_SCS)
                          C. Significance filtering + stable sorting
                                        │
                     ┌────────────────────┴──────────────────────┐
                     ▼ (GO only)                                  ▼
        GODriverTermFilter two-stage filter          KEGG result DataFrame
        (connected components + greedy search → highlighted)
                     │
                     ▼
              GO result DataFrame
```

GO and KEGG share the same core statistics (`enrich_core.enrich`); the only differences are: GO has ontology (DAG) hierarchy and needs true-path propagation plus driver term filtering, while KEGG pathways are flat sets, so both steps are omitted.

---

## 3. Data Preparation: Wide-Table Expansion and Gene Set Construction

### 3.1 Wide Table → Long Table (gokegg_adapter.py)

The enrichment algorithm's input contract is a **2-column long table** (each row one "term–gene" annotation pair). `gokegg_adapter` auto-detects two wide-table schemas and expands them ([gokegg_adapter.py:36-87](gokegg_adapter.py#L36-L87)):

| Schema | GO column / delimiter | KEGG column / delimiter |
|---|---|---|
| Aggregated/NCBI wide table | `go_terms` / `;` | `kegg_pathway` / `;` |
| Per-reference-genome wide table | `GO` / `,` (fields quoted, auto-stripped) | `KEGG_Pathway` / `,` |

Expansion logic: for each row, split the GO/KEGG fields by the delimiter, strip whitespace, drop empty strings, and cross-product with `gene_id`:

```
(gene_id="G1", go_terms="GO:0001; GO:0002")
    →  [(GO:0001, G1), (GO:0002, G1)]
```

The multi-file merge variants `to_*_csv_multi` `concat` the two long tables — "per-genome + NCBI fallback" — into one, for enrichment over mixed namespaces (some genes annotated via per-genome files, some via NCBI); cache freshness is judged by `max(source file mtime)` ([gokegg_adapter.py:130-159](gokegg_adapter.py#L130-L159)).

### 3.2 Background Gene Set and Query Gene Set

This pipeline is equivalent to g:Profiler's `domain_scope="annotated"` (only annotated genes form the background):

- **Background gene set B**: all deduplicated `gene_id` values appearing in the annotation long table; $$N = |B|$$ is the total background gene count.
- **Query gene set Q**: the input gene list intersected after mapping to the background scope; $$K = |Q| = |\,\text{input} \cap B\,|$$.

The KEGG side works the same way ([local_kegg_enrich.py:66-68](local_kegg_enrich.py#L66-L68)).

### 3.3 Input ID Mapping (GO only, local_go_enrich.py:170-203)

- **No mapping table** (`gene_id_csv=None`): `mapped = input ∩ annotation gene set`.
- **Single-column mapping table** (a headerless list of gene IDs): same intersection, with the list also serving as the known gene universe.
- **Multi-column mapping table**: the first column is the primary key; a `any-column ID → primary key` dictionary is built before mapping:

$$\text{mapped} = \{\,\mathrm{id\_to\_primary}[g] \;:\; g \in \text{input},\; g \in \mathrm{id\_to\_primary}\,\}$$

---

## 4. GO-Specific Steps: True Path Rule and Ontology Handling

### 4.1 GO DAG Loading and Relation Filtering

A networkx DiGraph is built from `go_graph/go-basic.obo` (or loaded directly from the pickle cache `go_graph.pkl`), with edge direction **child → parent** and edge attribute `rel_type` marking the relation type. Only two relations participate in propagation ([local_go_enrich.py:51](local_go_enrich.py#L51), [145-156](local_go_enrich.py#L145-L156)):

$$\text{PropagateRels} = \{\text{is\_a},\ \text{part\_of}\}$$

The `regulates`/`positively_regulates`/`negatively_regulates` family **does not propagate** (per standard GO semantics, regulation relations do not imply annotation inheritance).

### 4.2 True Path Rule

The core GO semantic: **annotating a gene to some term implicitly annotates it to all ancestor terms**. Let $D(t)$ be the set of genes directly annotated to term $t$, and $\mathrm{Desc}(t)$ all descendants of $t$ in the ontology (along is_a/part_of). After propagation, each term's gene set is ([enrich_core.py:31-68](enrich_core.py#L31-L68)):

$$G(t) \;=\; D(t)\;\cup\!\!\bigcup_{t'\,\in\,\mathrm{Desc}(t)}\!\! D(t')$$

The equivalent per-gene statement: gene $g$ annotated to $t'$ ⟹ $g \in G(t)$ for all $t \in \mathrm{Anc}(t')$.

Implemented as an iterative DFS with memo caching to compute ancestor sets (`ancestors_of`), so each distinct term is computed only once. The parameter `apply_true_path=False` disables propagation (then $G(t)=D(t)$).

> Effect of propagation: upper-level terms (e.g. "signal transduction") collect all descendant-annotated genes, so low-level annotations are also tested within upper-level biological processes; this is also the statistical scope of term_size.

### 4.3 Namespace Filtering and alt_id Completion

- **Namespace filtering** ([local_go_enrich.py:329-336](local_go_enrich.py#L329-L336)):
  the `sources` parameter takes `GO:BP / GO:MF / GO:CC`, mapped to ontology namespaces
  `biological_process / molecular_function / cellular_component`; only terms whose namespace matches are kept (terms with missing namespaces are kept as fallback).
- **alt_id completion** ([local_go_enrich.py:86-142](local_go_enrich.py#L86-L142)):
  annotation files may still contain merged/obsolete old GO ids (alt_id). The obo `alt_id:` lines are parsed to build an `alt_id → {namespace, name}` map, so these ids' sources can still be correctly classified into BP/MF/CC instead of falling into the "GO" fallback bucket.

---

## 5. Core Statistical Test: Cumulative Hypergeometric Test

### 5.1 Problem Setting

For each term $t$, test: "is the number of query set $Q$ genes falling in $t$ significantly larger than random expectation?" This is a 2×2 contingency table problem (equivalent to a one-sided Fisher exact test):

|  | In term $t$ | Outside term $t$ | Total |
|---|---|---|---|
| **Query set Q** | $k$ | $K-k$ | $K$ |
| **Non-query** | $n-k$ | $N-n-K+k$ | $N-K$ |
| **Total** | $n$ | $N-n$ | $N$ |

where ([enrich_core.py:71-102](enrich_core.py#L71-L102)):

- $N = \|\text{background}\|$: total background genes;
- $K = \|\text{query}\|$: query genes after mapping to the background;
- $n = \|G(t)\|$: term $t$'s gene count (GO includes true-path propagation; KEGG is direct annotation);
- $k = \|Q \cap G(t)\|$: intersection size. **Terms with $k=0$ are skipped and not emitted.**

### 5.2 Probability Model

Treating $Q$ as $K$ genes **drawn without replacement** from the $N$ background genes, the number of genes falling in the term, $X$, follows a hypergeometric distribution:

$$P(X = i) \;=\; \frac{\binom{n}{i}\binom{N-n}{K-i}}{\binom{N}{K}},\qquad i = 0,1,\dots,\min(K,n)$$

The enrichment test uses the **upper tail (over-representation)** cumulative probability:

$$p \;=\; P(X \ge k) \;=\; \sum_{i=k}^{\min(K,n)} \frac{\binom{n}{i}\binom{N-n}{K-i}}{\binom{N}{K}}$$

Code implementation ([enrich_core.py:90](enrich_core.py#L90)):

```python
p_value = hypergeom.sf(k - 1, N, n, K)
```

Matching `scipy.stats.hypergeom`'s parameter convention `sf(x, M, n, N_draws)`:
$M=N$ (background population), $n=\|G(t)\|$ (the "success" class in the population), $N_{draws}=K$ (number of draws),
`sf(k-1) = P(X > k-1) = P(X ≥ k)`.
(The hypergeometric distribution is symmetric; treating query as the "success class" and term as the draws gives the same $P(X\ge k)$ value.)

### 5.3 Expected Value and Enrichment Fold

$$E[X] = \frac{K\,n}{N}, \qquad\quad \text{enrichment\_ratio} = \frac{k}{E[X]} = \frac{k\,N}{K\,n}$$

- $E[X]$: the expected number of query genes in the term under randomness;
- `enrichment_ratio` (fold enrichment): > 1 means over-representation; the code keeps 4 decimal places, and records `inf` when $E[X]=0$ ([enrich_core.py:91-92](enrich_core.py#L91-L92)).

---

## 6. Multiple-Testing Correction: Bonferroni / BH-FDR / g:SCS

The same query is tested against hundreds or thousands of terms in parallel, so multiplicity must be corrected. The unified entry point is `correct_pvalues` ([enrich_core.py:192-253](enrich_core.py#L192-L253)), with `method ∈ {fdr, bonferroni, g_SCS}`. Let $m$ be the number of tested terms (terms with a non-empty intersection).

### 6.1 Bonferroni (Most Conservative, Controls FWER)

Controls the family-wise error rate (probability of at least one false positive):

$$p^{\,adj}_i = \min\!\big(1,\; m \cdot p_i\big)$$

Significance criterion: $p^{adj}_i < \tau$ (default $\tau = 0.05$).

### 6.2 BH-FDR (Default Method, Benjamini–Hochberg Step-Up)

Controls the false discovery rate (FDR, the expected proportion of false positives among significant results). Sort raw p-values ascending $p_{(1)} \le p_{(2)} \le \dots \le p_{(m)}$; the step-up adjustment is:

$$p^{adj}_{(i)} = \min_{j \,\ge\, i}\Big\{\min\big(1,\; \tfrac{m}{j}\, p_{(j)}\big)\Big\}$$

i.e. a cumulative minimum from the largest rank toward the smallest, guaranteeing monotonicity. The implementation directly calls `statsmodels.stats.multitest.multipletests(method="fdr_bh")`. Significance criterion: $p^{adj}_i < \tau$.

### 6.3 g:SCS — Analytical Method (Local Approximation of g:Profiler's Purpose-Built Correction)

g:SCS is g:Profiler's correction designed for enrichment analysis: it controls neither FDR nor strict FWER, but instead controls **"a random gene query of size K producing at most ~5% false-positive result sets"** — more sensitive than Bonferroni and, for enrichment scenarios (high gene overlap between terms, correlated test statistics), better matched to the "random query" null hypothesis than BH.

This implementation's analytical approximation ([enrich_core.py:108-144](enrich_core.py#L108-L144)):

**Step 1**: for a given significance level $\alpha$ and each term size $n$, define $p_{sig}$, the probability that "a random query is significant on that term". First find the minimum significant intersection size:

$$k_{\min}(n, \alpha) = \min\big\{k :\ P(X \ge k) \le \alpha\big\}$$

then take:

$$p_{sig}(n, \alpha) = P\big(X \ge k_{\min}(n, \alpha)\big) \;\;\big(\le \alpha\big)$$

**Step 2**: under the approximation that terms are independent, the probability that a random query has **no significant term at all** is:

$$P_{\text{no\_sig}}(\alpha) \;=\; \prod_{t=1}^{m}\Big(1 - p_{sig}\big(n_t,\, \alpha\big)\Big)$$

**Step 3**: binary-search $\alpha \in (0,1)$ (precision $10^{-6}$) to solve:

$$P_{\text{no\_sig}}(\alpha^{*}) \approx 0.95 \quad\Longleftrightarrow\quad \alpha^{*} = \alpha_{scs}$$

- If $P_{\text{no\_sig}} > 0.95$: $\alpha$ is too strict → relax upward (`low = mid`);
- otherwise too loose → tighten (`high = mid`).

**Significance criterion: $p_i < \alpha_{scs}$** (for a random query, the probability of producing any significant result ≈ 5%).

### 6.4 g:SCS — Empirical Method (Simulation, Closer to Real Correlation)

The analytical method's independence assumption is overly strict when term genes overlap heavily. The empirical method directly simulates the null distribution ([enrich_core.py:147-189](enrich_core.py#L147-L189)):

1. Repeat $B$ times (default `num_simulations=2000`, `np.random.default_rng(seed)` for reproducibility): draw $K$ genes **without replacement** from the $N$ background genes as a "random query";
2. Each simulation computes $P(X_t \ge k_t)$ for all terms (terms with $k_t = 0$ recorded as 1) and takes the minimum:

$$\text{minp}^{(b)} = \min_{t}\; P\big(X_t \ge k^{(b)}_t\big),\qquad b = 1,\dots,B$$

3. Take the **5% quantile** of this min-p empirical distribution as the threshold:

$$\alpha_{scs} = \mathrm{Quantile}_{0.05}\big(\{\text{minp}^{(1)},\dots,\text{minp}^{(B)}\}\big)$$

Intuition: if the real query is no different from a random one, its "minimum p-value" has only a 5% chance of falling below $\alpha_{scs}$. Within a single simulation all terms are vectorized (boolean-mask intersection counting), and empirical results are hash-cached by $(N, K, \text{term structure}, B, \text{seed})$.

### 6.5 g:SCS p_adjusted Bridging Formula

g:SCS inherently yields a **threshold** $\alpha_{scs}$ rather than per-term adjusted p-values. So downstream code can consume a uniform "p_adjusted < threshold" logic, the code applies a linear scaling bridge ([enrich_core.py:244-249](enrich_core.py#L244-L249)):

$$p^{adj}_i = \mathrm{clip}\!\left(\frac{p_i}{\alpha_{scs}} \cdot \tau,\; 0,\; 1\right)$$

Then $p^{adj}_i < \tau \iff p_i < \alpha_{scs}$ (the boundary point $p_i = \alpha_{scs}$ has measure zero and is negligible), and the raw $\alpha_{scs}$ is written to `df.attrs["scs_alpha"]` for traceability.

### 6.6 Comparison of the Three Methods

| Method | Control target | Formula core | Characteristics |
|---|---|---|---|
| Bonferroni | FWER | $m \cdot p$ | Strictest; almost no significant results when term count is large |
| BH-FDR (default) | FDR | $\frac{m}{j}p_{(j)}$ step-up | Sensitive; false-positive proportion among significant results controlled |
| g:SCS | Random-query false-positive result sets ≈ 5% | $\prod_t(1-p_{sig}) = 0.95$ or 5% quantile of min-p distribution | Directly comparable with g:Profiler's official online results |

---

## 7. Two-Stage Driver Term Filtering (highlight, GO only)

In enrichment results, ontology-adjacent terms (parent-child / neighbors) share large numbers of genes and often go significant as whole blocks, with high redundancy. This module replicates g:Profiler 2023's highlight algorithm to identify, within each redundant cluster, the **non-redundant driver terms** that truly drive the signal ([enrich_core.py:344-454](enrich_core.py#L344-L454)).
`highlighted=True` in GO results means driver term.

### Stage 1: Connected Component Construction

Connect the **significant term set** with undirected edges per ontology parent-child relations (is_a + part_of) (only when the parent/child is also in the significant set), and compute connected components with networkx:

$$\text{components} = \mathrm{ConnectedComponents}\big(V = \text{sig terms},\; E = \{(t, t') : t' \in \text{Par}(t) \cup \text{Ch}(t)\}\cap V^2\big)$$

Each component ≈ one redundant ontology neighborhood, entering Stage 2 independently.

### Stage 2: Greedy Search Within a Component

For each component, examine terms in ascending adjusted-p order (ties by term id, for reproducibility). Let $S$ be the gene union of accepted drivers ("explained genes"). For candidate term $t$, **recompute the p-value after excluding redundancy** — treating its not-yet-explained portion as a new test:

$$N' = |B \setminus S|,\quad K' = |Q \setminus S|,\quad n' = |G(t) \setminus S|,\quad k' = |(Q \setminus S) \cap (G(t) \setminus S)|$$

$$p'(t) = P\big(X \ge k'\big) = \mathrm{hypergeom.sf}\big(k'-1,\; N',\; n',\; K'\big)$$

Decision rules ([enrich_core.py:416-434](enrich_core.py#L416-L434)):

- $p'(t) \le \alpha$ (default 0.05, taken from `pval_threshold`) **or** $t$ is the component's first candidate → mark as **driver**, and $S \;\cup=\; G(t)$ (its genes become explained);
- Whether or not it is a driver, after examination exclude $t$ itself plus **all its descendants and ancestors within the component**:
  $$\text{excluded} \;\cup=\; \{t\} \cup \big(\mathrm{Desc}(t) \cap \text{comp}\big) \cup \big(\mathrm{Anc}(t) \cap \text{comp}\big)$$
  (descendants and ancestors share the same signal; keeping them would only produce redundant rows; terms in `excluded` are no longer examined.)

**Intuition**: the term with the smallest p-value first "claims" its genes; a later term deserves driver status only if it remains independently significant after those genes are excluded — i.e. it carries independent signal the preceding terms cannot explain.

> Note: the `term_pvalues` that `local_go_enrichment` passes for Stage 2 ordering is the **p_adjusted** column, and the decision threshold α is the user's `pval_threshold` ([local_go_enrich.py:368-384](local_go_enrich.py#L368-L384)).

---

## 8. KEGG Flow and Pathway Name Resolution

### 8.1 Enrichment Flow

KEGG pathways are **flat sets with no ontology hierarchy**, so relative to GO two steps are omitted ([local_kegg_enrich.py](local_kegg_enrich.py)):

1. **No true path rule propagation**: $\text{term\_to\_genes}(p) = \{\text{genes directly annotated to pathway } p\}$;
2. **No highlight/driver term filtering** (no parent-child graph; connected components are always singletons).

Everything else is identical to GO: the same `enrich()` — per-pathway cumulative hypergeometric test $P(X \ge k)$ → multiple-testing correction (fdr / bonferroni / g_SCS, with g_SCS's $\alpha_{scs}$ computed independently per pathway structure) → significance filtering → stable sort by (p_adjusted, pathway_id).

### 8.2 Pathway Name Resolution (kegg_names.py)

Pathway ids in enrichment results (e.g. `ko03010`) need resolution into human-readable names. Mechanism ([kegg_names.py](kegg_names.py)):

- `GET https://rest.kegg.jp/get/ko03010+ko03013+...`; the plain-text response is split into entries by `///`, the `ENTRY` line's second token is the id, and the first `NAME` line is the name;
- ≤ 10 ids per request, sleep 1s between requests (KEGG's suggested < 3 req/s polite rate limit); failures retry with exponential backoff (1s/2s/4s, up to 3 attempts);
- persistent JSON cache `species/gokegg/cache/kegg_pathway_names.json` (species-agnostic, globally shared), written back atomically (tempfile + `os.replace`); requests are issued only for cache-missed ids;
- all network/parsing exceptions are swallowed; ids whose names cannot be fetched fall back to the id itself by the caller, never interrupting the enrichment pipeline.

---

## 9. Output Column Reference

### GO (returned by `local_go_enrichment`)

| Column | Meaning |
|---|---|
| `go_id` | GO term id (e.g. GO:0006915) |
| `go_name` | Term name (obo; alt_id completed via the mapping) |
| `namespace` | biological_process / molecular_function / cellular_component |
| `p_value` | Raw cumulative hypergeometric p-value $P(X \ge k)$ |
| `p_adjusted` | Adjusted p-value; for g_SCS this is the bridged scaled value, with the raw threshold in `df.attrs["scs_alpha"]` |
| `term_size` | $n = \|G(t)\|$ (incl. true-path propagation) |
| `query_size` | $K$ |
| `intersection_size` | $k$ |
| `enrichment_ratio` | $kN/(Kn)$, 4 decimal places |
| `highlighted` | Whether a driver term (the Stage-7 two-stage filter's driver) |
| `intersections` | Intersection gene ids, comma-joined, sorted |
| `significant` | Significance boolean (method-dependent criterion, see Section 6) |

### KEGG (returned by `local_kegg_enrichment`)

`pathway_id, p_value, p_adjusted, term_size, query_size, intersection_size,
enrichment_ratio, intersections, significant` (same criteria as above, without go_name/namespace/highlighted).

Sorting contract: both outputs are sorted ascending by `(p_adjusted, term_id)` with a stable `mergesort`; p-value ties are decided by id, ensuring cross-process reproducibility ([enrich_core.py:334-338](enrich_core.py#L334-L338)).

---

## 10. Caching Mechanism

Under the `cache/` directory (keys all include source-file mtime / parameter fingerprints; changed sources auto-invalidate):

| File | Contents | Producer |
|---|---|---|
| `tp_<md5>.pkl` | True-path propagation results `term → genes` (key = annotation file path+mtime+DAG structure) | `_propagate_with_cache` |
| `alt_id_map.pkl` | GO alt_id → {namespace, name} (invalidated by obo mtime) | `_build_alt_id_map` |
| `<md5>.pkl` (no prefix) | g_SCS's $\alpha_{scs}$ (key = N, K, term structure, method, simulation count, seed) | `enrich`'s scs_alpha_cache |
| `go_ic_<sha256>.pkl` | GO term information content (IC, reused by semantic-similarity and other downstream modules) | downstream modules |
| `../species/gokegg/cache/kegg_pathway_names.json` | Global KEGG pathway id → name cache | `kegg_names` |
| `../species/gokegg/cache/<key>_gene_go_from_gokegg.csv` / `<key>_kegg_from_gokegg.csv` | Wide-table expanded long-table caches (mtime freshness) | `gokegg_adapter` |

---

## 11. Online Route: g:Profiler API

[gproflier.py](gproflier.py) calls the official service directly, with parameters kept consistent with local defaults so the two routes can cross-validate results:

```python
get_go_enrichment(gene, specie, pval=0.05, highlight=True, all_results=False)
# POST https://biit.cs.ut.ee/gprofiler/api/gost/profile/
```

Key payload fields:

| Field | Value | Local counterpart |
|---|---|---|
| `sources` | `["GO:BP","GO:MF","GO:CC"]` | `sources` parameter (namespace filtering) |
| `user_threshold` | `pval` | `pval_threshold` |
| `significance_threshold_method` | `"fdr"` | `significance_threshold_method` (online also offers `"g_SCS"`) |
| `domain_scope` | `"annotated"` | background = annotated genes (Section 3.2) |
| `numeric_ns` | `"ENTREZGENE_ACC"` | numeric gene ids treated as Entrez |
| `highlight` | bool | driver term annotation (Section 7) |
| `no_iea` | `False` | keep electronic annotations (IEA) |

The species → g:Profiler organism code mapping and availability verification records are in [gprofiler_species_inputs.json](gprofiler_species_inputs.json) (e.g. 3702 → `athaliana`).

---

## 12. Usage Example

```python
from go_enrich.local_go_enrich import local_go_enrichment
from go_enrich.local_kegg_enrich import local_kegg_enrichment

# —— GO enrichment (g:SCS empirical correction + driver term annotation) ——
go_df = local_go_enrichment(
    gene_list=gene_list,                        # input gene id list
    gene_go_csv=".../4565_gene_go_from_gokegg.csv",  # [go_id, gene_id] long table (gokegg_adapter output)
    sources=["GO:BP", "GO:MF", "GO:CC"],        # namespace filtering
    pval_threshold=0.05,
    significance_threshold_method="g_SCS",      # fdr / bonferroni / g_SCS
    gscs_method="empirical",                    # analytical / empirical
    gscs_num_simulations=2000, gscs_seed=0,
    highlight=True,                             # two-stage driver term filtering
    all_results=False,                          # False: return only significant rows
)

# —— KEGG enrichment (BH-FDR default) ——
kegg_df = local_kegg_enrichment(
    gene_list=gene_list,
    kegg_pathway_csv=".../4565_kegg_from_gokegg.csv",  # [pathway_id, gene_id] long table
    pval_threshold=0.05,
    significance_threshold_method="fdr",
)
```

Direct script self-test: `python local_go_enrich.py 4565` (samples 100 genes from the background and runs wheat GO enrichment).

---

## 13. References

- Kolberg, L., Raudvere, U., Kuzmin, I., Vilo, J., Peterson, H. (2023).
  *g:Profiler—interoperable web service for functional enrichment analysis and
  gene identifier mapping* (Nucleic Acids Research, Web Server Issue).
  Source of the g:SCS correction and the highlight (driver term) algorithm.
- Benjamini, Y., Hochberg, Y. (1995). *Controlling the False Discovery Rate:
  Practical and Powerful Approach to Multiple Testing*. JRSS-B.
- GO Consortium — True Path Rule and the OBO ontology format (`is_a` / `part_of` / `regulates` semantics).
- KEGG REST API (`https://rest.kegg.jp/get/`) pathway entry parsing.
- SciPy `stats.hypergeom` (`sf` is the survival function = upper-tail cumulative probability).
