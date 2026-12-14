# Rescue Pipeline Design v4

> **Scope:** GO only. No rescue on the KEGG side; see §10 for the rationale and how KEGG results are merged.
> **Three-stage structure:** semantic clustering delimits the association domain → conditional hypergeometric test provides the criterion → greedy incremental selection eliminates redundancy
> **Changes vs. v3:** remove the p_adj eligibility band; the decision is handed entirely to the conditional hypergeometric test.

---

## 0. Why Removing the Eligibility Band Is Statistically the Better Choice

v3 used `p_adj ∈ [0.05, 0.25]` to pre-screen candidates. Removing it is not a relaxation of standards, but a **correction of the axis used for screening**.

The marginal test and the conditional test do not measure the same thing:

| | Comparison | Reference |
|---|---|---|
| **Marginal** (`p_adj`) | `\|hits(c)\| / \|A(c)\|` | `\|G\| / \|U\|` |
| **Conditional** (axis A) | `\|R(c)\| / \|A'(c)\|` | `\|G'\| / \|U'\|` |

The two are **not monotonically related**:

- If most DE hits of a term fall inside `E` (the region already explained by significant terms), the marginal p favors it while the conditional p rejects it — this is exactly "paraphrased restatement".
- If a term's total hit count is mediocre but nearly all hits fall in the residual space, the marginal p may look bad while the conditional p is strong — **this is precisely the "new mechanistic facet" this pipeline is meant to find**.

Pre-screening by `p_adj` can therefore discard in advance the class of candidates the conditional test was specifically designed to capture. Once the eligibility band is removed, the only criterion is "whether signal remains after subtracting what is already explained" — logically cleaner, and **no empirical constant remains that must be defended to reviewers**.

**Costs and mitigations:**

| Cost | Mitigation |
|---|---|
| Candidate pool inflation; O(n²) similarity matrix | The lossless pre-compression in §2.1 (derived from the test itself, not an extra gate) |
| Higher multiple-testing burden; permutation-based cut calibration forced tighter | Lossless compression already shrinks the pool substantially; the remaining loss is quantified in sensitivity analysis |
| Loss of the semantic guarantee of "almost significant" | §5 mandates reporting `marginal_p_adjusted` and its distribution, plus post-hoc annotation (annotation only, never used in the decision) |

---

## 1. Pipeline Overview

```
Input: sig_terms, nosig_terms, ontology(OBO), gene→GO annotation, DEG list G, universe U
  │
  ├─ Pre-step: E₀ = ⋃ hits(s), s ∈ sig_terms            [global, cross-namespace]
  │        Lossless compression: keep candidates with |hits(c) \ E₀| ≥ min_residual
  │
  ├─ Stage 1  Association domain delimitation            [independent per namespace]
  │    1.1  Partition by namespace (BP / MF / CC)
  │    1.2  In-pool Wang similarity matrix (sig ∪ nosig)
  │    1.3  Complete-linkage clustering + label-permutation cut-height calibration
  │    1.4  Output AnchorSet(c) = significant terms in c's cluster
  │         Empty AnchorSet → rejected (no_related_significant_term)
  │
  ├─ Stage 2  Conditional hypergeometric                 [global residual space]
  │    2.1  Residual space U' = U\E, G' = G\E, A'(c) = A(c)\E, R(c) = hits(c)\E
  │    2.2  p_cond = hypergeom.sf(|R|-1, |U'|, |A'(c)|, |G'|)
  │    2.3  Gates: |R| ≥ min_residual, redundancy ≤ ρ_max, p_cond ≤ p_a_cut
  │
  ├─ Stage 3  Greedy incremental selection               [global, single loop across namespaces]
  │         Each round: argmax → accept → E |= hits(best) → recompute all candidates
  │
  └─ Output   rescued_terms + term_evidence + candidate_statistics + summary
```

**Scope conventions (the easiest thing to get wrong in implementation):**

- **Clustering is namespace-local** (Wang similarity is undefined across namespaces)
- **`E` and the residual space are global** (a gene already explained by an MF significant term is equally not new information for a BP candidate)
- **The greedy loop is a single global loop**, not one pass per namespace (otherwise genes consumed by terms accepted in BP would not be reflected for MF candidates)

---

## 2. Pre-step: Lossless Compression

### 2.1 Necessary Conditions Derived from the Test Itself

The hard gate of stage 2 is `|R(c)| = |hits(c) \ E| ≥ min_residual`.

Since **`E` is monotonically non-decreasing** during the greedy process, `R(c)` is monotonically non-increasing, so:

```
If |hits(c) \ E₀| < min_residual   (E₀ = the initial explained set)
then for all later rounds, |hits(c) \ E| < min_residual
```

**Such candidates can never pass in any round; removing them early has zero effect on the output.**

```python
E0 = set().union(*(hits(s) for s in sig_terms))
pool_candidates = [
    c for c in nosig_terms
    if len(hits(c) - E0) >= min_residual
]
```

Three remarks:

1. **This is not an eligibility band.** It is a necessary condition of the stage-2 gate; it introduces no new criterion and requires no defense to reviewers. The wording should be "solving in advance for candidates destined to fail", not "pre-filtering".
2. **It automatically cleans up invalid terms.** Terms with illegal IDs, no annotation, or annotation outside the universe have `hits(c) = ∅` and are removed by the same rule — no separate validity check needed. This is exactly the realization of "letting invalid terms be filtered at the conditional hypergeometric step".
3. **The compression is large.** Under typical GO annotation most terms have 0–2 DE hits; this rule usually shrinks the candidate pool from the 10³–10⁴ order to the 10²–10³ order, making the O(n²) similarity matrix feasible again.

> Terms removed by compression must be recorded in `candidate_statistics` with `rejection_reasons = ["residual_below_minimum_at_entry"]` to keep the audit complete. **Never drop them silently** — reviewers will ask how the candidate pool was formed.

### 2.2 Size Guard

If a single namespace's pool still exceeds `max_pool_size` (default 4000) after compression, record `warning = "pool_size_exceeds_guard"` and truncate in descending order of `|hits(c) \ E₀|`, reporting the truncation point in the summary. The distance matrix is stored compressed with `float32` + `scipy.spatial.distance.squareform`.

---

## 3. Stage 1: Association Domain Delimitation

### 3.1 Namespace Partitioning

```python
NAMESPACES = ("biological_process", "molecular_function", "cellular_component")
```

> **Implementation warning:** namespaces parsed from OBO are the full names, not the `"BP"/"MF"/"CC"` abbreviations. In the v2 code, `_GO_NAMESPACE_ORDER = ("BP","MF","CC")` does not match the output of `GOOntology.from_obo`, which would cause **every candidate to be silently marked as an unsupported namespace and return an empty result**. Unify the naming and add assertions.

Within each namespace: `pool = sig_ids ∪ candidate_ids` (both as canonical IDs, deduplicated). If the namespace has no significant terms → skip; candidates are recorded with `no_significant_term_in_namespace`.

### 3.2 Wang Similarity Matrix

```python
sim = wang_matrix(pool_ids, ontology)     # symmetric, diagonal 1
```

- Reuse the S-value cache of `GOOntology.semantic_values`; each term is computed once
- A single-pair similarity = weighted sum over the intersection of ancestor sets, cost ~ O(|ancestors|)
- Only the upper triangle is computed; stored as `float32`

### 3.3 Cut-Height Calibration (Label Permutation)

**`max_linkage_height / 2` must be replaced.** That rule is a relative threshold: under random input it will always produce a cluster containing significant terms, so the pipeline could structurally never return empty; moreover the cut height depends on the single most outlying merge in the dendrogram, so adding one unrelated term changes the fate of all candidates.

```python
def calibrate_cut_height(pool_ids, sim, sig_ids, term_sizes,
                         M=200, seed=0, alpha=0.10):
    """Cluster once; permute only the labels of "which terms are significant"."""
    Z = linkage(squareform(1.0 - sim, checks=False), method="complete")
    n_sig = len(sig_ids)
    strata = decile_strata(term_sizes)        # stratify by annotation size |A(t)|

    best = {"height": 0.0, "excess": 0.0, "observed": 0, "expected": None}
    for h in candidate_heights(Z):
        labels = fcluster(Z, t=h, criterion="distance")
        observed = n_candidates_sharing_cluster(labels, sig_ids)

        rng = random.Random(seed)
        randoms = [
            n_candidates_sharing_cluster(
                labels, stratified_sample(pool_ids, n_sig, strata, rng)
            )
            for _ in range(M)
        ]
        expected = mean(randoms)

        if expected > alpha * len(pool_ids):   # cut too coarse, loses discrimination
            continue
        excess = observed - expected
        if excess > best["excess"]:
            best = {"height": h, "excess": excess,
                    "observed": observed, "expected": expected,
                    "null_sd": stdev(randoms)}
    return best      # excess ≤ 0 everywhere → height = 0.0 → this namespace returns empty
```

Four key points:

1. **Clustering is computed once**; permutation only re-labels — the overhead of M=200 is negligible.
2. **Stratify by annotation size `|A(t)|`, not by `|hits(t)|`.** Stratifying by annotation size controls the ontological position bias that "large terms sit near the root and naturally cluster together"; stratifying by hit count would absorb the biological signal itself into the null distribution, causing over-correction.
3. **The `alpha` guard prevents degenerate solutions.** Without it, the cut height tends to merge the whole pool into one giant cluster (where `observed` is largest), and `excess` may also be largest.
4. **`excess` non-positive everywhere → cut height 0, and this namespace yields no candidates.** This is where the pipeline's ability to "return an empty result" comes from, and the key difference from v2.

### 3.4 Output

```python
AnchorSet(c)     = {s ∈ sig_ids : cluster(s) == cluster(c)}
nearest_anchor(c)= argmax_{s ∈ AnchorSet(c)} sim(c, s)
max_similarity(c)= max_{s ∈ AnchorSet(c)} sim(c, s)
```

`AnchorSet(c) = ∅` → rejected, `rejection_reasons += ["no_related_significant_term"]`.

**`AnchorSet` is the only output of stage 1; it delimits scope but makes no decision.** A candidate that is merely a paraphrased restatement of a significant term passes this stage smoothly (it is indeed related), and is then eliminated in stage 2 because its residual is empty — the circular reasoning is thereby dissolved.

---

## 4. Stage 2: Conditional Hypergeometric (the Sole Criterion)

### 4.1 Explained Genes and Residual Space

```python
E = ⋃ hits(s)  for s in sig_terms  ∪  accepted candidates     # global, cross-namespace

U_res = U      - E        # annotation universe
G_res = G      - E        # DEG list
A_res = A(c)   - E        # all annotated genes of the candidate
R     = hits(c) - E       # residual hits of the candidate
```

> **The easiest pitfall in implementation: the universe, the DEG list, and the annotation must all subtract `E` simultaneously.** Subtracting only from the DEG list while leaving the universe untouched artificially lowers the expected proportion, making every candidate significant. This is the most common error in implementing conditional enrichment tests.

### 4.2 Test

```python
p_cond = hypergeom.sf(len(R) - 1, len(U_res), len(A_res), len(G_res))
```

### 4.3 Gates

| Gate | Default | Meaning |
|---|---|---|
| `len(R) ≥ min_residual` | **3** | Absolute count; not relaxed with term size |
| `redundancy(c) = len(hits(c) & E) / len(hits(c)) ≤ ρ_max` | **0.75** | Redundancy ceiling |
| `p_cond ≤ p_a_cut` | **permutation-calibrated** (§6) | Not hard-coded at 0.05 |

**On `ρ_max = 0.75`:** the goal is to find **related** terms; related terms naturally share many genes with significant terms, and 0.5 would falsely kill "related and partially complementary" terms. The hard constraint is left to the absolute count `|R| ≥ 3`. If output is still redundant, tighten to 0.5.

**Ancestor/descendant terms are not automatically eliminated.** If a large parent term brings many genes not covered by significant terms, it means the branch's response is broader than what the significant terms describe — valuable information. Discard it as a typical paraphrased restatement only when `|R(c)| < 5`.

---

## 5. Stage 3: Greedy Incremental Selection

```python
E = set().union(*(hits(s) for s in sig_terms))
scoped = [c for c in all_namespaces_scoped_candidates]   # stage-1 output, merged globally
accepted, round_idx = [], 0
stopping_reason = None

while True:
    round_idx += 1

    if len(G - E) < min_residual_deg or shrink_ratio(U, E) > max_universe_shrink:
        stopping_reason = "residual_exhausted"
        break

    scored = []
    for c in scoped:
        R = hits(c) - E
        if len(R) < min_residual:                        continue
        if len(hits(c) & E) / len(hits(c)) > rho_max:    continue
        p_a = cond_hypergeom(c, E)          # recomputed each round: E changed
        if p_a > p_a_cut:                                continue
        scored.append((score(c, R), c, p_a, len(R)))

    if not scored:
        stopping_reason = "no_candidate_passes"
        break

    _, best, p_a, n_res = max(scored)
    accepted.append({
        "term": best, "cond_p": p_a, "n_residual": n_res,
        "accepted_round": round_idx,
        "residual_universe_size": len(U - E),
    })
    E |= hits(best)                         # consume residual
    scoped.remove(best)
```

**Scoring function** (avoids always picking the largest terms):

```python
score(c, R) = weighted_size(R) / log(max(len(A_res(c)), e))

weighted_size(R) = Σ_{g ∈ R} |sign(log2FC_g) × (-log10 p_g)|   # if DE intensities exist
                 = len(R)                                      # otherwise
```

> You currently have `log2FC` / p-values for significant genes only, which is sufficient for the weighted score (residual genes are drawn from the DE list anyway). This is a different matter from axis B, which requires the **untruncated full table** — no conflict.

Recomputation each round guarantees that the k-th accepted term still contributes incrementally relative to the union of the previous k−1 terms. **Redundancy is no longer handled by post-hoc ancestor merging (v1) or not checked at all (v2), but excluded by the algorithm's structure.**

---

## 6. Calibrating `p_a_cut`

After the stepwise procedure, analytic BH adjustment is no longer valid — with argmax + recomputation each round, p-values no longer follow the original null distribution.

```
M ≥ 200 runs:
  Stratify by annotation size; draw random "DEG sets" of the same size as G
  Recompute E₀ keeping the annotation structure of the real sig_terms (ontology structure unchanged)
  Run the full stage 1→3 pipeline; record the number of accepted terms per run
Choose the p_a_cut for which the average number accepted under random input ≤ 1  →  approximates per-run FWER control
```

This permutation is meaningful because all gates are absolute thresholds — under random input it is genuinely possible that nothing passes. The logic of setting a threshold this way follows Lander & Kruglyak (1995) for the "suggestive" level (taking the level at which a chance hit is expected once per whole-genome scan).

**Cost note:** a full-pipeline permutation is much more expensive than the label permutation in §3.3. You can first fix stage 1 at the cut height calibrated by §3.3 and permute only stages 2–3, reducing the cost by an order of magnitude; state in the methods that this approximates conditioning on the calibrated cut height.

---

## 7. Degenerate Conditions

| Condition | Handling |
|---|---|
| `len(G - E) < 20` or `len(U - E) / len(U) < 0.30` | `stopping_reason = "residual_exhausted"`. **This is a legitimate conclusion, not a failure** — it means the significant terms have already explained the signal |
| A namespace has no significant terms | Skip; candidates recorded with `no_significant_term_in_namespace` |
| A namespace calibrates to `cut_height = 0` | The namespace returns empty, recorded as `no_excess_over_random` |
| Pool empty after lossless compression | `skipped_reason = "no_candidate_with_sufficient_residual"` |
| Ontology unavailable | `skipped_reason = "ontology_unavailable"` |

---

## 8. Output Schema

```python
{
  "pipeline_version": 6,
  "rescued_terms": [ ... ],

  "term_evidence": [{
      # Stage 1 (scope + metadata)
      "namespace", "cluster", "cut_height", "cut_excess",
      "anchor_set", "nearest_anchor", "max_similarity",
      # Stage 2
      "n_hits", "n_residual", "residual_hits", "redundancy_ratio",
      "cond_p", "conditioning_mode",
      # Stage 3
      "score", "accepted_round", "residual_universe_size_at_accept",
      # Transparency (annotation only, not used in the decision)
      "marginal_p_adjusted", "rescue_class",
  }],

  "candidate_statistics": [{
      "candidate_id", "canonical_id", "namespace",
      "n_hits", "n_residual_at_entry", "cluster",
      "passed", "rejection_reasons",
  }],

  "thresholds": {
      "min_residual", "rho_max", "p_a_cut", "p_a_cut_source",
      "cut_height_by_namespace", "max_pool_size",
  },

  "summary": {
      "input_candidate_count", "pool_candidate_count",
      "scoped_candidate_count", "rescued_count",
      "residual_universe_curve": [...],        # per-round |U-E|
      "marginal_q_distribution": {...},        # see below
      "permutation_null": {...},
      "stopping_reason",
      "namespace_report": {...},
  },
  "exploratory_notice": ...,
}
```

### 8.1 Transparency Reporting That Must Be Added Once the Eligibility Band Is Removed

Since candidates are no longer pre-screened by `p_adj`, readers must be able to see the marginal significance distribution of rescued terms:

```python
"marginal_q_distribution": {
    "quartiles": [q25, q50, q75],
    "n_below_0.25": ...,      # the conventional "near significant" range
    "n_0.25_to_0.50": ...,
    "n_above_0.50": ...,
}

"rescue_class": "near_miss"  if marginal_q <= 0.25 else
                "distant"                              # annotation only, not a gate
```

**This is the correct replacement for the eligibility band: no pre-screening, but full transparency.** When a reviewer asks "why is there no upper bound", the answer is "marginal and conditional significance are not monotonically related (§0); pre-screening would lose the target candidates; instead we report the full distribution of marginal q and hand `rescue_class` to downstream judgment as an annotation". If `n_above_0.50` is large, that is a real signal requiring explanation — it should not be masked by parameters.

### 8.2 Semantic Layering of Rejection Reasons

`candidate_statistics` is the most valuable audit structure in the pipeline. Under the new framework, rejection reasons distinguish four situations with **entirely different biological meanings**:

| Reason | Meaning |
|---|---|
| `residual_below_minimum_at_entry` | Too few DE hits, untestable by construction (including invalid/unannotated terms) |
| `no_related_significant_term` | No semantic association with any significant term |
| `redundant_with_explained` | Related, but its genes are already fully explained (paraphrased restatement) |
| `residual_insufficient_significance` | Sufficient residual, but enrichment is not significant |

Collapsing everything into a single `failed` would waste this discriminative power.

### 8.3 Rewritten `EXPLORATORY_NOTICE`

```
Rescued terms are non-significant terms that (i) cluster with at least one
significant term under Wang semantic similarity at a permutation-calibrated
linkage height, and (ii) remain enriched in the residual annotation space
after removing all genes already explained by significant and previously
accepted terms. Selection is greedy and incremental, so each rescued term
contributes genes beyond the union of all preceding ones. Terms are not
pre-filtered on marginal adjusted p-value; marginal q-values are reported
as annotation only. These are exploratory extensions requiring independent
validation, not standalone discoveries.
```

---

## 9. Parameter Summary

| Parameter | Starting point | Notes |
|---|---|---|
| `min_residual` | 3 | Absolute count; also used by the §2.1 lossless compression |
| `rho_max` | 0.75 | Redundancy ceiling (strict mode 0.5) |
| `p_a_cut` | permutation-calibrated | **Do not hard-code 0.05** |
| `cut_height` | calibrated per namespace | **Do not use max/2** |
| `cut_calibration_M` | 200 | Label permutation, stratified by annotation size |
| `cut_alpha_guard` | 0.10 | Prevents degeneration into a giant cluster |
| `max_pool_size` | 4000 | Size guard |
| `min_residual_deg` | 20 | Degenerate condition |
| `max_universe_shrink` | 0.70 | Degenerate condition |
| `null_M` | 200 | `p_a_cut` calibration |

---

## 10. KEGG: No Rescue (Design Decision)

**This pipeline applies to GO only. On the KEGG side, only significant pathways are used; no rescue is performed.**

This is a deliberate design trade-off, not an unimplemented feature gap. It should be stated explicitly in the methods, otherwise reviewers will question why the standards differ between the two sides.

### 10.1 Three Reasons

**① Low marginal benefit.** Human KEGG has about 350 pathways in total, of which usually a dozen or so are significant; rescuing another three to five has essentially no impact on theme-construction narratives. Only the GO side, with thousands of terms and dozens of possible rescues, can be said to "add a missed mechanistic facet".

**② Coarse granularity; rescued terms lack explanatory power.** Once a 300+ gene pathway (e.g. `Pathways in cancer`, `PI3K-Akt signaling`) is rescued, there is almost nothing left to say about it in the discussion — such conclusions hold in almost any transcriptomic study. Only fine-grained GO terms (e.g. "chondroitin sulfate biosynthesis") carry substantive information when rescued.

**③ The dominant failure mode: batch recall of paraphrase pathways.** KEGG contains families of near-synonymous pathways — `MAPK signaling` / `ErbB signaling` / `Ras signaling` / `PI3K-Akt signaling` have similar names and heavily overlapping genes. Any semantic-similarity-based rescue, as long as one of them is significant, will inevitably recall the others together.

Such output **is not complementary information but the same statement repeated several times**; worse, downstream theme construction would weight them as several independent pieces of evidence, creating an illusory sense of consistency. Not performing rescue avoids this failure mode entirely.

> If KEGG-side rescue is genuinely needed later, this pipeline should not be copied. KEGG's unique value lies in **within-pathway topology** (gene-gene relations encoded in KGML), not inter-term hierarchy — the criterion should shift to something like "are residual genes connected on the pathway graph", not continue to play with semantic similarity. The methodological asymmetry between GO and KEGG is a necessary consequence of the difference in data structure and should be written out explicitly as a design decision.

### 10.2 Two Requirements When Merging into Theme Construction

**① Keep source labels and grouping structure to avoid implicit weighting by order of magnitude.**

GO (significant + rescued) may contain dozens to hundreds of terms, while KEGG significant is usually only a dozen or so. Flat merging would let GO dominate theme descriptions by sheer numbers, yet KEGG terms are often more readable and interpretable (pathway names are directly statable) and should not be drowned out.

```python
{"source": "GO",   "namespace": "biological_process",
 "evidence": "significant" | "rescued", "tier": ..., ...}

{"source": "KEGG", "brite_class": ...,
 "evidence": "significant", ...}
```

Downstream must be able to tell that these are two evidence systems of **different granularity**, not a homogeneous list.

**② Deduplicate the KEGG significant set itself once before merging.**

The redundancy problem of near-synonymous pathways does not disappear because rescue was abandoned — the significant set itself may simultaneously contain `MAPK signaling` and `Ras signaling`. Choose one of two remedies, both cheap:

- One greedy deduplication pass by gene overlap (reuse the §5 logic, starting from `E = ∅`, run within the significant set only)
- Or, at the reporting layer only, group by BRITE class so downstream sees "these terms belong to the same BRITE class"

This is housekeeping of the significant set itself, unrelated to rescue, but it affects theme quality considerably.

### 10.3 One Pre-check

If the number of significant KEGG pathways is abnormally small (e.g. only 2–3), **first investigate the enrichment analysis parameters themselves** rather than accepting "no KEGG signal" outright.

KEGG annotation covers far fewer genes than GO; if the background universe is mistakenly set to the whole genome instead of the full set of KEGG-annotated genes, the significance of every pathway is systematically suppressed. Checks: whether the background gene set is `U_KEGG`; whether gene ID mapping is complete (loss rate of Entrez / Symbol conversion); whether the species prefix is correct.

### 10.4 Ready-to-Use Methods Statement

> Rescue analysis is applied to GO only. KEGG pathways are few in number (about 350), coarse-grained, and highly overlapping in genes; semantically similar pathways (e.g. MAPK / Ras / PI3K-Akt signaling) are easily recalled together without providing incremental information. Therefore only significant KEGG pathways are used, together with the GO results (significant + rescued) for theme construction, with source labels retained to distinguish evidence granularity.

---

## 11. Optional Extensions (Not on the Critical Path)

Neither of the following two items **belongs to the pipeline as specified**; they are listed only for future reference:

**Axis B (rank-based test)** — requires the **untruncated full table** of `log2FC` + p-values. You currently have significant-gene data only; axis B would then look at the same genes as axis A, degenerating into the same evidence and falsely inflating confidence, so it **should not be enabled**. If a full table becomes available later: use CAMERA with an expression matrix (p ≤ 0.05), or `gseapy.prerank` with summary statistics only (no correlation correction; tighten to p ≤ 0.01).

**Tiering** — the point of tiering is to distinguish "independent mechanistic facets" (passing both axes) from "supplementary gene coverage" (axis A only). In a single-axis framework all terms are of equal rank and tiering carries no information. Introduce it only after enabling axis B.

Under the current design, the information carriers that substitute for tiering are `accepted_round` (earlier acceptance means larger increments), `n_residual`, and `score`, which downstream can use for weighting.

---

## 12. Component Comparison with the Previous Two Versions

| Component | Source | Disposition |
|---|---|---|
| `GOOntology` (OBO parsing, Wang S-values, ancestor distances) | v1 | **Keep**, core reuse |
| Namespace-partitioned clustering | v2 | **Keep**, but fix the naming mismatch (§3.1) |
| Complete-linkage + `1-similarity` | v2 | **Keep** |
| `candidate_statistics` audit structure | v1 | **Keep and extend** to four rejection reasons |
| `_bh_adjust` / `_percentile` / `calibrate_threshold` | v1 | Keep (Youden logic reusable for cut-height calibration) |
| `hypergeom.sf(...)` | v1 | Keep the form; `N/K/n` switch to **residual versions** |
| `GOICModel` (IC/Lin/MICA) | v1 | **Remove from decision-making**; may be kept as output metadata or disabled entirely |
| `max_linkage_height / 2` | v2 | **Delete** → label-permutation calibration |
| `min_candidate_coverage ≥ 0.50` | v1 | **Delete** (opposite direction) |
| `p_adjusted ∈ [0.05, 0.25]` | v1/v3 | **Delete** → replaced by §2.1 lossless compression |
| Ancestor merging / no merging | v1 / v2 | **Delete** → greedy incremental selection |
| `_run_*_legacy` (~900 lines) | v1 | **Physically delete** |

---

## 13. Implementation Order

1. **`E₀` + lossless compression + `candidate_statistics` skeleton** — get the candidate pool and audit working first; immediately check whether the compression ratio meets expectations.
2. **Stage 2 conditional hypergeometric** — get it running with a fixed `p_a_cut = 0.05`; verify that all three of universe/DEG/annotation subtract `E` correctly (a unit test: "with E empty it must degenerate to an ordinary hypergeometric").
3. **Stage 3 greedy loop** — single global loop; verify `residual_universe_curve` decreases monotonically.
4. **Stage 1 clustering + cut-height calibration** — wire in last. Before then, use "AnchorSet = all significant terms in the same namespace" as a placeholder, making it easy to see exactly what the clustering filtered out.
5. **`p_a_cut` permutation calibration** replaces the fixed value.
6. **Sensitivity analysis**: `min_residual ∈ {2,3,5}`, `rho_max ∈ {0.5,0.75,0.9}`, cut-height `alpha ∈ {0.05,0.10,0.20}`; report rescue counts and term overlap rates.

> The ordering in step 4 is not a casual suggestion: only by getting 2→3 working before adding stage 1 can you quantitatively answer "what did the semantic-clustering layer actually contribute" — very likely the reviewers' next question.
