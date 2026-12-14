# Term Rescue Design v5 (Two-Step Cascade)

> **Purpose:** extract GO / KEGG terms that are statistically non-significant but related to significant terms, and hand them, together with their gene information, to downstream structured biological theme generation.
> **Positioning:** exploratory context extension, not a standalone statement of biological discovery.

---

## 0. Overview

A two-step cascade with two **mutually independent** evidence channels:

| Step | Channel | Information source | Criterion |
|---|---|---|---|
| Step 1 | Semantic | Ontology structure / text embeddings, **never looks at genes** | GO: Wang ≥ 0.70; KEGG: MedCPT ≥ 0.844 |
| Step 2 | Gene | Gene-list overlap, **never looks at the ontology** | DAVID kappa > 0.35 |

```
Significant term (sig)       Non-significant term (nosig)
      │                        │
      └────────┬───────────────┘
               │
        ┌──────▼──────┐
        │  Step 1: semantic │   GO   → Wang ≥ 0.70 (unified across BP/MF/CC)
        │              │   KEGG → MedCPT cosine ≥ 0.844 (random-background p95)
        └──────┬──────┘
               │  Keep only survivors, recording their AnchorSet(c)
        ┌──────▼──────┐
        │ Step 2: kappa │   κ(c, s) > 0.35, s ∈ AnchorSet(c)
        │              │   N = DEG list (consistent with DAVID)
        └──────┬──────┘
               │
        ┌──────▼──────────────────────────────────────┐
        │ Output (gProfiler-isomorphic JSON arrays, 4 files)  │
        │   go_rescued_terms.json                     │
        │   kegg_rescued_terms.json                   │
        │   go_merged_terms.json    = sig + rescued   │
        │   kegg_merged_terms.json  = sig + rescued   │
        └─────────────────────────────────────────────┘
```

**Benefit of cascading rather than running in parallel:** step 2 is computed only on the few step-1 survivors, so the kappa cost is negligible; and each candidate's rejection reason is naturally layered (failed semantics / passed semantics but failed genes).

---

## 1. Inputs and Pre-conditions

| Item | Description |
|---|---|
| `sig_terms` | `go_sig_terms.json` (645 terms), `kegg_sig_terms.json` (33 terms) |
| `nosig_terms` | Terms with `significant == false` from the same enrichment run (**no p-value upper bound**) |
| `G` | DEG list (in this design, also the kappa universe N) |

Records are gProfiler-style flat JSON arrays; key fields: `native` (term ID),
`source` (BP/MF/CC/KEGG), `genes` (hit DEGs, length == `intersection_size`),
`term_size`, `p_adjusted`, `significant`.
| GO ontology | `go-basic.obo`; record its `data-version` |
| KEGG pathway text | `name. description` (see §2.2 construction requirements) |

**The only pre-filter:** a candidate term must hit `|hits(c)| ≥ 3` DEGs. Below 3 genes, kappa has no statistical meaning (corresponding to DAVID's Similarity Term Overlap parameter), and such terms carry no information for downstream theme generation either.

```python
# the genes field already holds the hit DEGs; no need to intersect with G again
candidate_pool = [c for c in nosig_terms if c["intersection_size"] >= 3]
```

---

## 2. Step 1: Semantic Screening

### 2.1 GO — Wang Semantic Similarity

```
sim_wang(c, s) ≥ 0.70     unified threshold across BP / MF / CC
```

For each candidate `c`, Wang similarity is computed against all significant terms **in the same namespace** (cross-namespace is undefined). Passing any single significant term suffices.

```python
AnchorSet(c) = {s ∈ sig_terms : namespace(s) == namespace(c)
                                and sim_wang(c, s) >= 0.70}
```

**Threshold rationale.** 0.70 is the default redundancy threshold of clusterProfiler `simplify()` (`measure="Wang"`), a de facto community standard. Random-background calibration on this dataset (3084 GO terms participating in the enrichment tests, sampled per namespace) shows:

| namespace | random median | random p99 | random pass rate at 0.70 |
|---|---|---|---|
| BP | 0.091 | 0.557 | **0.31%** |
| MF | 0.141 | 0.621 | **0.56%** |
| CC | 0.287 | 0.764 | **1.93%** |

For BP and MF, 0.70 is far stricter than their respective random-background p99 — a conservative choice.

> **Caution for CC:** the CC ontology is shallow and terms share many high-level ancestors, so the random background is higher overall (p99 = 0.764 already exceeds 0.70). CC's semantic gate is therefore weaker than BP/MF, and **its quality control relies mainly on the kappa step**. This is the premise for the cascade being able to use 0.70 uniformly — if there were only step 1, CC should not be included.

### 2.2 KEGG — MedCPT Text-Embedding Cosine

```
cos(c, s) ≥ 0.844          random-background p95
```

**Threshold rationale.** KEGG has no ontology hierarchy, so MedCPT text embeddings of pathways are used instead. Exhaustively computing all 13,041 pairs over 162 plant KEGG pathways yields:

| Statistic | Value |
|---|---|
| Median | 0.682 |
| p95 | **0.844** |
| p99 | 0.892 |
| Fraction of random pairs > 0.70 | **41.0%** |

MedCPT's cosine distribution is approximately normal, centered near 0.68, with a minimum of only 0.44 — biomedical texts are naturally similar to each other, so **a bare threshold is meaningless without calibration**. A 0.70 threshold would admit 41% of random pairs, hence p95 = 0.844.

**Embed-text construction (must be followed):**

```python
embed_text = f"{name}. {description}"        # when description is empty, use the last BRITE class
```

- **The species suffix must be stripped.** KEGG returns `Glycolysis / Gluconeogenesis - Arabidopsis thaliana (thale cress)`; all pathways share this suffix, and keeping it would dominate the embedding and inflate all cosines.
- **The description must be concatenated.** Pathway names are often just two or three words — insufficient information.
- The 0.844 threshold is **bound to this text construction**; if the construction changes, recalibrate.

### 2.3 Step-1 Output

```python
{
  "term_id", "namespace" | "source",
  "anchor_set":      [...],        # significant terms passing the semantic threshold
  "nearest_anchor":  ...,          # the most similar one
  "max_similarity":  ...,
  "semantic_method": "wang" | "medcpt",
}
```

No anchor set → rejected, `rejection_reason = "no_semantic_anchor"`.

---

## 3. Step 2: DAVID Kappa Gene-Overlap Screening

### 3.1 Method

DAVID's Functional Annotation Clustering rests on the assumption that "similarly annotated terms should have similar gene membership", using the kappa statistic to measure the agreement between two terms on "which genes are annotated and which are not". Kappa is a **chance-corrected agreement measure**: 1 means perfect agreement, 0 means no better than chance.

For candidate `c` and significant term `s`, build a 2×2 contingency table over the gene universe `N`:

```
a = |hits(c) ∩ hits(s)|          hit by both
b = |hits(c)| − a                 only in c
c'= |hits(s)| − a                 only in s
d = N − a − b − c'                hit by neither

Po = (a + d) / N
Pe = [(a+b)(a+c') + (c'+d)(b+d)] / N²
κ  = (Po − Pe) / (1 − Pe)
```

### 3.2 Choice of the Universe N (the most critical implementation decision)

```
N = |G| = size of the DEG list
```

Consistent with DAVID — DAVID computes kappa over the **user-submitted gene list**, not the whole genome. If the genome were used by mistake, `d` would be enormous and `Po → 1`, giving kappa an entirely different numeric scale, and the 0.35 threshold would lose its meaning.

### 3.3 Decision

```python
for c in step-1 survivors:
    kappas = [kappa(hits(c), hits(s), N) for s in AnchorSet(c)
              if len(hits(c) & hits(s)) >= 3]
    passed = max(kappas, default=0) > 0.35
```

- Pair only against **the candidate's own anchor set** (cascade semantics)
- Pairs sharing fewer than 3 genes get no kappa (insufficient statistical power)
- Take the maximum: passing any single anchored term suffices

### 3.4 Why Kappa Instead of Overlap Ratio / Jaccard

Kappa discounts the overlap "expected simply because terms are large". A measured example (N = 636):

```
Two 300-gene terms sharing 150 genes
  raw overlap ratio = 0.500
  kappa             = 0.054
```

Two terms each covering nearly half the universe sharing half their genes carries no information, yet the overlap ratio reports 0.5. Switching to overlap ratio or Jaccard would systematically flag large, broad terms (e.g. `nucleus`, `Pathways in cancer`) as related — exactly the false positives this design avoids.

### 3.5 Rationale for the 0.35 Threshold

The DAVID documentation gives 0.35 as the default Similarity Threshold, noting that "based on whole-genome distribution studies, kappa only becomes biologically meaningful from 0.3 upward; below 0.3 it is likely noise". This design adopts that default.

---

## 4. Output

### 4.1 Four Files

Output reuses the record format of the enrichment result files (gProfiler style), two files each for GO and KEGG:

| File | Content | Record count |
|---|---|---|
| `go_rescued_terms.json` | Rescued GO terms only (`source` ∈ BP/MF/CC) | rescue count |
| `kegg_rescued_terms.json` | Rescued KEGG pathways only (`source` == KEGG) | rescue count |
| `go_merged_terms.json` | `go_sig_terms.json` + rescued GO terms | 645 + rescue count |
| `kegg_merged_terms.json` | `kegg_sig_terms.json` + rescued KEGG pathways | 33 + rescue count |

All four files are **JSON arrays** of flat record objects, isomorphic to the input files.

`merged` is the primary input handed to downstream theme generation; `rescued` is kept separately for convenient standalone review and statistics.

### 4.2 Record Schema

**Base fields are kept as-is, with no changes**, so downstream code reading the original format needs no modification:

| Field | Type | Value in rescued terms |
|---|---|---|
| `description` | str | Term description, unchanged |
| `name` | str | Term name, unchanged |
| `native` | str | Term ID (`GO:0009628` / `ko00940`) |
| `parents` | list | Unchanged (always `[]` in this dataset) |
| `term_size` | int | Total genes annotated to the term |
| `p_value` | float | Original enrichment p-value |
| `source` | str | `BP` / `MF` / `CC` / `KEGG` |
| `intersection_size` | int | Number of hit DEGs, equals `len(genes)` |
| `significant` | bool | **Stays `false`** |
| `p_adjusted` | float | Original adjusted p-value |
| `genes` | list | Hit DEGs (consistent with `intersection_size`) |

> **`significant` must stay `false`.** Rescued terms really are statistically non-significant; flipping it to `true` would cause downstream significance filters to admit them by mistake. Use the new `rescued` field to distinguish them.

**Two new fields** (a top-level boolean + a nested evidence object):

```jsonc
{
  "rescued": true,                     // top-level switch, easy one-line filtering
  "rescue": {
    "anchor_native":        "GO:0009628",
    "anchor_name":          "response to abiotic stimulus",
    "semantic_method":      "wang",    // wang | medcpt
    "semantic_similarity":  0.8145,
    "kappa":                0.4127,
    "n_shared_with_anchor": 38,
    "n_new_genes":          12,        // not covered by significant terms
    "new_genes":            ["BnaA01G0023900ZS", "..."],
    "overlap_ratio":        0.7234
  }
}
```

In the `merged` files, original records from `*_sig_terms.json` always gain `"rescued": false` and **carry no** `rescue` key. Downstream then splits on a single check:

```python
sig     = [t for t in merged if not t.get("rescued")]
rescued = [t for t in merged if t.get("rescued")]
```

### 4.3 Full Example Record

```json
{
  "description": "response to water deprivation",
  "name": "response to water deprivation",
  "native": "GO:0009414",
  "parents": [],
  "term_size": 412,
  "p_value": 0.00312,
  "source": "BP",
  "intersection_size": 47,
  "significant": false,
  "p_adjusted": 0.0871,
  "genes": ["BnaA01G0023900ZS", "BnaA01G0039500ZS", "..."],
  "rescued": true,
  "rescue": {
    "anchor_native": "GO:0009628",
    "anchor_name": "response to abiotic stimulus",
    "semantic_method": "wang",
    "semantic_similarity": 0.8145,
    "kappa": 0.4127,
    "n_shared_with_anchor": 38,
    "n_new_genes": 12,
    "new_genes": ["BnaA03G0451200ZS", "BnaC02G0118700ZS", "..."],
    "overlap_ratio": 0.7447
  }
}
```

### 4.4 Sorting Conventions

- **`rescued` files**: descending by `rescue.kappa`, ties broken by descending `rescue.semantic_similarity`
- **`merged` files**: significant terms first, **preserving the original file order**; rescued terms appended after, sorted as above

Keeping the significant section in its original order lets `merged` be diff-verified directly against the original file.

### 4.5 `n_new_genes` Must Be Output (but Does Not Gate Selection)

Both gates select for "resembling significant terms" — semantic similarity **and** gene overlap point **in the same direction**. After the cascade, results will visibly lean toward paraphrased restatements of significant terms. That may be fine for this design's purpose (context extension), but downstream must be informed:

```python
E0 = set().union(*(t["genes"] for t in sig_terms))   # GO: 2680; KEGG: 830
new_genes = [g for g in term["genes"] if g not in E0]
```

Without this field, a few near-synonymous terms would be weighted as **several independent pieces of evidence** during theme generation, creating an illusory sense of consistency. With it, judgment returns to downstream: it can distinguish "this term brought 12 new genes" from "this term's genes were all already covered — just a different wording".

**Note that `E0` is computed per side**: the GO side uses the union of GO significant-term genes, the KEGG side the KEGG union. The two ontologies differ in annotation coverage; mixing them would systematically deflate KEGG's `n_new_genes` against GO.

### 4.6 Rejection Reasons (Optional Audit File)

The cascade structure makes rejection reasons naturally separable; the three mean entirely different things:

| Reason | Meaning |
|---|---|
| `insufficient_hits` | Fewer than 3 hit DEGs, cannot be evaluated |
| `no_semantic_anchor` | Semantically unrelated to any significant term (step 1) |
| `kappa_below_threshold` | Semantically related, but insufficient gene-level overlap (step 2) |

If audit capability should be retained, an additional `{go,kegg}_rescue_audit.json` can record, per candidate, `native` / `source` / `n_hits` / `max_similarity` / `kappa` / `rejection_reasons` plus per-stage funnel counts. This file is not one of the four main outputs and is not read by downstream.

## 5. Parameter Summary

| Parameter | Value | Rationale |
|---|---|---|
| `min_hits` | 3 | Lower bound of kappa statistical power (corresponds to DAVID Similarity Term Overlap) |
| `min_shared` | 3 | Same, at pair level |
| GO `sim_cut` | **0.70** | clusterProfiler `simplify()` redundancy threshold; stricter than the BP/MF random p99 |
| KEGG `cos_cut` | **0.844** | MedCPT random-background p95 (all 13,041 pairs over 162 pathways) |
| `kappa_cut` | **0.35** | DAVID Similarity Threshold default |
| Kappa universe `N` | `\|G\|` | Consistent with DAVID (user gene list, not the genome) |
| Candidate p-value upper bound | none | No pre-screening on marginal significance; original q recorded only |

---

## 6. Verification and Fallback

Run once before going live and confirm three things:

**① Per-stage throughput.** Record the funnel `candidate pool → passed semantics → passed kappa`. If the final count is 0, the problem is almost certainly at the kappa step (see below).

**② Whether the kappa threshold fits your N.** DAVID's 0.35 was calibrated at the scale of **whole-genome annotation**; this design's N is the DEG count (order of hundreds), and kappa's numeric distribution may differ substantially. If 0.35 yields zero output, calibrate once on your own data with random term pairs and use their p95 as a substitute, noting it in the methods. Conversely, if output is excessive (say more than half the candidates pass), 0.35 is too loose and can be raised to 0.5.

**③ The distribution of `n_new_genes`.** Pay particular attention to the share of terms with `n_new_genes == 0`. A high share does not require changing the gates, but the field must reach downstream.

**④ Output-file self-checks.** Three assertions should always hold:

```python
len(go_merged)   == 645 + len(go_rescued)
len(kegg_merged) ==  33 + len(kegg_rescued)
all(len(t["genes"]) == t["intersection_size"] for t in merged)
all(t["significant"] is False for t in rescued)      # rescue never flips significance
```

---

## 7. Implementation Pitfalls

| Pitfall | Handling |
|---|---|
| GO namespace naming | OBO parses out the full `biological_process`, not `BP`; mixing the two on either side **silently returns empty results** |
| Wang across namespaces | Undefined; partition first, then compute |
| KEGG species suffix | Must be stripped before embedding, otherwise all cosines inflate |
| Kappa's N | Use the DEG list, not the whole genome |
| Multi-species KEGG | Deduplicate by map number; `ath00010` and `osa00010` are the same pathway |
| KEGG ID prefix | Result files use `ko00940` (KO ortholog pathways); map to `map00940` when looking up MedCPT text — same final 5 digits |
| `source` field | GO side values are `BP`/`MF`/`CC` (**not** `biological_process`); Wang partitioning uses it directly. KEGG side is always `KEGG` |
| Semantics of `genes` | Already the hit DEGs (hits); do not confuse with all annotated genes — `term_size` is the term's total annotation count |
| Threshold binding | All three thresholds are bound to the current ontology version / embedding model / text construction; changing any one requires recalibration |

---

## 8. Methods Statement

> A two-step cascade screen is applied to statistically non-significant enrichment terms. Step 1 is based on semantic similarity: GO terms are scored with the Wang method (Wang et al., *Bioinformatics* 2007; GOSemSim implementation) within each namespace, keeping terms with similarity ≥ 0.70 to any significant term, a threshold taken from clusterProfiler `simplify()`'s default redundancy threshold. KEGG pathways have no ontology hierarchy, so MedCPT text embeddings of pathway names and descriptions are used with cosine similarity, thresholded at the 95th percentile of the random all-pairs background distribution over this organism's pathways (0.844); because the cosine distribution of this embedding space is highly compressed (random-pair median 0.682), a fixed threshold is not comparable without calibration. Step 2 is based on gene-level concordance: for terms surviving step 1, the kappa statistic used by DAVID Functional Annotation Clustering (Huang et al., *Genome Biol* 2007) measures chance-corrected agreement in gene membership between the candidate and its semantically anchored significant terms over the DEG list, keeping terms with κ > 0.35 (the DAVID default). Kappa's advantage over the raw overlap ratio is its correction for chance agreement, preventing large, broad terms from being misjudged as related merely by size. Retained terms are output together with their hit genes and with the subset of genes not covered by significant terms; the latter informs downstream theme weighting but does not gate selection. These terms are exploratory extensions of existing themes, require independent validation, and are not to be stated as standalone discoveries.

**References**

| Purpose | Source |
|---|---|
| Wang semantic similarity | Wang JZ, et al. *Bioinformatics* 2007;23(10):1274–81 |
| GOSemSim implementation | Yu G, et al. *Bioinformatics* 2010;26(7):976–78 |
| 0.70 redundancy threshold | clusterProfiler `simplify()` (Yu G, et al. *OMICS* 2012) |
| Random-background calibration idea | Supek F, et al. *PLOS ONE* 2011;6(7):e21800 (REVIGO) |
| Kappa clustering method | Huang DW, et al. *Genome Biol* 2007;8(9):R183 (DAVID) |
| MedCPT | Jin Q, et al. *Bioinformatics* 2023 (retrieval-oriented biomedical text encoder) |
