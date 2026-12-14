#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Stage 3 v2 (network-first refactor, plan-v2.txt): n input genes -> a directed,
per-edge evidence-cited regulatory network (the primary product); mechanism text is
narrated around the network.

Fundamental difference from v1 (roles inverted): in v1 the LLM wrote free text first
and relations.tsv was derived from the text; in v2 the network comes first -- each
structured edge cites evidence-graph IDs, local hard validation audits every edge,
and the final text narrates the network; text triples must be a subset of the
network's directed edges (violations trigger a retry).

Zero external TF databases (plan-v2 general principle): no PlantTFDB / PlantRegMap
FunTFBS / iGRN / species/tf_target/. All direction evidence comes from inside the
pipeline: annotation clues (kinase/substrate, ubiquitin ligase/substrate,
receptor-ligand, weak TF-family clues) + logFC sign combinations + PPI/shared-theme
undirected associations. Runs directly on any species and any reference-genome
namespace (no ID-mapping step).

Pipeline (five stages):
  00_evidence  build_evidence_graph normalizes all non-TF information into citable
               entries (EV-<gene>-<field> / EV-PPI / EV-THEME / CLUE-<n>); then
               mine_directional_clues mines direction clues for every undirected edge.
  01_generator Generator schema v2 "edges first, then prose": {edges:[{source,target,
               relation,evidence[IDs],hedged,rationale}], draft_passage};
               edges without evidence citations are rejected and retried at the validator layer.
  02_review    The Reviewer's evidence-disjoint principle is kept, now auditing edges
               (per-edge pass/revise + revision, downgrades only, no upgrades); then local
               hard validation enforce_edges applies five rules (foreign gene / phantom
               citation / sign conflict / direction without clue / missing source flag)
               forcing downgrade to undirected with an issue tag.
  03_final     assemble_network cross-batch dedup / conflict adjudication / S0-S3 internal
               evidence grading -> directed_network.tsv + network_summary.json;
               the Narrator narrates per network module (validator checks triples ⊆ edges).
  04_global    with --global-synthesis, one Pass 2 global narrative from deterministic
               module summaries.

Kept from v1: the full expression-direction extension (load_expression / R6 /
expression_audit), call_json_llm infrastructure, the Reviewer evidence-disjoint
design, the --deg-table CLI family, relations.tsv (as a claims-perspective
comparison output).

Schema: ``gene-regulatory-network-v2``.

2026-11 literature-stage upgrade (source tests in old-agents/Mechanism_Agent.bak-20261110):
  * Retrieval: ladder-hit pool ∪ bare-symbol (no-species) pool merged unconditionally
    (via_bare_symbol traces it); same-symbol ortholog papers from other species enter
    the pool; duplicate papers in the pool are merged -- same PMID/DOI across sources
    are consolidated + preprint->published-version merge (PPR/preprint-platform DOI vs
    published version title word-set containment >= 0.6 keeps only the published version);
  * Filtering: five booleans -> seven booleans: homolog_match (homologs admitted)
    + is_review (reviews vetoed) + phenotype_other (papers unrelated to the main
    phenotype vetoed, e.g. branching angle/plant height), annotation_match tightened
    to "this gene's specific experimental results", payload carries gene_symbol;
  * Phenotype-relation classification phenotype_relation: direct (studies the target
    phenotype directly, e.g. sclerotinia rot) / indirect (same phenotype class,
    sclerotinia rot = fungal disease -> only other fungal diseases count) / none (pure
    mechanism / hormone-development / abiotic stress / different pathogen type, never
    selected); labels ship with the selected papers;
  * Symbols: gene id -> symbol three-tier resolution chain covering 307-table ∪ crop
    table = 317 species (local gene-info / zs11 special case -> online
    mygene[uid loop-back]/uniprot/kegg; symbols pass strict locus-echo/protein-name
    validation).
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import html
import json
import os
import random
import re
import shutil
import statistics
import threading
import time
import xml.etree.ElementTree as ET
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Tuple

import requests

PROJECT_ROOT = Path(__file__).resolve().parent.parent.parent  # aego-agent/main (where .env lives)
SCHEMA_VERSION = "gene-regulatory-network-v2"

# Reorganized output layout (mirrors main/agents/'s <Agent>/<stage>): inputs prefer the new
# layout, falling back to the old directory names (evidence_agent/ etc.); output_name from
# either layout generation can be analyzed directly.
_INPUT_DIRS = {
    # Candidate order: current new layout -> pre-reorganization old numbered layout -> flat old directory names (old runs still analyzable)
    "evidence": ("BioTheme_Agent/5_Evidence_map", "BioTheme_Agent/4_Evidence_map",
                 "GenePrioritizer_Agent/2_Evidence_map", "evidence_agent"),
    "ppi": ("GenePrioritizer_Agent/1_Gene_PPI",
            "GenePrioritizer_Agent/3_Gene_PPI", "evidence_agent/ppi_api"),
    "rank": ("GenePrioritizer_Agent/2_Gene_evidence",
             "GenePrioritizer_Agent/4_Gene_evidence", "geneprioritizer_agent"),
    "rank_csv": ("GenePrioritizer_Agent/3_Gene_Rank",
                 "GenePrioritizer_Agent/5_Gene_Rank", "gene_rank_agent"),
    "themes": ("BioTheme_Agent/3_Themebuild", "BioTheme_Agent/2_Themebuild", "thememiner_agent"),
}


def resolve_input(output_base: Path, key: str, filename: str = "") -> Path:
    """Resolve input paths "new layout first, old names as fallback"; when nothing exists,
    return the new-layout path (so the error message points there)."""
    candidates = [output_base / rel / filename for rel in _INPUT_DIRS[key]]
    return next((c for c in candidates if c.exists()), candidates[0])


def load_env_file(path: Path) -> None:
    """Inject key/value pairs from a .env file into the process environment (real environment
    variables already set take precedence, not overwritten).

    Prefers python-dotenv (same dependency as the run_* driver scripts under main/); falls back
    to a built-in mini parser when it is not installed: skips blank lines and # comments, strips
    paired quotes around KEY=VALUE."""
    if not path.exists():
        return
    try:
        from dotenv import load_dotenv  # type: ignore
        load_dotenv(path, override=False)
        return
    except ImportError:
        pass
    for line in path.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line or line.startswith("#") or "=" not in line:
            continue
        key, _, value = line.partition("=")
        key, value = key.strip(), value.strip().strip("'\"")
        if key and key not in os.environ:
            os.environ[key] = value


# Sole source of LLM configuration: process environment variables / GLM_* from main/.env
# (no more hardcoded URLs, keys, or model names in source). Priority: explicit CLI args >
# process environment variables > main/.env.
load_env_file(PROJECT_ROOT / ".env")
DEFAULT_API_URL = os.environ.get("GLM_BASE_URL", "")
DEFAULT_API_KEY = os.environ.get("GLM_API_KEY", "")
DEFAULT_MODEL = os.environ.get("GLM_MODEL_NAME", "")

# Token-budget-conscious field truncation (plan §8.1): the poor-information
# Generator gets less text per field than the rich-evidence Reviewer.
GEN_FIELD_CHARS = 400
REV_FIELD_CHARS = 400
# Cap on in-batch gene-pair evidence sent to either LLM (PPI pairs kept first,
# then strongest shared-theme pairs). C(10,2)=45 untrimmed pairs were a major
# contributor to the ~40KB reviewer payload that triggered GLM empty responses.
DEFAULT_PAIR_EVIDENCE_MAX = 15

EFFECT_DIRECTIONS = {"positive", "negative", "unclear"}
CONFIDENCE_LEVELS = {"high", "medium", "low"}
RELATION_TYPES = {
    "transcriptional_regulation",
    "post_translational_modification",
    "complex_component",
    "shared_pathway_action",
    "unknown",
}
RELATION_DIRECTIONS = {"source_to_target", "undirected"}
EFFECT_SIGNS = {"activation", "repression", "unclear"}
VERDICTS = {"approved", "revised", "rejected", "insufficient_evidence"}
EVIDENCE_LEVELS = {"E1", "E2", "E3", "E0"}
# Higher rank == stronger evidence. Used for "keep stronger evidence" merges.
E_RANK = {"E1": 3, "E2": 2, "E3": 1, "E0": 0}

# Expression-direction extension (plan.txt §2.2): per-gene DEG aggregation
# states, and the directional-verb regexes for the local claim audit (§2.6).
EXPR_STATUS_ORDER = ["consistent_up", "consistent_down",
                     "partial", "conflicting", "missing"]
DIRECTIONAL_POS = r"\b(activat|induc|upregulat|promot|enhanc)"
DIRECTIONAL_NEG = r"\b(repress|inhibit|downregulat|suppress)"

# --------------------------------------------------------------------------- #
# Core enums for plan-v2 steps 4-7: the relation set of network edges, the verb->relation
# text classification table (for narration validation), and each relation's regulator-flag
# requirement on its source gene.
# --------------------------------------------------------------------------- #
RELATION_ENUM = ["activate", "repress", "phosphorylate", "ubiquitinate", "undirected"]
DIRECTIONAL_RELATIONS = {"activate", "repress", "phosphorylate", "ubiquitinate"}
# Text verb -> relation class (used when the Narrator validates "triples ⊆ network edges" to
# classify verbs; a verb stem belongs to exactly one class, and verbs matching no pattern do
# not form directional triples).
RELATION_VERB_PATTERNS: Dict[str, List[str]] = {
    "activate": [r"\bactivat", r"\binduc", r"\bupregulat", r"\bpromot", r"\benhanc"],
    "repress": [r"\brepress", r"\binhibit", r"\bdownregulat", r"\bsuppress"],
    "phosphorylate": [r"\bphosphorylat", r"\bdephosphorylat"],
    "ubiquitinate": [r"\bubiquitinat", r"\bubiquitylat"],
}
RELATION_VERB_RE = {rel: re.compile("|".join(pats), re.IGNORECASE)
                    for rel, pats in RELATION_VERB_PATTERNS.items()}
RELATION_SUMMARY_VERB = {"activate": "activates", "repress": "represses",
                         "phosphorylate": "phosphorylates",
                         "ubiquitinate": "ubiquitinates",
                         "undirected": "associated with"}
# Each relation's regulator-flag requirement on the source gene (the v2-internalized R4:
# transcription direction requires a dna_binding_tf clue, phosphorylation requires
# kinase/phosphatase, ubiquitination requires a ligase).
RELATION_SOURCE_FLAGS: Dict[str, Tuple[str, ...]] = {
    "activate": ("dna_binding_tf",),
    "repress": ("dna_binding_tf",),
    "phosphorylate": ("protein_kinase", "phosphatase"),
    "ubiquitinate": ("ubiquitin_ligase",),
}
# Counterpart annotation patterns for direction-clue mining in plan-v2 step 3 (the source side
# is judged by the flags in REGULATOR_PATTERNS; the counterpart must hit the corresponding
# substrate/response pattern for a complete clue).
CLUE_SUBSTRATE_RE = {
    "phosphorylate": re.compile(r"phosphorylat|dephosphorylat|kinase activity", re.IGNORECASE),
    "ubiquitinate": re.compile(r"ubiquitinat|ubiquitylat|proteasome|proteolytic|protein catabolic", re.IGNORECASE),
    "signal": re.compile(r"response to \w*\s*hormone|auxin|ethylene|jasmonat|salicylic|abscisic|gibberell|brassinosteroid|cytokinin|strigolactone", re.IGNORECASE),
    "transcriptional": re.compile(r"regulation of transcription|DNA-templated transcription|transcription by RNA polymerase|nucleic acid binding transcription", re.IGNORECASE),
}
# Source flag of signal clues (receptor/hormone component -> downstream response gene).
CLUE_SIGNAL_SOURCE_FLAGS = ("hormone_signaling",)

# Deterministic regulator-flag detection (plan §4.2). The data carries GO term
# *names* (no GO IDs), so these are keyword patterns over the combined
# Function/Family/Domains/Gene-Ontology text.
REGULATOR_PATTERNS: Dict[str, List[str]] = {
    "dna_binding_tf": [
        r"\b(myb|wrky|nac|bhlh|ap2|erf|bzip|hsf|tcp|dof|gz|gata)\b",
        r"transcription\s*factor",
        r"dna[-\s]?binding",
        r"sequence[-\s]?specific\s*dna",
    ],
    "protein_kinase": [
        r"protein\s*kinase",
        r"kinase\s+domain",
        r"\bser[/ ]?thr(eonine)?\s*kinase",
        r"receptor\s*kinase",
    ],
    "phosphatase": [r"phosphatase"],
    "ubiquitin_ligase": [
        r"\bf[-\s]?box",
        r"\bring\s*(finger|type|domain)?",
        r"\bu[-\s]?box",
        r"ubiquitin[-\s]?protein\s*ligase",
        r"\be3\s+ligase",
    ],
    "chromatin_modifier": [
        r"chromatin",
        r"histone\s*(acetyl|methyl|deacetyl)",
        r"\bchromodomain",
        r"\bromodomain",
    ],
    "hormone_signaling": [
        r"\bauxin", r"\babscisic", r"\baba\b", r"ethylene", r"jasmonat",
        r"salicylic", r"gibberell", r"brassinosteroid", r"cytokinin",
        r"strigolactone", r"response\s+to\s+\w*\s*hormone",
    ],
}

# plan-v2 step 4: Generator schema v2 "edges first, prose later" -- outputs structured edges
# instead of free paragraphs; every edge must cite evidence-graph IDs, and directional edges
# are only allowed on gene pairs with annotation clues.
GENERATOR_SYSTEM = """You are a plant molecular biology regulatory-network builder.

You receive an experimental background (including the phenotype under study)
and, for a set of genes:
- the function of each gene (its Function annotation text) and its mapped theme;
- the qualitative expression direction of each gene (up/down), when available;
- the local evidence graph: predicted PPI pairs (computational, with score) and
  shared-theme pairs, each carrying stable evidence IDs (EV-...);
- mined directional clues (CLUE-...): for some pairs the pipeline has extracted
  annotation evidence suggesting a regulatory direction (e.g. a kinase on one
  side and a phosphorylation-related annotation on the other). Each clue states
  the suggested relation, the suggested source->target orientation, and cites
  its evidence.

Your task: hypothesize a DIRECTED regulatory network among these genes as a
JSON list of edges, then write a short draft passage narrating it.

Hard constraints:
- Every edge connects two genes from the supplied set; mention no other genes.
- A DIRECTIONAL edge (relation activate/repress/phosphorylate/ubiquitinate) is
  allowed ONLY for a pair that has at least one clue with independent=true
  (annotation-based). Follow the clue's relation and source->target orientation.
- Every edge MUST cite at least one valid evidence ID (a CLUE-... ID and/or
  EV-... IDs). An edge with no evidence citation is invalid.
- For activate/repress edges the expression directions must be consistent:
  both up (or both down) -> activate; one up one down -> repress. If either
  gene has usable_for_direction=false or status "conflicting"/"missing", do NOT
  assert activate/repress for that pair -- use "undirected".
- Pairs without an independent clue may only be given relation "undirected".
- Rank priority: each gene entry carries "rra_rank" -- its overall priority
  in this analysis (1 = highest). Anchor the network on the lowest-rank
  genes: they must be the central hubs with the most connections. When
  choosing which pairs to connect, prefer pairs whose genes have lower
  rra_rank; genes with high rra_rank belong at the periphery.
- PPI edges are computational predictions: never call them experimental.
- Literature summaries: a gene entry may carry "literature_summary" (an LLM
  summary of PubMed/Europe PMC/OpenAlex/Crossref abstracts for that gene) with the citable
  evidence ID "EV-LIT-<gene>". You MAY cite an EV-LIT-... ID as additional
  evidence for an UNDIRECTED edge or to support a rationale, attributing it as
  "reported in the literature". Literature alone NEVER justifies direction: a
  DIRECTIONAL edge still requires an independent CLUE-... citation for that
  pair among the edge's evidence IDs.
- Do not cite external pathways, orthologs, other species' genes, or any
  reference not supplied in the payload.

Return ONLY valid JSON with EXACTLY these keys (do not rename them):
{"edges": [{"source": "<gene_id>", "target": "<gene_id>",
            "relation": "activate|repress|phosphorylate|ubiquitinate|undirected",
            "evidence": ["<CLUE-... or EV-... id>", "..."],
            "hedged": true,
            "one_line_rationale": "<short reason>"}],
 "draft_passage": "<short English draft narrating the network>"}"""


def generator_system() -> str:
    """The v2 Generator system prompt has a single fixed version (expression direction is
    internalized into its constraints)."""
    return GENERATOR_SYSTEM

# plan-v2 step 5: Reviewer v2 audits edges (evidence-disjoint principle kept -- it still sees
# the annotation face the Generator never saw); downgrades only, no upgrades or new edges.
REVIEWER_SYSTEM_BASE = """You are an independent auditor of a hypothesized gene
regulatory network. You receive: (a) the experimental background, (b) for each
gene, the annotation classes the network builder did NOT see -- Gene Ontology
terms, protein Family, Domains, Subcellular location, Planteome trait terms,
KEGG pathway -- plus regulator flags derived from those fields, and (c) a draft
edge list produced by another model that saw ONLY each gene's Function text,
its themes, the predicted PPI/shared-theme pairs and the mined directional
clues. The audit must therefore rely on this independent annotation evidence.

Audit EVERY edge in the draft:
- "pass" if the relation and its orientation are supported by the annotations;
- "revise" if the relation is wrong, overstated, or unsupported -- then correct
  it: downgrade the relation to "undirected", set "hedged" to true, or trim
  invalid evidence citations.

You may NOT add new gene pairs, may NOT turn an undirected edge into a
directional one, and may NOT change an edge's genes. Only fix or remove.

Rules:
- R1 A phenotype/causation reading must be supported by the gene's GO terms,
  Planteome trait terms, or KEGG pathway; otherwise the edge rationale must stay
  hypothetical ("may contribute to"), never "confers resistance".
- R2 A directional edge must be plausible in the annotation evidence: a shared
  KEGG pathway, complementary GO molecular functions, consistent subcellular
  locations, or domain-level support (e.g. a kinase domain paired with a
  phosphorylation-related term). If the annotations give no such support,
  revise the edge to "undirected".
- R3 PPI pairs in the draft are computational predictions. You have NO
  interaction data: do not confirm or deny the prediction itself -- only check
  whether the two genes' annotations make the association plausible. Never let
  an edge be described as experimentally validated.
- R4 A directional edge requires the SOURCE gene to carry the matching regulator
  flag: activate/repress -> dna_binding_tf; phosphorylate -> protein_kinase or
  phosphatase; ubiquitinate -> ubiquitin_ligase. Otherwise revise to
  "undirected".
- R5 Never introduce a gene, pathway, phenotype, or reference not supplied.
"""

# plan.txt §2.5 (kept in v2): expression-direction consistency R6, constraining only
# transcription-level edges.
REVIEWER_RULE_R6 = """- R6 (expression-direction consistency)
  For any edge asserting that gene A activates gene B: both A and B must have
  usable_for_direction = true and A.direction must equal B.direction. For any
  edge asserting A represses B: both must have usable_for_direction = true and
  A.direction must differ from B.direction. If either gene has expr_status
  "conflicting", usable_for_direction = false, or a low expression_level
  (low baseMean), revise the edge to "undirected" and flag issue
  "expression_conflicting".
  R6 applies ONLY to activate/repress edges. phosphorylate/ubiquitinate edges
  (protein-level action) are NOT constrained by mRNA-level log2FC.
"""

REVIEWER_RETURN_SPEC = """Return ONLY valid JSON with EXACTLY these keys and key names (do not rename them):
{"edges": [{"source": "<gene_id>", "target": "<gene_id>",
            "relation": "activate|repress|phosphorylate|ubiquitinate|undirected",
            "evidence": ["<kept evidence IDs>"],
            "hedged": true,
            "verdict": "pass|revise",
            "revision": "<what you changed, or why; empty string if pass>",
            "issues": ["<rule violated if any, e.g. R4>"]}],
 "review_notes": "<one short overall comment>"}"""


def reviewer_system(expression_enabled: bool) -> str:
    """Without DEG data R6 is not injected; with DEG data it is appended (v2 keeps a single
    fixed prompt structure)."""
    if not expression_enabled:
        return REVIEWER_SYSTEM_BASE + "\n" + REVIEWER_RETURN_SPEC
    return REVIEWER_SYSTEM_BASE + "\n" + REVIEWER_RULE_R6 + "\n" + REVIEWER_RETURN_SPEC


# plan-v2 step 7: Narrator -- takes the final network (edges + tiers + evidence) and writes
# mechanism passages per module.
# The validator checks at the retry layer that "text triples ⊆ network directed edges";
# violations are rejected and retried.
NARRATOR_SYSTEM = """You are a plant molecular biology mechanism writer. You receive the FINAL,
audited regulatory network for one module of genes -- each edge with its
relation, evidence tier (S0-S3) and evidence -- plus each gene's function text
and expression direction, and the experimental background. Write ONE English
passage (1-3 paragraphs) narrating this module's mechanism: how the edges chain
together, which genes sit upstream, and how the module plausibly contributes to
the phenotype.

Hard constraints:
- Every directional statement must correspond to a supplied edge: write
  "A activates B" ONLY if an edge A->B with relation=activate exists. NEVER
  invent a direction, a pair, or a relation.
- S1-tier edges must be hedged ("may activate", "is predicted to"); S2/S3-tier
  edges may be stated plainly; S0 (undirected) edges may only be described as
  associations ("interacts with", "co-expressed with", "shares a theme with").
- Edges with "edge_class": "rank_guidance" are structural guidance edges added
  programmatically to keep the top-ranked genes central; they carry NO evidence
  support. Do not attribute mechanisms, co-function, or shared biology to them:
  all mechanistic reasoning must rest on "evidence_backed" edges. When such a
  connection is mentioned at all, present it as a topology-maintaining link
  (e.g. "connected to keep the top-ranked gene central"), not as an observed
  association.
- Mention ONLY gene IDs from the supplied module.
- If the payload contains "corrections_required", your previous draft asserted
  directed pairs that are NOT network edges -- fix exactly those statements
  (reverse them to match an existing edge, or restate them as associations).
- Keep phenotype causation hypothetical ("may contribute to").
- Literature background: gene entries may carry "literature_summary" with
  PMIDs. You may use these published findings as background context and
  attribute them by PMID, but phrase them passively or as reported background
  ("X has been reported to be induced under low oxygen", "Y is described in
  the literature as ..."); an ACTIVE directional statement ("A activates B")
  is only allowed for a supplied network edge. Never present a literature
  finding as an edge of this network.
- Do not cite external pathways or other species' genes.

Return ONLY valid JSON with EXACTLY this key (do not rename it):
{"module_passage": "<your English passage, may contain newlines>"}"""

# plan-v2 step 7: Pass 2 global synthesis -- the input is only deterministic module summaries
# (not full text), so scale scales with the number of modules, not genes.
GLOBAL_SYNTH_SYSTEM = """You are a plant regulatory-network synthesis writer. You receive
deterministic per-module summaries (member genes, edge counts, evidence tiers,
hubs, themes) of the FINAL audited regulatory network for one experiment. Write
ONE English narrative (2-4 paragraphs) describing how the modules relate:
which modules/hubs act upstream, where pathways converge, any feed-forward
patterns, and how the network jointly explains the phenotype. Mention ONLY gene
IDs that appear in the supplied summaries; do not invent interactions that the
summaries do not state, and keep each claim's evidence-tier wording (S3/S2
plain, S1 hedged). Summaries may carry "n_rank_guidance": the count of
structural guidance edges inserted to keep top-ranked genes central (no
evidence support) -- treat them as topological scaffolding, never as
mechanistic evidence.
Return ONLY valid JSON with EXACTLY this key: {"global_narrative": "<passage>"}"""

# Literature extension: per gene, four-source retrieval (Europe PMC / PubMed / OpenAlex /
# Crossref, merged and deduplicated) by gene ID (falling back to symbol + species),
# summarized by the LLM -> EV-LIT-<gene> evidence (visible to Generator/Narrator; the
# Reviewer stays evidence-disjoint and never sees the literature; directional edges still
# require internal independent clues -- literature only supports undirected associations).
LITERATURE_SYSTEM = """You are a plant molecular biology literature analyst. You receive ONE gene:
its gene_id, its organism, a short annotation snippet, and up to five papers
(title, truncated abstract, year, PMID) retrieved from Europe PMC / PubMed /
OpenAlex / Crossref by
searching the gene ID (or its symbol plus organism). Summarize what the
published literature reports about THIS gene.

Return ONLY valid JSON with EXACTLY these keys (do not rename them):
{"gene_id": "<the supplied gene_id, unchanged>",
 "summary": "<English, <=150 words: the gene's reported molecular function,
   regulation, and experimentally observed roles; empty string if none of the
   papers is actually about this gene>",
 "regulatory_findings": ["<one short sentence per reported regulatory
   relationship or mechanism involving this gene, PMID in brackets>"],
 "phenotype_relevance": "<one sentence linking the gene to the experiment's
   phenotype context, or 'unknown'>",
 "pmids": ["<PMIDs the statements rest on>"]}

Rules:
- Base every statement ONLY on the supplied titles/abstracts; do not add
  functions or interactions from outside knowledge.
- If the papers are not about this gene (ID collision, wrong species), say so
  briefly in "summary" and return an empty "pmids" list.
"""
# Literature filtering (LLM): the retrieval layer recalls only by the gene itself (no
# phenotype constraint), and the bare-symbol (no-species) pool is merged unconditionally --
# same-symbol ortholog papers from other species enter this way; phenotype and homolog
# judgment happens in this layer -- the whole retrieval pool is handed to the LLM, which
# judges each paper on the seven booleans (gene annotation / homolog match / GO+KEGG
# relevance + phenotype conditional rules (phenotype_discussed/phenotype_match +
# is_review/phenotype_other vetoes)); only papers that pass
# proceed to summarization and mechanism generation.
LIT_FILTER_SYSTEM = """You are a plant molecular biology literature relevance filter.
You receive ONE gene: its gene_id, its gene_symbol, its Function annotation, its Gene
Ontology (GO) terms and its KEGG pathway annotation (any of these may be empty), the
phenotype context of the current experiment, and a list of candidate papers (title,
truncated abstract, year, PMID) retrieved by searching the gene ID or its symbol
(possibly without a species constraint, so papers on the same-symbol gene of OTHER
species may appear). Decide for EACH paper whether it is genuinely useful for
mechanism inference of THIS gene.

Judge SEVEN booleans plus ONE categorical field per paper:
- "annotation_match": the paper reports specific experimental/functional results
  about THIS gene (same species, same symbol or gene ID) -- mere topical consistency
  with the gene's Function annotation, or appearance inside a family-wide survey,
  does NOT qualify;
- "homolog_match": the paper's MAIN SUBJECT is an ortholog/homolog of this gene in
  another species -- same gene symbol (e.g. Arabidopsis WRKY40 for BnaWRKY40) or
  explicitly stated orthology -- and it is studied in depth, not merely mentioned in
  passing. Set true only when the homolog's function/regulation findings could
  reasonably transfer to this gene;
- "gokegg_match": the abstract mentions functions, biological processes or pathways
  consistent with the gene's GO terms or KEGG pathway annotation (for a homolog paper,
  judge against the homologized annotation -- homologs conserve function). If the gene
  has NO GO/KEGG annotation supplied, judge against the Function annotation instead;
- "phenotype_discussed": the abstract discusses the experiment's phenotype context
  (the traits/stresses listed in "phenotype_terms") at all;
- "phenotype_match": the abstract links this gene (or its homolog, for a homolog
  paper) to that phenotype context;
- "phenotype_other": the paper's MAIN experimental phenotype/trait is clearly a
  different, UNRELATED agronomic trait (e.g. the experiment studies Sclerotinia
  resistance but the paper studies branching angle, plant height, flowering time,
  fruit quality, nitrogen use ...). Set false for pure molecular-mechanism papers
  and for papers on other diseases/stresses;
- "is_review": the paper is a review/survey/meta-analysis of a gene family or field
  (typical signals: "review", "research progress", "advances in", "genome-wide
  identification of the ... family" in title/abstract) with no new primary
  experimental data;
- "phenotype_relation": classify the paper's connection to the experiment's phenotype
  context (the traits/stresses in "phenotype_terms") by PHENOTYPE KIND as EXACTLY
  one of:
  "direct"   -- the paper studies or links this gene (or its homolog) to the target
                phenotype itself (e.g. Sclerotinia sclerotiorum / stem rot
                resistance when those are the phenotype terms);
  "indirect" -- the paper's MAIN experimental phenotype is a SIMILAR phenotype of
                the SAME KIND as the target: first determine the kind of the target
                phenotype from "phenotype_terms" (e.g. Sclerotinia stem rot is a
                FUNGAL disease), then accept only phenotypes of that same kind
                (other fungal-pathogen diseases: Botrytis gray mold, Fusarium wilt/
                rot, Alternaria, Sclerotium, powdery mildew, rust, ...). A viral or
                bacterial disease, an abiotic stress (cold/drought/salt/heavy
                metal), or a hormone/developmental phenotype (ethylene or auxin
                biosynthesis, senescence, flowering, trichome ...) is NOT the same
                kind even when defense-adjacent -- classify it "none";
  "none"     -- everything else: pure molecular mechanism (binding, expression
                regulation, protein complexes, protein stability ...), hormone/
                developmental phenotypes, abiotic stresses, or diseases of a
                different pathogen kind than the target.

Selection rule (apply exactly, per paper):
- The paper qualifies on the gene dimension when "annotation_match" OR
  "homolog_match" is true.
- The paper is selected ONLY when ALL of the following hold:
  (a) the gene dimension is true;
  (b) "gokegg_match" is true;
  (c) "is_review" is false;
  (d) "phenotype_other" is false;
  (e) "phenotype_relation" is "direct" OR "indirect" -- a "none" paper (pure
      mechanism, hormone/developmental phenotype, or a different-KIND disease/
      stress) is NOT selected, no matter how deep its mechanistic insight;
  (f) "phenotype_discussed" is false OR "phenotype_match" is true.

Return ONLY valid JSON with EXACTLY this key (do not rename it):
{"verdicts": [{"pmid": "<the paper's identifier, unchanged>",
               "annotation_match": true, "homolog_match": false,
               "gokegg_match": true, "phenotype_discussed": false,
               "phenotype_match": false, "phenotype_other": false,
               "is_review": false, "phenotype_relation": "direct",
               "reason": "<one short clause>"}]}
One verdict object per supplied paper, same order, nothing else.
"""
EUROPE_PMC_SEARCH_URL = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"
NCBI_ESEARCH_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
NCBI_EFETCH_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
OPENALEX_SEARCH_URL = "https://api.openalex.org/works"
CROSSREF_SEARCH_URL = "https://api.crossref.org/works"
LIT_ABSTRACT_CHARS = 1200      # per-paper abstract truncation into filter/summary payloads
LIT_SUMMARY_MAX_WORDS = 150
LIT_EV_TEXT_CHARS = 600        # EV-LIT evidence entry text truncation
LIT_HTTP_TIMEOUT = 30
LIT_NCBI_MIN_INTERVAL = 0.4    # NCBI rate limit without api_key: 3 req/s
LIT_POOL_HARD_CAP = 50         # retrieval safety cap (no artificial paper count, only guards against pathological pools blowing up payloads)
LIT_FILTER_CHUNK = 6           # papers per LLM filter call (batched)
LIT_CACHE_HARD_CAP = 60        # max cached papers per gene (slightly above the retrieval pool cap)
LIT_USER_AGENT = "mechanism-generator-literature/2.0"
LIT_GET_MAX_TRIES = 6          # total HTTP attempts per request (selector-style 429/backoff retries)
LIT_CROSSREF_ROWS = 200        # Crossref rows per page (measured: 200 ≈ 2.3s reliable; 400+ slows to 60s)
LIT_OPENALEX_MAX_PAGES = 5     # OpenAlex cursor pagination cap (200 per page; usually 1 page within pool_cap)
# Retrieval source generations: 4 = selector (00.literature_selector.py)-style HTTP layer
# (thread-local Session + differentiated 4xx/429 retries) + OpenAlex cursor pagination/400
# downgrade + Crossref rows=200
# + enhanced PubMed parsing (ArticleDate/journal/DOI in three places) + complementary missing
# fields on dedup.
# 6 = retrieval decoupled from phenotype: queries no longer AND phenotype OR groups (recall
# everything for the gene itself first; phenotype relevance is judged by the LLM filter
# layer); old caches must be re-checked entirely.
# 7 = bare symbols merged unconditionally (ladder-hit pool ∪ bare-symbol no-species pool,
# via_bare_symbol traces it)
# + homolog filtering fifth boolean homolog_match (same-symbol ortholog evidence from other
# species admitted)
# + sixth/seventh booleans is_review/phenotype_other (reviews and papers unrelated to the
# main phenotype vetoed)
# + 317 species
# 8 = seven-boolean filtering: is_review (reviews vetoed) + phenotype_other (papers whose
# main phenotype is unrelated to the experimental phenotype vetoed, e.g. branching angle /
# plant height / flowering time) + annotation_match tightened
# to "this gene's specific experimental results" (family reviews no longer count as
# annotation matches).
# 9 = phenotype_relation classification (direct/indirect/none).
# 10 = same-phenotype-class requirement: indirect is limited to phenotypes of the same class
# as the target (sclerotinia rot = fungal disease -> only other fungal diseases count);
# relation=none (pure mechanism / hormone-development / abiotic stress / different pathogen
# type) is never selected; old caches without this field are re-filtered.
# 11 = retrieval-layer duplicate merging: pool merging now uses cross-source dedup keys
# (same PMID/DOI consolidated; EPMC
# PPR records and OpenAlex DOI entries no longer double-counted) + preprint->published merge
# (title word-set containment >= 0.6 with matching year keeps only the published version);
# old pools containing duplicates must be re-retrieved.
# gene id->symbol resolution chain (local gene-info/zs11 -> online mygene/uniprot/kegg);
# old caches (four-boolean judgments / no bare-symbol pool) must be re-checked entirely.
LIT_CACHE_SCHEMA = 11


# --------------------------------------------------------------------------- #
# Stable helpers (kept from the previous script; verified against the data).
# --------------------------------------------------------------------------- #
def log(message: str) -> None:
    print(f"[{time.strftime('%Y-%m-%d %H:%M:%S')}] {message}", flush=True)


def load_json(path: Path) -> Any:
    with path.open("r", encoding="utf-8") as handle:
        return json.load(handle)


def write_json(path: Path, value: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="\n") as handle:
        json.dump(value, handle, ensure_ascii=False, indent=2, sort_keys=True)
        handle.write("\n")


def clean_text(value: Any) -> str:
    if value is None:
        return ""
    text = str(value).strip()
    return "" if text.lower() in {"", "none", "null", "nan"} else re.sub(r"\s+", " ", text)


def clamp01(value: Any) -> float:
    try:
        return max(0.0, min(1.0, float(value)))
    except (TypeError, ValueError):
        return 0.0


def truncate(value: Any, limit: int) -> str:
    text = clean_text(value)
    return text if len(text) <= limit else text[:limit] + " [truncated]"


def theme_sort_key(theme_id: str):
    return (0, int(theme_id)) if str(theme_id).isdigit() else (1, str(theme_id))


def annotation_index(path: Path) -> Dict[str, dict]:
    raw = load_json(path)
    if isinstance(raw, list):
        rows = raw
    elif isinstance(raw, dict) and isinstance(raw.get("Gene ID"), dict):
        rows = [{field: values.get(index) for field, values in raw.items() if isinstance(values, dict)} for index in raw["Gene ID"]]
    elif isinstance(raw, dict):
        rows = [{"Gene ID": gene_id, **row} for gene_id, row in raw.items() if isinstance(row, dict)]
    else:
        raise ValueError(f"Unsupported annotation format: {path}")
    result = {}
    for row in rows:
        gene_id = clean_text(row.get("Gene ID", row.get("gene_id", "")))
        if gene_id:
            result[gene_id] = row
    return result


def theme_index(path: Path) -> Dict[str, dict]:
    result = {}
    for row in load_json(path):
        theme_id = clean_text(row.get("module_id", row.get("theme_id", "")))
        if theme_id:
            result[theme_id] = {
                "theme_id": theme_id,
                "theme_name": clean_text(row.get("theme_name", "")),
                "definition": clean_text(row.get("theme_description", row.get("definition", ""))),
            }
    return result


def mapping_index(path: Path) -> Dict[str, Dict[str, dict]]:
    raw = load_json(path)
    rows = raw.get("genes", raw) if isinstance(raw, dict) else raw
    result: Dict[str, Dict[str, dict]] = {}
    for row in rows:
        gene_id = clean_text(row.get("Gene ID", row.get("gene_id", "")))
        if not gene_id:
            continue
        by_theme = result.setdefault(gene_id, {})
        for match in row.get("matches", []):
            theme_id = clean_text(match.get("theme_id", ""))
            if not theme_id:
                continue
            candidate = {
                "confidence": clamp01(match.get("confidence", 0)),
                "mapping_source": normalize_mapping_source(clean_text(match.get("mapping_source", ""))),
                "semantic_score": match.get("semantic_score"),
            }
            if theme_id not in by_theme or candidate["confidence"] > by_theme[theme_id]["confidence"]:
                by_theme[theme_id] = candidate
    return result


def load_theme_confidence(path: Path) -> Dict[str, float]:
    """evidence theme_gene_pairs.json -> {theme_id: theme_confidence}."""
    if not Path(path).exists():
        return {}
    raw = load_json(path)
    items = raw if isinstance(raw, list) else raw.get("themes", [])
    out: Dict[str, float] = {}
    for t in items:
        tid = clean_text(t.get("theme_id", ""))
        if tid:
            try:
                out[tid] = float(t.get("theme_confidence", 0.0) or 0.0)
            except (TypeError, ValueError):
                out[tid] = 0.0
    return out


def reduce_mappings_to_top_conf(mappings: Dict[str, Dict[str, dict]],
                                theme_conf: Dict[str, float]) -> Dict[str, Dict[str, dict]]:
    """Keep only the theme with the highest evidence theme_confidence per gene.

    tie-break: when theme_confidence ties, take the higher gene-theme mapping confidence.
    Without theme_confidence info, return unchanged (keep all themes)."""
    if not theme_conf:
        return mappings
    reduced: Dict[str, Dict[str, dict]] = {}
    for gid, by_theme in mappings.items():
        if not by_theme:
            continue
        best_tid = max(
            by_theme,
            key=lambda t: (theme_conf.get(t, -1.0), by_theme[t].get("confidence", 0.0)),
        )
        reduced[gid] = {best_tid: by_theme[best_tid]}
    return reduced


def parse_rank_entries(path: Path) -> List[dict]:
    raw = load_json(path)
    return raw.get("ranking", raw) if isinstance(raw, dict) else raw


def parse_rank_csv(path: Path) -> List[str]:
    """Read 5_Gene_Rank/scheme_3/stage2_final_ranking.csv, return gene_ids sorted ascending by the rank column."""
    with path.open(newline="", encoding="utf-8-sig") as fh:
        rows = [row for row in csv.DictReader(fh) if clean_text(row.get("gene_id"))]
    rows.sort(key=lambda r: (float(r.get("rank") or 1e9), clean_text(r.get("gene_id"))))
    return [clean_text(r["gene_id"]) for r in rows]


def extract_json(text: str) -> dict:
    content = text.strip()
    fenced = re.search(r"```(?:json)?\s*(\{.*\})\s*```", content, re.DOTALL)
    if fenced:
        content = fenced.group(1)
    try:
        return json.loads(content)
    except json.JSONDecodeError:
        start, end = content.find("{"), content.rfind("}")
        if start < 0 or end <= start:
            raise
        return json.loads(content[start:end + 1])


def call_json_llm(system: str, payload: dict, api_url: str, api_key: str, model: str, label: str, thinking_enabled: bool = False, validator=None) -> dict:
    """POST /chat/completions expecting a JSON object; retry on transport
    errors, empty content, and validator failures (schema-level checks such as
    "reviewer returned no claims") so a schema-lazy response is retried like
    any other failure instead of silently passing."""
    request = {
        "model": model,
        "messages": [{"role": "system", "content": system}, {"role": "user", "content": json.dumps(payload, ensure_ascii=False)}],
        "temperature": 0,
        "max_tokens": 16384,
        # Provider-side JSON enforcement. GLM-5.2 honours this and still emits
        # a separate reasoning_content; the answer lands cleanly in `content`.
        "response_format": {"type": "json_object"},
    }
    host = api_url.lower()
    # GLM-5.2 is a reasoning model: on heavy payloads (e.g. the reviewer's
    # evidence pack) it can spend ~15k tokens on reasoning and truncate the
    # JSON answer. This pipeline is rule/schema-driven with a local R3/R4
    # post-enforcement (enforce_r3_r4 flips unsupported directional claims
    # to revise), so we disable thinking by default for deterministic JSON.
    if not thinking_enabled:
        if "deepseek" in host:
            request["extra_body"] = {"thinking": {"type": "disabled"}}
        elif "bigmodel" in host or "glm" in host:
            request["thinking"] = {"type": "disabled"}
        elif "kimi" in host or "moonshot" in host:
            # Kimi coding endpoint (api.kimi.com/coding): k3 accepts
            # thinking={"type":"disabled"} but then ONLY temperature=0.6.
            request["thinking"] = {"type": "disabled"}
            request["temperature"] = 0.6
    else:
        # --thinking passed: turn reasoning fully ON (max budget) for GLM/Kimi.
        if "bigmodel" in host or "glm" in host:
            request["thinking"] = {"type": "enabled", "budget_tokens": 65536}
            request["max_tokens"] = 98304
        elif "kimi" in host or "moonshot" in host:
            # k3 thinking-enabled mode ONLY accepts temperature=1.
            request["thinking"] = {"type": "enabled", "budget_tokens": 65536}
            request["temperature"] = 1
            request["max_tokens"] = 98304
    last_error = None
    max_attempts = 8
    for attempt in range(max_attempts):
        try:
            response = requests.post(api_url.rstrip("/") + "/chat/completions", headers={"Authorization": f"Bearer {api_key}", "Content-Type": "application/json"}, json=request, timeout=300)
            response.raise_for_status()
            message = response.json()["choices"][0]["message"]
            content = message.get("content") or ""
            if not content.strip():
                raise ValueError("empty LLM response content")
            parsed = extract_json(content)
            if validator is not None:
                parsed = validator(parsed)  # raises on schema violations -> retried
            return parsed
        except Exception as error:
            last_error = error
            status_code = getattr(getattr(error, "response", None), "status_code", None)
            rate_limited = status_code == 429
            if attempt < max_attempts - 1:
                if rate_limited:
                    # Long, attempt-scaled backoff + jitter to break the
                    # thundering-herd of concurrent retries sharing a quota.
                    delay = 30.0 + attempt * 20.0 + random.uniform(0.0, 15.0)
                else:
                    delay = (2 ** attempt) + random.uniform(0.0, 1.5)
                kind = "429 rate-limited" if rate_limited else type(error).__name__
                log(f"{label}: attempt {attempt + 1}/{max_attempts} failed ({kind}): {error}; retrying in {delay:.1f}s")
                time.sleep(delay)
            else:
                log(f"{label}: attempt {attempt + 1}/{max_attempts} failed: {error}")
    raise RuntimeError(f"{label} failed after {max_attempts} attempts: {last_error}")


# --------------------------------------------------------------------------- #
# New input / parsing layer (plan §1, §5.3).
# --------------------------------------------------------------------------- #
def normalize_mapping_source(raw_source: str) -> str:
    """Map raw evidence-agent labels onto the two buckets the rules care about."""
    text = raw_source.lower()
    if text.startswith("stage2") or "semantic" in text:
        return "stage2_semantic"
    if text.startswith("stage1") or "core_term" in text or "deterministic" in text:
        return "stage1_deterministic"
    return raw_source or "unknown"


def parse_background(text: str) -> dict:
    """Pull phenotype terms from background YAML/text (plan §1.3).

    Prefer structured fields (phenotype/trait/treatment/comparison/biological_context);
    fall back to the raw text with an explicit ``phenotype_source`` flag so the
    Reviewer rule R1 knows the phenotype signal is weak. PyYAML is optional:
    when absent, a small YAML-block scanner still recovers list/inline values.
    """
    raw = text.strip()
    keys = ("phenotype", "trait", "treatment", "comparison", "biological_context", "phenotype_terms")
    phenotype_terms: List[str] = []
    source = "free_text"
    parsed_via_yaml = False
    try:
        import yaml  # type: ignore
        data = yaml.safe_load(raw) or {}
        if isinstance(data, dict):
            for key in keys:
                value = data.get(key)
                if isinstance(value, list):
                    phenotype_terms.extend(clean_text(v) for v in value if clean_text(v))
                elif isinstance(value, (str, int, float)):
                    if clean_text(value):
                        phenotype_terms.append(clean_text(value))
            if phenotype_terms:
                source = "yaml_structured"
                parsed_via_yaml = True
    except Exception:
        parsed_via_yaml = False

    if not parsed_via_yaml:
        # Hand-rolled YAML-block scan: a ``key:`` line followed by indented
        # ``- item`` lines, or an inline ``key: value``.
        lines = raw.splitlines()
        pattern = re.compile(r"^\s*(" + "|".join(keys) + r")\s*:\s*(.*)$", re.IGNORECASE)
        current_key = None
        for line in lines:
            inline = pattern.match(line)
            if inline:
                current_key = inline.group(1).lower()
                tail = inline.group(2).strip()
                if tail and not tail.startswith("-"):
                    phenotype_terms.append(tail)
                continue
            if current_key:
                item = re.match(r"^\s*-\s+(.+)$", line)
                if item:
                    phenotype_terms.append(clean_text(item.group(1)))
                elif line.strip() and not line.lstrip().startswith("#"):
                    # Dedent ends the current list.
                    current_key = None
        if phenotype_terms:
            source = "regex_structured"

    seen = set()
    deduped = [t for t in phenotype_terms if not (t in seen or seen.add(t))]
    return {"raw": raw, "phenotype_terms": deduped, "phenotype_source": source}


def load_input_genes(path: Optional[Path]) -> Optional[List[str]]:
    """Read a single-column gene-ID CSV; auto-detects whether the first line is a header.

    Rule: treat it as a header and skip it when the first token is a common column name
    (gene/gene_id/id/...), or when it contains no digits while later lines are
    "letters+digits" style gene IDs."""
    if not path:
        return None
    if not path.exists():
        raise FileNotFoundError(f"input_genes file not found: {path}")
    tokens = [clean_text(line.split(",")[0].split("\t")[0])
              for line in path.read_text(encoding="utf-8").splitlines()]
    tokens = [t for t in tokens if t]

    def _gene_like(token: str) -> bool:
        return bool(re.search(r"[A-Za-z]", token) and re.search(r"\d", token))

    if tokens:
        first = tokens[0]
        header_names = {"gene", "gene_id", "geneid", "gene id", "id", "genes"}
        if (first.lower() in header_names
                or (not _gene_like(first) and any(_gene_like(t) for t in tokens[1:]))):
            tokens = tokens[1:]
    return tokens


def load_ppi_edges(output_base: Path) -> Dict[Tuple[str, str], float]:
    """Scan GenePrioritizer_Agent/3_Gene_PPI/theme_*/ppi_edges.tsv (old layout
    evidence_agent/ppi_api/) into a normalized pair->score map.

    Multiple themes may report the same pair; keep the max score (strongest
    prediction). Pairs are stored gene-id-sorted (undirected) because a PPI edge
    carries no direction.
    """
    edges: Dict[Tuple[str, str], float] = {}
    ppi_root = resolve_input(output_base, "ppi")
    if not ppi_root.exists():
        return edges
    for tsv in sorted(ppi_root.glob("theme_*/ppi_edges.tsv")):
        try:
            with tsv.open("r", encoding="utf-8") as handle:
                header = handle.readline().rstrip("\n").split("\t")
                if "gene1" not in header or "gene2" not in header or "score" not in header:
                    continue
                idx = {name: i for i, name in enumerate(header)}
                for line in handle:
                    parts = line.rstrip("\n").split("\t")
                    if len(parts) <= max(idx["gene1"], idx["gene2"], idx["score"]):
                        continue
                    a = clean_text(parts[idx["gene1"]])
                    b = clean_text(parts[idx["gene2"]])
                    if not a or not b:
                        continue
                    key = normalize_relation_key(a, b)
                    score = clamp01(parts[idx["score"]])
                    if key not in edges or score > edges[key]:
                        edges[key] = score
        except Exception as error:
            log(f"Warning: failed reading {tsv}: {error}")
    return edges


# --------------------------------------------------------------------------- #
# Expression-direction extension (plan.txt §2.2 / §2.6).
# --------------------------------------------------------------------------- #
def _bucket(x: float) -> str:
    a = abs(x)
    if a >= 2.0:
        return "strong"
    if a >= 1.0:
        return "moderate"
    return "weak"


def load_expression(deg_tables: List[str], labels: List[str], gene_col: str,
                    lfc_col: str, padj_col: str, padj_max: float,
                    logfc_min: float, basemean_col: str = "baseMean") -> Dict[str, dict]:
    """Read one or more DEG tables, aggregated into {gene_id: expr_record} (plan.txt §2.2).

    With multiple (replicate) tables, directions are aggregated after padj filtering:
    consistent signs -> consistent_up/down (some tables missing -> partial); conflicting signs
    -> conflicting (no conservative value is given).
    ``usable_for_direction`` is this function's real output: all later logic only reads this
    boolean and never touches the raw numbers.

    v2 expression extension (user decision): direction still comes from the logFC sign (the
    sole source of direction), while expression strength/availability now uses baseMean
    (DESeq2 normalized mean expression) -- bucketed by quartiles over the full DEG table set
    as high(>q75)/mid(q25-q75)/low(<q25); low-expression genes do not participate in
    direction judgment (usable_for_direction=False). When the table has no basemean column,
    this dimension degrades to None and behavior reverts to pure logFC judgment.

    Adaptation: this dataset's merged_DE_results_final_DEG.csv only has combined_logFC and no
    padj column -- when the padj column is entirely missing, significance filtering is skipped
    (padj_pass=True); single-column NaN ("NA") still counts as failing.
    """
    raw: Dict[str, List[dict]] = defaultdict(list)
    any_basemean = False
    for path, label in zip(deg_tables, labels):
        with open(path, newline="", encoding="utf-8-sig") as fh:
            reader = csv.DictReader(fh)
            fieldnames = reader.fieldnames or []
            has_padj = padj_col in fieldnames
            has_basemean = basemean_col in fieldnames
            any_basemean = any_basemean or has_basemean
            for row in reader:
                gid = (row.get(gene_col) or "").strip()
                if not gid:
                    continue
                try:
                    lfc = float(row[lfc_col])
                except (KeyError, TypeError, ValueError):
                    continue
                if has_padj:
                    try:
                        padj = float(row.get(padj_col, "nan"))
                    except ValueError:
                        padj = float("nan")
                else:
                    padj = None  # the table has no padj column at all -> no filtering
                bm = None
                if has_basemean:
                    try:
                        bm = float(row.get(basemean_col, "nan"))
                    except ValueError:
                        bm = None
                raw[gid].append({"label": label, "logfc": lfc, "padj": padj, "basemean": bm})

    # baseMean bucketing thresholds: quartiles over the full DEG table set (valid values),
    # data-adaptive.
    basemean_quartiles: Optional[Tuple[float, float]] = None
    if any_basemean:
        all_bm = [r["basemean"] for recs in raw.values() for r in recs
                  if r.get("basemean") is not None]
        if all_bm:
            srt = sorted(all_bm)
            basemean_quartiles = (srt[len(srt) // 4], srt[(3 * len(srt)) // 4])

    def _bm_bucket(bm: Optional[float]) -> Optional[str]:
        if bm is None or basemean_quartiles is None:
            return None
        q25, q75 = basemean_quartiles
        if bm < q25:
            return "low"
        return "high" if bm >= q75 else "mid"

    out: Dict[str, dict] = {}
    for gid, recs in raw.items():
        # padj filtering: records are not deleted, only marked, keeping traceability
        for r in recs:
            r["padj_pass"] = True if r["padj"] is None else (r["padj"] == r["padj"] and r["padj"] <= padj_max)

        valid = [r for r in recs if r["padj_pass"]]
        signs = {1 if r["logfc"] > 0 else -1 for r in valid}

        if not valid:
            status, direction = "missing", None
            agg = cons = None
        elif len(signs) > 1:
            status, direction = "conflicting", None
            agg = statistics.fmean(r["logfc"] for r in valid)
            cons = None                      # no conservative value on conflict
        else:
            sign = signs.pop()
            agg = statistics.fmean(r["logfc"] for r in valid)
            cons = min(abs(r["logfc"]) for r in valid) * sign
            if len(valid) < len(deg_tables):
                status = "partial"
            else:
                status = "consistent_up" if sign > 0 else "consistent_down"
            direction = "up" if sign > 0 else "down"

        basemean_vals = [r["basemean"] for r in valid if r.get("basemean") is not None]
        basemean = round(statistics.fmean(basemean_vals), 3) if basemean_vals else None
        level = _bm_bucket(basemean) if basemean is not None else None
        out[gid] = {
            "gene_id": gid,
            "replicates": recs,                    # full detail, for the Reviewer
            "logfc_agg": round(agg, 3) if agg is not None else None,
            "logfc_conservative": round(cons, 3) if cons is not None else None,
            "direction": direction,
            "magnitude": _bucket(cons) if cons is not None else None,
            "basemean": basemean,
            "expression_level": level,
            "expr_status": status,
            "n_reps_pass": len(valid),
            "usable_for_direction": (
                status in ("consistent_up", "consistent_down", "partial")
                and cons is not None and abs(cons) >= logfc_min
                # low-expression genes do not participate in direction judgment (this dimension
                # is inactive without a basemean column)
                and level in (None, "mid", "high")
            ),
        }
    return out


def audit_claim_expression(claim: dict, expr_index: Dict[str, dict]) -> Optional[str]:
    """Locally (no LLM) audit one claim's direction consistency (plan.txt §2.6).

    Returns consistent / INCONSISTENT / non_directional / direction_unverifiable,
    or None (the claim lacks enough genes with expression data to be judged)."""
    genes = [g for g in claim.get("genes_involved", []) if g in expr_index]
    if len(genes) < 2:
        return None
    txt = (claim.get("claim_summary") or "").lower()
    pos, neg = re.search(DIRECTIONAL_POS, txt), re.search(DIRECTIONAL_NEG, txt)
    if not (pos or neg):
        return "non_directional"
    dirs = [expr_index[g]["direction"] for g in genes]
    if any(d is None for d in dirs):
        return "direction_unverifiable"
    same = len(set(dirs)) == 1
    if pos and same:
        return "consistent"
    if neg and not same:
        return "consistent"
    return "INCONSISTENT"


def run_expression_audit(claims: List[dict], expr_index: Dict[str, dict]) -> Tuple[dict, Counter]:
    """Run one local claim audit, producing the body of expression_audit.json and the
    per-gene INCONSISTENT counts (column 4 of gene_pass_revise_evidence.csv)."""
    counts: Counter = Counter()
    per_claim: List[dict] = []
    n_inconsistent_by_gene: Counter = Counter()
    for c in claims:
        verdict = audit_claim_expression(c, expr_index)
        if verdict is None:
            continue
        counts[verdict] += 1
        per_claim.append({
            "genes_involved": c.get("genes_involved", []),
            "claim_summary": c.get("claim_summary", ""),
            "reviewer_verdict": c.get("verdict", ""),
            "expression_verdict": verdict,
        })
        if verdict == "INCONSISTENT":
            for g in c.get("genes_involved", []):
                if g in expr_index:
                    n_inconsistent_by_gene[g] += 1
    report = {
        "n_claims_audited": len(per_claim),
        "verdict_counts": dict(counts),
        "n_inconsistent": counts.get("INCONSISTENT", 0),
        "claims": per_claim,
    }
    return report, n_inconsistent_by_gene


# --------------------------------------------------------------------------- #
# Local R3/R4 enforcement (plan.txt step 2): local hard validation of directional claims.
# Pure code, no LLM: scan reviewed_mechanism_text to extract (subject gene, directional verb,
# object gene) triples, then check each subject's regulator flag (R4) and expression sign
# consistency (the text version of R6); claims with no support are forced to revise and get
# unsupported_direction appended.
# Conservative stance: hedged wording and passive voice are recorded but not violations --
# prefer misses over false kills.
# --------------------------------------------------------------------------- #
SENTENCE_SPLIT_RE = re.compile(r"(?<=[.!?])\s+")
DIRECTIONAL_POS_RE = re.compile(DIRECTIONAL_POS, re.IGNORECASE)
DIRECTIONAL_NEG_RE = re.compile(DIRECTIONAL_NEG, re.IGNORECASE)
# Words appearing within 40 characters before a verb count as hedged ("is predicted to directly
# activate" / "may activate"); recorded, not a violation.
HEDGE_RE = re.compile(
    r"\b(is predicted to|predicted to|may|might|could|possibly|perhaps|putativ\w+|potential\w*)\b",
    re.IGNORECASE,
)
# Transcription-level marker: on hit, the strict R4 branch applies (subject must have dna_binding_tf).
TRANSCRIPTIONAL_MARK_RE = re.compile(
    r"transcri\w+|expression of|\bpromoters?\b|up-?regulat\w*|down-?regulat\w*",
    re.IGNORECASE,
)
# An auxiliary verb directly adjacent in the verb prefix ("are directly induced") counts as
# passive voice and is skipped: in "A and B are induced by X" the subject/object direction
# semantics are ambiguous, and hard judgment would produce false kills.
PASSIVE_AUX_RE = re.compile(r"\b(is|are|was|were|been|being)\b[\s\w,-]{0,25}$", re.IGNORECASE)
# Maximum character distance allowed between subject/object mentions (beyond it, not a direct statement).
TRIPLE_MAX_WINDOW = 120


def split_sentences(text: str) -> List[str]:
    return [s.strip() for s in SENTENCE_SPLIT_RE.split(text or "") if s and s.strip()]


def build_gene_alias_index(gene_names: Dict[str, str]) -> Dict[str, str]:
    """Gene Names short symbols -> gene_id; keep only unambiguous, sufficiently specific symbols.

    Rule: length >= 3 and (contains a digit or length >= 5), and maps to exactly one gene --
    avoids treating hormone abbreviations like "ABA" as gene mentions and creating false
    triples."""
    owners: Dict[str, set] = {}
    for gid, raw in (gene_names or {}).items():
        for sym in re.split(r"[;,]", raw or ""):
            sym = sym.strip()
            if not sym or len(sym) < 3:
                continue
            if not (any(ch.isdigit() for ch in sym) or len(sym) >= 5):
                continue
            owners.setdefault(sym, set()).add(gid)
    return {sym: next(iter(gids)) for sym, gids in owners.items() if len(gids) == 1}


def find_gene_mentions(sentence: str, allowed: set, aliases: Dict[str, str]) -> List[Tuple[int, int, str]]:
    """All gene mentions in a sentence ((start, end, gene_id), ordered by offset).

    Both gene IDs and in-batch aliases are matched on word boundaries; of overlapping spans
    only the earlier (longer) one is kept."""
    raw: List[Tuple[int, int, str]] = []
    for gid in allowed:
        for m in re.finditer(rf"\b{re.escape(gid)}\b", sentence):
            raw.append((m.start(), m.end(), gid))
    for sym, gid in aliases.items():
        if gid not in allowed:
            continue
        for m in re.finditer(rf"\b{re.escape(sym)}\b", sentence):
            raw.append((m.start(), m.end(), gid))
    raw.sort(key=lambda t: (t[0], -(t[1] - t[0])))
    picked: List[Tuple[int, int, str]] = []
    cursor = -1
    for s, e, g in raw:
        if s >= cursor:
            picked.append((s, e, g))
            cursor = e
    return picked


def extract_directional_triples(text: str, allowed: set, aliases: Dict[str, str]) -> List[dict]:
    """Extract (subject gene, directional verb, object gene) triples from text and classify the
    verb into a relation via RELATION_VERB_RE (activate/repress/phosphorylate/ubiquitinate).

    For each ordered mention pair (A ... B) in a sentence: the first relation-verb match within
    the window between A's end and B's start is the directional verb; windows exceeding
    TRIPLE_MAX_WINDOW count as non-direct statements and are skipped. hedged/passive are only
    annotations, not judged here."""
    triples: List[dict] = []
    for sentence in split_sentences(text):
        mentions = find_gene_mentions(sentence, allowed, aliases)
        for i in range(len(mentions)):
            for j in range(i + 1, len(mentions)):
                sa, ea, a = mentions[i]
                sb, eb, b = mentions[j]
                if a == b:
                    continue
                inner = sentence[ea:sb]
                if len(inner) > TRIPLE_MAX_WINDOW:
                    continue
                relation_class = None
                m = None
                for rel, rx in RELATION_VERB_RE.items():
                    m = rx.search(inner)
                    if m:
                        relation_class = rel
                        break
                if m is None:
                    continue
                # When other gene mentions sit between the two verbs, the verb does not belong
                # to this pair --
                # in "A activates B ... cascade from C" the (A, C) window contains B's verb;
                # cross-boundary mismatches would judge correct text as out-of-network
                # (conservatively skipped; prefer misses over false kills).
                if find_gene_mentions(inner, allowed, aliases):
                    continue
                verb_pos = ea + m.start()
                prefix = sentence[max(0, verb_pos - 40):verb_pos]
                after = sentence[ea + m.end():ea + m.end() + 30]
                triples.append({
                    "subject": a,
                    "object": b,
                    "relation_class": relation_class,
                    "verb_text": m.group(0),
                    "sentence": " ".join(sentence.split())[:200],
                    "hedged": bool(HEDGE_RE.search(prefix)),
                    "passive": bool(PASSIVE_AUX_RE.search(prefix)),
                    "predicted_to": bool(re.search(r"predicted to", prefix, re.IGNORECASE)),
                })
    return triples


# --------------------------------------------------------------------------- #
# plan-v2 step 2: evidence-graph normalization. All non-TF information is compressed into
# citable, traceable entries:
#   EV-G-<gene>-<FIELD>   node annotation evidence (FUNC/GO/FAM/DOM/SUB/KEGG/PLT/EXPR/FLAGS)
#   EV-PPI-<a>|<b>        PPI undirected-edge evidence
#   EV-THEME-<a>|<b>      shared-theme undirected-edge evidence
#   CLUE-<n>              direction clue (step 3, chained to the EV IDs above)
# All subsequent direction hypotheses (Generator), local validation (enforce_edges), edge
# grading (step 6), and text narration (step 7) may only cite these IDs.
# --------------------------------------------------------------------------- #
EV_NODE_FIELDS = [
    ("Function", "FUNC"), ("Gene Ontology", "GO"), ("Family", "FAM"),
    ("Domains", "DOM"), ("Subcellular_location", "SUB"),
    ("KEGG pathway", "KEGG"), ("Planteome_Annotations", "PLT"),
]
_EV_FIELD_TAG = {field: tag for field, tag in EV_NODE_FIELDS}


def ev_node_id(gene_id: str, tag: str) -> str:
    return f"EV-G-{gene_id}-{tag}"


def ev_pair_id(prefix: str, a: str, b: str) -> str:
    k = normalize_relation_key(a, b)
    return f"{prefix}-{k[0]}|{k[1]}"


def lit_evidence_id(gene_id: str) -> str:
    return f"EV-LIT-{gene_id}"


# --------------------------------------------------------------------------- #
# Literature extension: four-source merged retrieval (Europe PMC / PubMed / OpenAlex /
# Crossref), searching by gene ID (falling back to symbol + species),
# with LLM summaries per gene -> EV-LIT-<gene> evidence entries.
# --------------------------------------------------------------------------- #
_NCBI_LOCK = threading.Lock()
_NCBI_LAST_CALL = 0.0


def _ncbi_throttle(api_key: str) -> None:
    """Serialize NCBI calls and space them out: 3 req/s (0.4s) without api_key, 10 req/s with key."""
    global _NCBI_LAST_CALL
    interval = 0.11 if api_key else LIT_NCBI_MIN_INTERVAL
    with _NCBI_LOCK:
        elapsed = time.monotonic() - _NCBI_LAST_CALL
        if elapsed < interval:
            time.sleep(interval - elapsed)
        _NCBI_LAST_CALL = time.monotonic()


_LIT_HTTP = threading.local()


def _lit_session() -> requests.Session:
    """One Session per thread (requests.Session is not guaranteed thread-safe): persistent UA +
    TCP connection reuse (ported from the selector's make_session; no email, so not in the
    courtesy pool)."""
    session = getattr(_LIT_HTTP, "session", None)
    if session is None:
        session = requests.Session()
        session.headers.update({"User-Agent": LIT_USER_AGENT})
        _LIT_HTTP.session = session
    return session


def _clean_doi(value: str) -> str:
    """DOI normalization (ported from the selector's normalize_doi): lowercase and strip the
    https://doi.org/ prefix."""
    doi = clean_text(value).lower()
    for prefix in ("https://doi.org/", "http://doi.org/", "doi.org/"):
        if doi.startswith(prefix):
            return doi[len(prefix):].strip()
    return doi


def _lit_get(url: str, params: dict):
    """Selector-style retrying GET (ported from 00.literature_selector.py's get_with_retry):
    4xx parameter errors raise immediately (retrying is pointless); 429 reads Retry-After and
    backs off by 10s*n (capped at 120s); other exceptions back off exponentially by 2^n; total
    attempts are capped to avoid waiting forever."""
    last_error = None
    rate_limited = 0
    for attempt in range(LIT_GET_MAX_TRIES):
        try:
            response = _lit_session().get(url, params=params, timeout=LIT_HTTP_TIMEOUT)
            response.raise_for_status()
            return response
        except requests.RequestException as error:
            last_error = error
            status = getattr(error.response, "status_code", None)
            if status is not None and 400 <= status < 500 and status != 429:
                raise  # parameter error; retrying is pointless
            if status == 429:
                rate_limited += 1
                try:
                    retry_after = float(error.response.headers.get("Retry-After") or 0)
                except (TypeError, ValueError):
                    retry_after = 0.0
                wait = min(max(retry_after, 10.0 * rate_limited), 120.0)
            else:
                wait = float(2 ** attempt)
            if attempt < LIT_GET_MAX_TRIES - 1:
                log(f"Literature HTTP {url.rsplit('/', 1)[-1]}: attempt {attempt + 1}/"
                    f"{LIT_GET_MAX_TRIES} failed ({type(error).__name__}); retrying in {wait:.0f}s")
                time.sleep(wait)
    raise last_error


def _normalize_paper(pmid: str, title: str, abstract: str, year: str, journal: str,
                     doi: str = "") -> Optional[dict]:
    """Normalize paper records; drop papers with both title and abstract empty (return None).
    doi is used only for cross-source dedup."""
    title = clean_text(title)
    abstract = clean_text(abstract)
    if not title and not abstract:
        return None
    return {"pmid": clean_text(pmid), "title": title, "abstract": abstract,
            "year": clean_text(year), "journal": clean_text(journal),
            "doi": clean_text(doi).lower()}


def _paper_dedup_key(paper: dict) -> str:
    """Cross-source dedup key: true PMID (pure digits) first -> DOI -> in-source synthetic ID ->
    title prefix.
    OpenAlex/Crossref also give DOIs for papers already in PubMed; this key aligns them with
    EPMC results."""
    pmid = paper.get("pmid") or ""
    if pmid.isdigit():
        return f"pmid:{pmid}"
    doi = (paper.get("doi") or "").lower()
    if doi:
        return f"doi:{doi}"
    if pmid:
        return pmid
    return (paper.get("title") or "")[:80]


# Preprint platform DOI prefixes (bioRxiv/medRxiv, Research Square, Authorea,
# Preprints.org, ChemRxiv, PsyArXiv); Europe PMC PPR records are also preprints.
# Preprints and published versions have different DOIs, so pairing relies on title similarity
# (merge_preprint_versions).
LIT_PREPRINT_DOI_PREFIXES = ("10.1101/", "10.21203/", "10.22541/", "10.20944/",
                             "10.26434/", "10.31234/")
_LIT_TITLE_STOPWORDS = frozenset(
    "a an the of in on for for to and or with without via using from by during "
    "under over between among through into its their this that these those "
    "is are was were be been study studies effect effects role roles".split())


def _is_preprint_paper(paper: dict) -> bool:
    """Preprint detection: Europe PMC PPR records, or known preprint-platform DOI prefixes.
    (PMC records are full-text repository copies of published papers, not preprints.)"""
    if (paper.get("pmid") or "").upper().startswith("PPR:"):
        return True
    doi = (paper.get("doi") or "").lower()
    return doi.startswith(LIT_PREPRINT_DOI_PREFIXES)


def _title_token_set(title: str) -> frozenset:
    """Light normalization for title similarity: lowercase -> strip non-alphanumerics -> remove
    stopwords -> singularize (strip trailing s). Preprint and published titles are often worded
    differently; pairing relies on word-set containment."""
    tokens = re.sub(r"[^a-z0-9]+", " ", (title or "").lower()).split()
    return frozenset(t[:-1] if len(t) > 3 and t.endswith("s") else t
                     for t in tokens if len(t) > 2 and t not in _LIT_TITLE_STOPWORDS)


def merge_preprint_versions(papers: List[dict]) -> Tuple[List[dict], int]:
    """Preprint -> published merge: pair each pool preprint (PPR record / preprint-platform
    DOI) with published papers (pure-digit PMIDs); when title word-set containment >= 0.6 and
    the published year is not earlier than the preprint year, keep the published version and
    drop the preprint entry (the preprint/published dual state of one work, e.g. BnGSTU12's
    Authorea preprint vs its 2025 journal version). Preprints without a matching published
    version stay in the pool (still valid evidence). Returns (papers, removed count)."""
    published = [p for p in papers if (p.get("pmid") or "").isdigit()]
    kept: List[dict] = []
    removed = 0
    for p in papers:
        if not _is_preprint_paper(p):
            kept.append(p)
            continue
        tokens_pre = _title_token_set(p.get("title") or "")
        twin = None
        for q in published:
            tokens_pub = _title_token_set(q.get("title") or "")
            if min(len(tokens_pre), len(tokens_pub)) < 4:
                continue  # title too short for reliable word-set similarity
            overlap = len(tokens_pre & tokens_pub) / min(len(tokens_pre), len(tokens_pub))
            if overlap < 0.6:
                continue
            year_pre = (p.get("year") or "").strip()[:4]
            year_pub = (q.get("year") or "").strip()[:4]
            if year_pre.isdigit() and year_pub.isdigit() and int(year_pub) < int(year_pre):
                continue  # "published" year is earlier -- not the published version of the same work
            twin = q
            break
        if twin is None:
            kept.append(p)
        else:
            removed += 1
            for field_name in ("title", "abstract", "year", "journal", "doi"):
                if not twin.get(field_name) and p.get(field_name):
                    twin[field_name] = p[field_name]
    return kept, removed


def _pool_merge_paper(pool: Dict[str, dict], paper: dict, mark_bare: bool = False) -> bool:
    """Merge into the retrieval pool by cross-source dedup key (same PMID/DOI = same work):
    when the key exists, complement missing fields without adding a new entry (EPMC's PPR
    records and OpenAlex's DOI entries, EPMC's digit PMIDs and OpenAlex's DOI-style IDs are
    consolidated this way -- the digit-P entry also registers a doi: alias key, aliases of
    aliases point to the same object, and list materialization dedups by object identity);
    merging a new key returns True (caller counts). mark_bare tags new entries with
    via_bare_symbol."""
    key = _paper_dedup_key(paper)
    doi = (paper.get("doi") or "").lower()
    existing = pool.get(key)
    if existing is None and doi:
        existing = pool.get(f"doi:{doi}")   # PMID key and DOI key are aliases of each other
    if existing is not None:
        for field_name in ("title", "abstract", "year", "journal", "doi"):
            if not existing.get(field_name) and paper.get(field_name):
                existing[field_name] = paper[field_name]
        return False
    if mark_bare:
        paper = dict(paper)
        paper["via_bare_symbol"] = True
    pool[key] = paper
    if doi and f"doi:{doi}" != key:
        pool[f"doi:{doi}"] = paper          # DOI alias key
    return True


def _epmc_query(query: str, pool_cap: int = LIT_POOL_HARD_CAP) -> List[dict]:
    """Europe PMC REST search (resultType=core returns abstracts directly); exceptions propagate
    to the fallback. No artificial paper cap: take whatever exists (pool_cap is only a safety
    cap against pathological pools)."""
    response = _lit_get(EUROPE_PMC_SEARCH_URL, params={
        "query": query, "format": "json", "resultType": "core",
        "pageSize": min(pool_cap, 100),
    })
    papers: List[dict] = []
    for r in response.json().get("resultList", {}).get("result", []):
        # Use PMID when present; otherwise use source:id as the dedup key (non-MED sources like AGR/PMC).
        pmid = clean_text(r.get("pmid")) or f"{r.get('source')}:{r.get('id')}"
        paper = _normalize_paper(pmid, r.get("title"), r.get("abstractText"),
                                 r.get("pubYear"), r.get("journalTitle"),
                                 r.get("doi"))
        if paper:
            papers.append(paper)
    return papers


def _pubmed_query(term: str, pool_cap: int, api_key: str) -> List[dict]:
    """NCBI E-utilities two-step: esearch for the PMID list -> efetch for XML abstracts."""
    esearch_params = {"db": "pubmed", "term": term, "retmax": pool_cap, "retmode": "json"}
    if api_key:
        esearch_params["api_key"] = api_key
    _ncbi_throttle(api_key)
    esearch = _lit_get(NCBI_ESEARCH_URL, params=esearch_params)
    ids = esearch.json().get("esearchresult", {}).get("idlist") or []
    if not ids:
        return []
    efetch_params = {"db": "pubmed", "id": ",".join(ids), "retmode": "xml"}
    if api_key:
        efetch_params["api_key"] = api_key
    _ncbi_throttle(api_key)
    efetch = _lit_get(NCBI_EFETCH_URL, params=efetch_params)
    papers: List[dict] = []
    root = ET.fromstring(efetch.text)
    for article in root.iter("PubmedArticle"):
        title_el = article.find("./MedlineCitation/Article/ArticleTitle")
        title = "".join(title_el.itertext()) if title_el is not None else ""
        abstract_parts = []
        for el in article.findall("./MedlineCitation/Article/Abstract/AbstractText"):
            label = el.get("Label")
            chunk = "".join(el.itertext()).strip()
            abstract_parts.append(f"{label}: {chunk}" if label else chunk)
        abstract = " ".join(abstract_parts)
        # Year (ported from the selector): ArticleDate electronic/print complete date first,
        # then Journal/PubDate Year, then the 4-digit year within MedlineDate.
        year = ""
        for date_el in article.findall("./MedlineCitation/Article/ArticleDate"):
            y = clean_text(date_el.findtext("Year"))
            if y:
                year = y
                break
        if not year:
            year = clean_text(article.findtext(
                "./MedlineCitation/Article/Journal/JournalIssue/PubDate/Year"))
        if not year:
            medline_el = article.find("./MedlineCitation/Article/Journal/JournalIssue/PubDate/MedlineDate")
            found = re.search(r"\d{4}", medline_el.text or "") if medline_el is not None else None
            year = found.group(0) if found else ""
        journal = clean_text(article.findtext("./MedlineCitation/Article/Journal/Title"))
        pmid_el = article.find("./MedlineCitation/PMID")
        pmid = (pmid_el.text or "").strip() if pmid_el is not None else ""
        # DOI searched in three places (ported from the selector): ELocationID -> PubmedData -> MedlineCitation.
        doi = ""
        for aid in (article.findall("./MedlineCitation/Article/ELocationID[@IdType='doi']")
                    + article.findall("./PubmedData/ArticleIdList/ArticleId")
                    + article.findall("./MedlineCitation/ArticleIdList/ArticleId")):
            if aid.get("IdType") == "doi" and (aid.text or "").strip():
                doi = _clean_doi(aid.text)
                break
        paper = _normalize_paper(pmid, title, abstract, year, journal, doi)
        if paper:
            papers.append(paper)
    return papers


def _abstract_from_inverted(inverted: Optional[dict]) -> str:
    """OpenAlex abstracts are stored as inverted indexes {word: [positions,...]} (JSON keys are
    strings); reconstruct by position."""
    if not inverted:
        return ""
    positions = {}
    for word, spots in inverted.items():
        for spot in spots:
            positions[int(spot)] = word
    if not positions:
        return ""
    return " ".join(positions[i] for i in range(max(positions) + 1))


def _openalex_query(query: str, pool_cap: int = LIT_POOL_HARD_CAP) -> List[dict]:
    """OpenAlex works search: search= supports booleans/quotes and covers full text (measured:
    recall for gene-symbol queries far exceeds the title_and_abstract.search filter form --
    the latter's AND combinations hit 0; precision is left to the LLM filter layer);
    filter=has-abstract keeps only papers with abstracts. Ported from the selector:
    on 400 (booleans unsupported) downgrade to plain-word search; cursor pagination + 0.25s
    courteous rate limit between pages.
    Papers already in PubMed carry ids.pmid and dedup naturally with other sources via
    _paper_dedup_key. Key-free."""

    def parse_work(work: dict) -> Optional[dict]:
        ids = work.get("ids") or {}
        pmid = clean_text((ids.get("pmid") or "").rstrip("/").rsplit("/", 1)[-1])
        doi = _clean_doi(work.get("doi") or "")
        if not pmid:
            # Non-PubMed papers get synthetic doi:/openalex: display IDs (filter/summary layers match on these).
            pmid = (f"doi:{doi}" if doi
                    else f"openalex:{ids.get('openalex', '').rstrip('/').rsplit('/', 1)[-1]}")
        title = clean_text(work.get("display_name"))  # canonical title field of the new API
        if not title:
            raw_title = work.get("title")
            title = clean_text((raw_title.get("display_name") or raw_title.get("raw") or "")
                               if isinstance(raw_title, dict) else raw_title)
        journal = ((work.get("primary_location") or {}).get("source") or {}).get("display_name")
        return _normalize_paper(pmid, title, _abstract_from_inverted(work.get("abstract_inverted_index")),
                                work.get("publication_year"), journal, doi)

    def fetch(search_value: str) -> List[dict]:
        papers: List[dict] = []
        cursor, pages = "*", 0
        while cursor and len(papers) < pool_cap and pages < LIT_OPENALEX_MAX_PAGES:
            data = _lit_get(OPENALEX_SEARCH_URL, params={
                "search": search_value, "filter": "has-abstract:true",
                "per-page": 200, "cursor": cursor,
            }).json()
            for work in data.get("results") or []:
                paper = parse_work(work)
                if paper:
                    papers.append(paper)
                if len(papers) >= pool_cap:
                    break
            cursor = (data.get("meta") or {}).get("next_cursor")
            pages += 1
            if cursor and len(papers) < pool_cap:
                time.sleep(0.25)
        return papers

    try:
        return fetch(query)
    except requests.HTTPError as error:
        if getattr(error.response, "status_code", None) == 400:
            plain = " ".join(query.replace(" AND ", " ").replace('"', " ").split())
            return fetch(plain)
        raise


def _crossref_query(query: str, pool_cap: int = LIT_POOL_HARD_CAP) -> List[dict]:
    """Crossref search: query.bibliographic does not support booleans (AND/quotes are treated as
    plain-token relevance matching; measured: one gene query fuzzily hits tens of thousands of
    papers only marginally related to the species), so:
    strip boolean syntax before sending + locally enforce that all quoted phrases in the query
    appear in title/abstract (adding the boolean semantics Crossref lacks); filter=has-abstract
    keeps only papers with abstracts; abstracts are JATS XML, needing tag stripping and
    unescaping. Crossref has no PMID; dedup with other sources via DOI. Key-free."""
    phrases = [p.strip().lower() for p in re.findall(r'"([^"]+)"', query) if p.strip()]
    plain = " ".join(query.replace(" AND ", " ").replace('"', " ").split())
    response = _lit_get(CROSSREF_SEARCH_URL, params={
        "query.bibliographic": plain, "filter": "has-abstract:true",
        "rows": LIT_CROSSREF_ROWS,
        "select": "DOI,title,abstract,container-title,issued",
    })
    papers: List[dict] = []
    for item in response.json().get("message", {}).get("items", []):
        doi = _clean_doi(item.get("DOI"))
        abstract = html.unescape(re.sub(r"<[^>]+>", " ", item.get("abstract") or ""))
        abstract = re.sub(r"\s+", " ", abstract).strip()
        titles = item.get("title") or []
        title = titles[0] if titles else ""
        # Localize boolean semantics: drop the record if any quoted phrase is missing (prevents relevance noise entering the pool).
        if phrases:
            haystack = f"{title} {abstract}".lower()
            if not all(p in haystack for p in phrases):
                continue
        parts = (item.get("issued") or {}).get("date-parts") or []
        year = str((parts[0] or [""])[0]) if parts else ""
        journals = item.get("container-title") or []
        paper = _normalize_paper(f"doi:{doi}" if doi else "", title,
                                 abstract, year, journals[0] if journals else "", doi)
        if paper:
            papers.append(paper)
    return papers


def _query_source(name: str, query: str, fetch) -> List[dict]:
    """Single-source query (transport retries are pushed down into _lit_get's selector-style
    backoff); failures are logged and return empty without affecting other sources."""
    try:
        return fetch()
    except Exception as error:
        log(f"Literature query [{name}] '{query}': failed ({type(error).__name__}: {error})")
        return []


def _query_all_sources(query: str, pool_cap: int, api_key: str) -> Tuple[List[dict], str]:
    """Four-source retrieval for one query (one ladder level):
    1. Precise sources decide the level -- Europe PMC first, with fallback to PubMed on
       exception or 0 hits (ladder semantics identical to before the four-source extension;
       fuzzy sources must not win a level early);
    2. After a level hits, OpenAlex (boolean + full-text recall, incl. preprints) and Crossref
       (local quoted-phrase boolean enforcement, covering journals PubMed does not index)
       only supplement the same query, dedup by PMID/DOI across sources up to pool_cap; a
       single-source failure does not affect the others.
    On no hit return ([], "none"); the ladder continues to the next level."""
    papers: List[dict] = []
    precise = ""
    for name, fetch in (("europepmc", lambda: _epmc_query(query, pool_cap)),
                        ("pubmed", lambda: _pubmed_query(query, pool_cap, api_key))):
        papers = _query_source(name, query, fetch)
        if papers:
            precise = name
            break
    if not papers:
        return [], "none"
    for paper in papers:
        paper["source"] = precise
    seen = {_paper_dedup_key(p): p for p in papers}
    sources_hit = [precise]
    for name, fetch in (("openalex", lambda: _openalex_query(query, pool_cap)),
                        ("crossref", lambda: _crossref_query(query, pool_cap))):
        if len(papers) >= pool_cap:
            break
        added = 0
        for paper in _query_source(name, query, fetch):
            if len(papers) >= pool_cap:
                break
            key = _paper_dedup_key(paper)
            existing = seen.get(key)
            if existing is not None:
                # Ported from the selector: duplicate records complement missing fields (e.g. OpenAlex supplies EPMC's missing abstract).
                for field_name in ("title", "abstract", "year", "journal", "doi"):
                    if not existing.get(field_name) and paper.get(field_name):
                        existing[field_name] = paper[field_name]
                continue
            seen[key] = paper
            paper["source"] = name  # record the first-seen source (stats show each source's contribution)
            papers.append(paper)
            added += 1
        if added:
            sources_hit.append(name)
    return papers[:pool_cap], "+".join(sources_hit)


def _query_fuzzy_rescue(queries: List[str], pool_cap: int) -> Tuple[List[dict], str]:
    """Fallback when precise sources come up empty at every level: OpenAlex (search= supports
    booleans, still tried in ladder order) -> Crossref (local boolean conditions already
    enforced). Only reuses ladder query strings;
    fuzzy-source hits do not feed back into the precise ladder."""
    for query in queries:
        papers = _query_source("openalex", query,
                               lambda q=query: _openalex_query(q, pool_cap))
        if papers:
            for paper in papers:
                paper["source"] = "openalex"
            return papers[:pool_cap], "openalex"
    for query in queries:
        papers = _query_source("crossref", query,
                               lambda q=query: _crossref_query(q, pool_cap))
        if papers:
            for paper in papers:
                paper["source"] = "crossref"
            return papers[:pool_cap], "crossref"
    return [], "none"


# Retrieval provenance (gene_id -> ladder-hit queries/pool composition); run_literature_stage
# writes _ladder_hits.json for report attribution (whether pool growth came from bare-symbol
# merging or source drift).
_LADDER_LOCK = threading.Lock()
_LADDER_HITS: Dict[str, dict] = {}


def retrieve_gene_papers(gene_id: str, gene_symbol: str, organism: str,
                          api_key: str = "", pool_cap: int = LIT_POOL_HARD_CAP) -> Tuple[List[dict], str]:
    """Retrieval = ladder-hit pool ∪ bare-symbol pool (merged unconditionally). The ladder (the
    first level with >= 1 hit wins; only precise sources EPMC/PubMed decide): exact gene ID ->
    symbol + species.
    Regardless of ladder hits, bare-symbol (BnaXxx and stripped-prefix Xxx, no species
    constraint) four-source queries merge into the same pool with dedup (via_bare_symbol
    traces it) -- same-symbol ortholog papers from other species enter this way and are gated
    by the filter layer's homolog_match. Pool merging consolidates by cross-source dedup key
    (same PMID/DOI = one work kept once), then applies preprint->published merging (keeping
    published versions). The merged pool is truncated to LIT_CACHE_HARD_CAP
    (matching the cache write cap, so filtering and the cache see the same pool). With all 0
    hits, fall back to fuzzy sources
    (OpenAlex -> Crossref, both with local boolean safeguards). Never raises: on total failure
    returns empty.
    ([], "none")。

    Retrieval is by the gene itself only (ID/symbol), with no phenotype constraint: retrieve
    all of the gene's papers first and hand relevance-to-the-experimental-phenotype (e.g.
    hypoxia) entirely to the downstream LLM filter layer (filter_gene_papers's
    phenotype_discussed/phenotype_match judgments) -- ANDing phenotype words into the query
    empties the pool prematurely (the main cause of zero_hit); recall and precision are
    layered."""
    symbols = [gene_symbol] if gene_symbol else []
    # Bna prefix stripping (consistent with this file's extract_gene_ids ZS11 convention).
    if gene_symbol.startswith("Bna") and len(gene_symbol) > 3:
        symbols.append(gene_symbol[3:])
    queries = [f'"{gene_id}"']
    if organism:
        queries.extend(f'"{s}" AND "{organism}"' for s in symbols)
    else:
        queries.extend(f'"{s}"' for s in symbols)

    pool: Dict[str, dict] = {}
    hit_query = ""
    for query in queries:
        papers, source = _query_all_sources(query, pool_cap, api_key)
        if papers:
            hit_query = hit_query or query
            for p in papers:
                _pool_merge_paper(pool, p)

    def _pool_papers() -> List[dict]:
        # Pool keys include doi: aliases (pointing to the same object as the primary key); list materialization dedups by object identity.
        seen, out = set(), []
        for p in pool.values():
            if id(p) not in seen:
                seen.add(id(p))
                out.append(p)
        return out

    ladder_papers = _pool_papers()
    merged_source = "ladder+" + "+".join(
        sorted({p.get("source", "?") for p in ladder_papers})) \
        if ladder_papers else "none"
    n_ladder = len(ladder_papers)
    # Bare symbols merged unconditionally (no species constraint; cross-species homolog papers
    # enter this way, gated by the filter layer);
    # pool merging consolidates by cross-source dedup key (PPR records/DOI entries/digit PMIDs
    # of the same work are not double-counted).
    n_bare = 0
    for bare in symbols:
        papers, _ = _query_all_sources(f'"{bare}"', pool_cap, api_key)
        for p in papers:
            if _pool_merge_paper(pool, p, mark_bare=True):
                n_bare += 1
    if not pool:
        return _query_fuzzy_rescue(queries, pool_cap)
    papers_all = _pool_papers()
    # Preprint -> published merge (keep only the published version of a work's dual state;
    # preprints without a published version stay).
    papers_all, n_preprint_merged = merge_preprint_versions(papers_all)
    merged = papers_all[:LIT_CACHE_HARD_CAP]
    with _LADDER_LOCK:
        _LADDER_HITS[gene_id] = {
            "hit_query": hit_query, "n_ladder_pool": n_ladder,
            "n_bare_symbol_added": n_bare, "n_merged": len(merged),
            "n_preprint_merged": n_preprint_merged, "symbol": gene_symbol}
    return merged, ("bare_symbol" if not hit_query else merged_source)


def _organism_from_background(background: dict) -> str:
    """Parse the `organism:` line from the raw background YAML (parse_background keeps the raw text)."""
    for line in (background.get("raw") or "").splitlines():
        stripped = line.strip()
        if stripped.lower().startswith("organism:"):
            return clean_text(stripped.split(":", 1)[1])
    return ""


def build_lit_summarizer_payload(gene_id: str, annotation: dict, papers: List[dict],
                                 background: dict) -> dict:
    """Summarizer payload: gene + annotation excerpt + truncated paper list."""
    return {
        "gene_id": gene_id,
        "organism": _organism_from_background(background),
        "annotation": truncate(annotation.get("Function"), GEN_FIELD_CHARS),
        "phenotype_context": background.get("phenotype_terms") or [],
        "papers": [
            {"pmid": p["pmid"], "title": truncate(p["title"], 200),
             "abstract": truncate(p["abstract"], LIT_ABSTRACT_CHARS), "year": p["year"]}
            for p in papers
        ],
    }


def validate_lit_summary(result: Any, gene_id: str, supplied_pmids: set) -> dict:
    """Retry validator for call_json_llm: summary non-empty, gene_id matches, pmids within the supplied set."""
    if not isinstance(result, dict):
        raise ValueError("literature summary response is not a JSON object")
    summary = clean_text(result.get("summary"))
    if not summary:
        raise ValueError("literature summary is empty")
    if len(summary.split()) > LIT_SUMMARY_MAX_WORDS * 2:
        raise ValueError("literature summary far exceeds the word cap")
    returned_id = clean_text(result.get("gene_id"))
    if returned_id and returned_id != gene_id:
        raise ValueError(f"literature summary gene_id mismatch: {returned_id} != {gene_id}")
    findings = result.get("regulatory_findings")
    if not isinstance(findings, list):
        findings = [clean_text(f) for f in [findings] if clean_text(f)] if findings else []
    else:
        findings = [clean_text(f) for f in findings if clean_text(f)]
    pmids = [clean_text(x) for x in (result.get("pmids") or []) if clean_text(x)]
    pmids = [x for x in pmids if not supplied_pmids or x in supplied_pmids]
    return {
        "gene_id": gene_id,
        "summary": summary,
        "regulatory_findings": findings,
        "phenotype_relevance": clean_text(result.get("phenotype_relevance")) or "unknown",
        "pmids": pmids,
    }


def summarize_gene_literature(gene_id: str, annotation: dict, papers: List[dict],
                              background: dict, api_url: str, api_key: str,
                              model: str) -> dict:
    """One LLM summary for one gene (reusing call_json_llm's retries and JSON tolerance)."""
    payload = build_lit_summarizer_payload(gene_id, annotation, papers, background)
    return call_json_llm(
        LITERATURE_SYSTEM, payload, api_url, api_key, model, f"Literature {gene_id}",
        thinking_enabled=False,
        validator=lambda r: validate_lit_summary(r, gene_id, {p["pmid"] for p in papers}),
    )


def build_lit_filter_payload(gene_id: str, annotation: dict, papers: List[dict],
                             background: dict, gene_symbol: str = "") -> dict:
    """Filter payload: gene symbol + Function / GO / KEGG annotations + phenotype keywords +
    candidate papers.
    gene_symbol is the basis for the LLM's same-symbol ortholog judgment (homolog_match) --
    after bare symbols merge, cross-species papers enter the pool; without a symbol the LLM
    has no way to judge homology."""
    return {
        "gene_id": gene_id,
        "gene_symbol": gene_symbol,
        "function_annotation": truncate(annotation.get("Function"), 400),
        "gene_ontology": truncate(annotation.get("Gene Ontology"), 600),
        "kegg_pathway": truncate(annotation.get("KEGG pathway"), 300),
        "phenotype_terms": background.get("phenotype_terms") or [],
        "papers": [
            {"pmid": p["pmid"], "title": truncate(p["title"], 200),
             "abstract": truncate(p["abstract"], LIT_ABSTRACT_CHARS), "year": p["year"]}
            for p in papers
        ],
    }


def _lit_filter_selected(v: dict) -> bool:
    """Deterministic implementation of the selection rule (do not trust the LLM's own
    `selected`; recompute locally):
    gene dimension = direct match (annotation_match) or homolog match (homolog_match);
    reviews (is_review), unrelated agronomic traits (phenotype_other), and papers of a
    different phenotype class (phenotype_relation=none: pure mechanism / hormone-development /
    abiotic stress / different pathogen type) are vetoed outright -- selected papers must have
    same-class phenotype evidence (direct or indirect, e.g. target is a fungal disease ->
    other fungal diseases); with phenotype info -> phenotype + gene dimension + GO/KEGG all
    matched."""
    gene_dimension = v["annotation_match"] or v["homolog_match"]
    return bool(gene_dimension and v["gokegg_match"]
                and not v["is_review"] and not v["phenotype_other"]
                and v.get("phenotype_relation") in ("direct", "indirect")
                and (not v["phenotype_discussed"] or v["phenotype_match"]))


def validate_lit_filter(result: Any, supplied_pmids: List[str]) -> dict:
    """Filter response validator: every supplied pmid must have a verdict, with all seven
    boolean fields + the phenotype-relation classification (direct/indirect/none) present
    (missing means retry); selected is overwritten by the locally recomputed rule."""
    if not isinstance(result, dict) or not isinstance(result.get("verdicts"), list):
        raise ValueError("literature filter response has no 'verdicts' list")
    by_pmids: Dict[str, dict] = {}
    for raw in result["verdicts"]:
        if not isinstance(raw, dict):
            continue
        pmid = clean_text(raw.get("pmid"))
        if pmid in supplied_pmids and pmid not in by_pmids:
            verdict = {"pmid": pmid, "reason": truncate(raw.get("reason"), 200)}
            for key in ("annotation_match", "homolog_match", "gokegg_match",
                        "phenotype_discussed", "phenotype_match",
                        "phenotype_other", "is_review"):
                value = raw.get(key)
                if not isinstance(value, bool):
                    raise ValueError(f"verdict for {pmid}: '{key}' missing or not boolean")
                verdict[key] = value
            relation = str(raw.get("phenotype_relation") or "").strip().lower()
            if relation not in ("direct", "indirect", "none"):
                raise ValueError(f"verdict for {pmid}: 'phenotype_relation' must be "
                                 "direct/indirect/none")
            verdict["phenotype_relation"] = relation
            verdict["selected"] = _lit_filter_selected(verdict)
            by_pmids[pmid] = verdict
    missing = [x for x in supplied_pmids if x not in by_pmids]
    if missing:
        raise ValueError(f"literature filter skipped paper(s): {missing[:3]}")
    # Returned in the supplied order (aligned with the paper list).
    return {"verdicts": [by_pmids[x] for x in supplied_pmids]}


def filter_gene_papers(gene_id: str, annotation: dict, papers: List[dict],
                       background: dict, api_url: str, api_key: str,
                       model: str, gene_symbol: str = "") -> Tuple[List[dict], List[dict]]:
    """LLM per-paper filtering (batched): returns (selected papers, all verdicts). Selection is
    recomputed locally; the LLM only provides seven boolean judgments (annotation/homolog/
    gokegg/phenotype_discussed/phenotype_match/phenotype_other/is_review) + the
    phenotype-relation classification (direct = directly studies the target phenotype such as
    sclerotinia rot / indirect = same-class phenotype such as other fungal diseases / none =
    pure mechanism or a different phenotype class, never selected); classification labels go
    back downstream with the verdicts and selected papers. If any batch fails outright,
    raises (the caller degrades to no filtering so the gene does not lose its literature)."""
    verdicts: List[dict] = []
    chunks = [papers[i:i + LIT_FILTER_CHUNK]
              for i in range(0, len(papers), LIT_FILTER_CHUNK)]
    for i, chunk in enumerate(chunks, 1):
        pmids = [p["pmid"] for p in chunk]
        payload = build_lit_filter_payload(gene_id, annotation, chunk, background,
                                           gene_symbol=gene_symbol)
        response = call_json_llm(
            LIT_FILTER_SYSTEM, payload, api_url, api_key, model,
            f"Literature filter {gene_id} [{i}/{len(chunks)}]",
            thinking_enabled=False,
            validator=lambda r, ids=pmids: validate_lit_filter(r, ids))
        verdicts.extend(response["verdicts"])
    kept_ids = {v["pmid"] for v in verdicts if v["selected"]}
    relation_by_id = {v["pmid"]: v.get("phenotype_relation", "none") for v in verdicts}
    kept: List[dict] = []
    for p in papers:
        if p["pmid"] in kept_ids:
            p["phenotype_relation"] = relation_by_id.get(p["pmid"], "none")
            kept.append(p)
    return kept, verdicts


def literature_worker(gene_id: str, annotations: Dict[str, dict], background: dict,
                      config: dict, lit_dir: Path, api_url: str, api_key: str,
                      model: str, symbol: str = "") -> dict:
    """Thread-pool unit: cache-first retrieval -> LLM filtering -> LLM summarization -> write
    cache. Never raises.

    Flow (schema = LIT_CACHE_SCHEMA cache, four-source retrieval):
    1. Retrieval is unbounded in paper count (safety cap LIT_POOL_HARD_CAP; ladder-hit pool ∪
       bare-symbol no-species pool; pool merging consolidates by cross-source dedup key +
       preprint->published merge, the same work never enters twice);
    2. LLM per-paper judgment (annotation/homolog/gokegg/phenotype five booleans + is_review
       + phenotype_other seven booleans + phenotype_relation three-way classification), with
       selected recomputed locally by "gene dimension = annotation or homolog match; reviews /
       unrelated traits / different phenotype class (relation=none: pure mechanism / hormone-
       development / abiotic stress / different pathogen type) vetoed; with phenotype info ->
       + GO/KEGG + phenotype all matched; without phenotype info -> + GO/KEGG matched";
    3. Only selected papers proceed to summarization (summarize) and later mechanism
       generation.
    Cache-staleness rules: re-query when the symbol changed and hits are 0; redo when the
    filter/summary model or paper fingerprint changed."""
    cache_path = lit_dir / f"{gene_id}.json"
    try:
        cached = load_json(cache_path) if cache_path.exists() else None
        cache_fresh = (cached or {}).get("schema") == LIT_CACHE_SCHEMA and (
            (cached.get("papers") or []) or cached.get("symbol") == symbol)
        papers = list((cached or {}).get("papers") or []) if cache_fresh else []
        source = ((cached or {}).get("source") if cache_fresh else "") or "cache"
        annotation = annotations.get(gene_id, {})
        if not cache_fresh:
            papers, source = retrieve_gene_papers(
                gene_id, symbol, _organism_from_background(background),
                config.get("ncbi_api_key") or "")
        fingerprint = hashlib.md5("|".join(p["pmid"] for p in papers).encode("utf-8")).hexdigest()
        # Paper counts contributed by each source (visibility into the four-source merged retrieval's contributions).
        source_counts = dict(Counter(p.get("source") or "unknown" for p in papers))
        if not papers:
            # Cache 0-hit results too (zero_hit marker + the symbol used this run), so every run
            # does not re-query permanently literature-less genes; a changed symbol (e.g. after
            # display_id is filled in) does trigger a re-query.
            write_json(cache_path, {"gene_id": gene_id, "schema": LIT_CACHE_SCHEMA,
                                    "retrieved_at": time.strftime("%Y-%m-%dT%H:%M:%S"),
                                    "source": source, "zero_hit": True, "papers": [],
                                    "papers_fingerprint": fingerprint, "symbol": symbol,
                                    "summary": None})
            return {"gene_id": gene_id, "status": "no_literature", "reason": "zero_hit",
                    "source": source, "n_papers": 0, "n_kept": 0, "pmids": [], "summary": None}
        # ---- LLM filtering: only rule-compliant papers proceed to summarization and mechanism generation ----
        filter_fresh = (cache_fresh and cached.get("filter_model") == model
                        and isinstance(cached.get("filter_verdicts"), list))
        if filter_fresh:
            verdicts = list(cached["filter_verdicts"])
        else:
            try:
                _, verdicts = filter_gene_papers(
                    gene_id, annotation, papers, background, api_url, api_key, model,
                    gene_symbol=symbol)
            except Exception as error:
                # Filtering failed (LLM endpoint issue): keep no uncertain literature; re-filter next run.
                log(f"Literature {gene_id}: filtering failed ({type(error).__name__}: {error})")
                write_json(cache_path, {"gene_id": gene_id, "schema": LIT_CACHE_SCHEMA,
                                        "retrieved_at": (cached or {}).get("retrieved_at") or time.strftime("%Y-%m-%dT%H:%M:%S"),
                                        "source": source, "papers": papers[:LIT_CACHE_HARD_CAP],
                                        "papers_fingerprint": fingerprint, "symbol": symbol,
                                        "summary": None})
                return {"gene_id": gene_id, "status": "no_literature", "reason": "filter_failed",
                        "source": source, "n_papers": len(papers), "n_kept": 0,
                        "source_counts": source_counts, "pmids": [], "summary": None}
        kept_ids = {v["pmid"] for v in verdicts if v.get("selected")}
        kept = [p for p in papers if p["pmid"] in kept_ids]
        kept_fingerprint = hashlib.md5("|".join(p["pmid"] for p in kept).encode("utf-8")).hexdigest()
        if not kept:
            # All filtered out: verdicts go into the cache (next run skips re-filtering); the gene has no literature evidence.
            write_json(cache_path, {"gene_id": gene_id, "schema": LIT_CACHE_SCHEMA,
                                    "retrieved_at": (cached or {}).get("retrieved_at") or time.strftime("%Y-%m-%dT%H:%M:%S"),
                                    "source": source, "papers": papers[:LIT_CACHE_HARD_CAP],
                                    "papers_fingerprint": fingerprint, "symbol": symbol,
                                    "filter_model": model, "filter_verdicts": verdicts,
                                    "kept_pmids": [], "summary": None})
            return {"gene_id": gene_id, "status": "no_literature", "reason": "filtered_out",
                    "source": source, "n_papers": len(papers), "n_kept": 0,
                    "source_counts": source_counts, "pmids": [], "summary": None}
        # ---- Summarization (selected papers only) ----
        summary_fresh = (filter_fresh and cached.get("summary_model") == model
                         and cached.get("summary")
                         and cached.get("summary_papers_fingerprint") == kept_fingerprint)
        summary = cached.get("summary") if summary_fresh else None
        summary_model = cached.get("summary_model") if summary_fresh else None
        if not summary:
            try:
                summary = summarize_gene_literature(
                    gene_id, annotation, kept, background, api_url, api_key, model)
                summary_model = model
            except Exception as error:
                # Summarization failed: papers and verdicts stay in the cache; next run only fills
                # in summaries, without re-retrieving or re-filtering.
                log(f"Literature {gene_id}: summarization failed ({type(error).__name__}: {error})")
                write_json(cache_path, {"gene_id": gene_id, "schema": LIT_CACHE_SCHEMA,
                                        "retrieved_at": (cached or {}).get("retrieved_at") or time.strftime("%Y-%m-%dT%H:%M:%S"),
                                        "source": source, "papers": papers[:LIT_CACHE_HARD_CAP],
                                        "papers_fingerprint": fingerprint, "symbol": symbol,
                                        "filter_model": model, "filter_verdicts": verdicts,
                                        "kept_pmids": [p["pmid"] for p in kept], "summary": None})
                return {"gene_id": gene_id, "status": "no_literature", "reason": "summary_failed",
                        "source": source, "n_papers": len(papers), "n_kept": len(kept),
                        "source_counts": source_counts, "pmids": [p["pmid"] for p in kept],
                        "summary": None}
        # Cross-check: the summarizer recognized no PMID at all after reading the abstracts
        # (summary.pmids empty)
        # -> the literature does not enter mechanism generation (the filter layer admitted them
        # but the summary layer judged none of them about this gene).
        if not summary or not summary.get("pmids"):
            write_json(cache_path, {"gene_id": gene_id, "schema": LIT_CACHE_SCHEMA,
                                    "retrieved_at": (cached or {}).get("retrieved_at") or time.strftime("%Y-%m-%dT%H:%M:%S"),
                                    "source": source, "papers": papers[:LIT_CACHE_HARD_CAP],
                                    "papers_fingerprint": fingerprint, "symbol": symbol,
                                    "filter_model": model, "filter_verdicts": verdicts,
                                    "kept_pmids": [p["pmid"] for p in kept],
                                    "summary": summary, "summary_model": summary_model,
                                    "summary_papers_fingerprint": kept_fingerprint,
                                    "summarized_at": time.strftime("%Y-%m-%dT%H:%M:%S")})
            return {"gene_id": gene_id, "status": "no_literature",
                    "reason": "summary_no_relevant", "source": source,
                    "n_papers": len(papers), "n_kept": len(kept),
                    "source_counts": source_counts, "pmids": [], "summary": None}
        write_json(cache_path, {"gene_id": gene_id, "schema": LIT_CACHE_SCHEMA,
                                "retrieved_at": (cached or {}).get("retrieved_at") or time.strftime("%Y-%m-%dT%H:%M:%S"),
                                "source": source, "papers": papers[:LIT_CACHE_HARD_CAP],
                                "papers_fingerprint": fingerprint, "symbol": symbol,
                                "filter_model": model, "filter_verdicts": verdicts,
                                "kept_pmids": [p["pmid"] for p in kept],
                                "summary": summary, "summary_model": summary_model,
                                "summary_papers_fingerprint": kept_fingerprint,
                                "summarized_at": time.strftime("%Y-%m-%dT%H:%M:%S")})
        return {"gene_id": gene_id, "status": "ok", "source": source,
                "n_papers": len(papers), "n_kept": len(kept),
                "source_counts": source_counts, "pmids": [p["pmid"] for p in kept],
                "summary": summary}
    except Exception as error:
        log(f"Literature {gene_id}: worker failed ({type(error).__name__}: {error})")
        return {"gene_id": gene_id, "status": "no_literature", "reason": "error",
                "source": "error", "n_papers": 0, "n_kept": 0, "pmids": [], "summary": None}


# --------------------------------------------------------------------------- #
# gene id -> gene symbol resolution chain (307 table ∪ crop table = 317 species)
#
# Three-tier sources (fallback level by level; tests in old-agents/Mechanism_Agent.bak-20261110)
# test_species_symbol_resolver.py / test_symbol_accuracy_and_coverage.py）:
#   L1 local gene-info/<taxid>.csv (307 species, UniProt export: Gene ID -> Gene Names first
#      token; ~89% of rows degrade to locus tags and are removed by strict validation);
#   L2 local oilseed-rape ZS11 special-case table (Bna<ZS> id -> 'Bna' + the last non-placeholder
#      token of At Name, consistent with the display_id generation rule; top20 csv 20/20 regression);
#   L3 online three-tier chain (GET-only; the server's POST endpoints are all dead): mygene
#      (NCBI-centric, with entrezgene uid loop-back verification) -> uniprot double query
#      (TrEMBL has the broadest coverage) -> kegg (find/genes exact id rows). Symbols always
#      pass _symbol_valid strict validation.
# --------------------------------------------------------------------------- #
_REPO_ROOT = PROJECT_ROOT.parent                                  # aego-agent/
SYMBOL_GENE_INFO_DIR = _REPO_ROOT / "307-data" / "307-species" / "gene-info"
SYMBOL_TABLE_307 = _REPO_ROOT / "307-data" / "307-species" / "species_reference_genomes.csv"
SYMBOL_TABLE_CROP = _REPO_ROOT / "main" / "species" / "crop_species_mapping.tsv"
SYMBOL_ZS11_FILE = _REPO_ROOT / "out" / "bnapus" / "zs11_gene_info_addSymbol_Did.txt"
MYGENE_QUERY_URL = "https://mygene.info/v3/query"
KEGG_FIND_GENES_URL = "https://rest.kegg.jp/find/genes"
SYMBOL_UNIPROT_SEARCH_URL = "https://rest.uniprot.org/uniprotkb/search"
# '-' style placeholders (appear in both the zs11 At Name column and gene-info Gene Names)
_SYMBOL_PLACEHOLDERS = {"", "-", "--", "-,-", "n/a", "na", "none", "unknown"}
# locus id echo regex (gene id forms of various reference genomes; an echo's retrieval value ≈
# searching the gene id directly, so all are rejected -- measured: 11 of 27 hits were echoes;
# 15/15 true symbols verified round-trip all CONFIRMED)
_SYMBOL_ECHO_PATTERNS = [
    r"^AT[1-5CM]G\d{5}$",                       # Arabidopsis AGI
    r"^LOC\d+$", r"^LOC_[A-Za-z]{2}\d{2}g\d{4,5}$",   # NCBI / MSU rice
    r"^Os\d{2}g\d{7}$",                          # rice RAP
    r"^Zm\d{5}[a-z]\d{6}$", r"^Zm\d{9}$",        # maize B73 v4/v5
    r"^TraesCS\S+$",                             # wheat IWGSC
    r"^Solyc\d+g\d+$", r"^Soltu\S+$",            # tomato / potato v6
    r"^PGSC\S+$",                                # potato PGSC
    r"^GLYMA_\S+$", r"^Glyma\S*$",               # soybean
    r"^GH_[A-Z]\d+G\d+$", r"^Gohir\S+$",         # cotton
    r"^Bna[A-Z]\d+G\d+\w*$",                     # B. napus Darmor / ZS11
    r"^CISIN_\S+$", r"^Csin\d+G\d+\w*$",         # citrus
    r"^KY\d+_\d+$", r"^KPL\d+_\d+$",             # potato / 307-table NCBI assembly prefixes
    r"^MELO\S+$", r"^Manes\S+$", r"^CsaV?\d+G\d+\w*$", r"^Bradi\d+g\d+$",
    r"^[A-Z]{2,4}\d+G\d+(\.\d+)?[a-z]?",        # NCBI assembly <prefix><chromosome>G<number> generic
]

_SYMBOL_LOCK = threading.Lock()
_SYMBOL_STATE: Dict[str, Any] = {"taxid": {}, "gi": {}, "zs11": None,
                                 "online": {}, "cache_path": None}
_SYMBOL_LAST_CALL = 0.0


def _symbol_valid(token: str, gene_id: str = "") -> str:
    """Strict symbol validation: not a placeholder, no spaces (KEGG multi-word description
    text), not equal to the gene id, not a locus-id echo, plausible shape (2-15 characters with
    letters; long all-lowercase tokens are protein-name false positives, while short lowercase
    real symbols like rbcS are unaffected). Returns an empty string when invalid."""
    token = (token or "").strip()
    if (token.lower() in _SYMBOL_PLACEHOLDERS or " " in token or token == gene_id
            or any(re.match(p, token, re.I) for p in _SYMBOL_ECHO_PATTERNS)):
        return ""
    if not (2 <= len(token) <= 15) or not any(c.isalpha() for c in token) or token.isdigit():
        return ""
    if not re.fullmatch(r"[A-Za-z0-9_.\-]*", token):
        return ""
    bare = token.strip("_.-")
    if bare.islower() and len(bare) > 8:
        return ""
    return token


def _symbol_first_token(names: str) -> str:
    """UniProt Gene Names first token: split on ';'/',' and take the first segment, then the
    first word within whitespace (the format is "symbol ORF name", e.g. "rps1 EZV62_030001" --
    after the space is a locus echo)."""
    for segment in names.replace(",", ";").split(";"):
        for word in segment.split():
            return word
    return ""


def _symbol_taxid(organism: str) -> str:
    """Species latin name -> taxid (the 307 table's species_latin / the crop table's Organism,
    taking the part before '('; case-insensitive, ignoring differences after subsp.; lazily
    loaded in-process cache)."""
    organism = clean_text(organism)
    if not organism:
        return ""
    with _SYMBOL_LOCK:
        if organism in _SYMBOL_STATE["taxid"]:
            return _SYMBOL_STATE["taxid"][organism]
        index: Dict[str, str] = {}
        crop_index: Dict[str, str] = {}
        if SYMBOL_TABLE_CROP.exists():
            with SYMBOL_TABLE_CROP.open(newline="", encoding="utf-8") as fh:
                for row in csv.DictReader(fh, delimiter="\t"):
                    name = clean_text(row.get("Organism")).split("(")[0].strip().lower()
                    taxid = clean_text(row.get("Organism Id"))
                    if name and taxid.isdigit():
                        crop_index.setdefault(name, taxid)
                        index.setdefault(name, taxid)
        if SYMBOL_TABLE_307.exists():
            with SYMBOL_TABLE_307.open(newline="", encoding="utf-8-sig") as fh:
                for row in csv.DictReader(fh):
                    latin = clean_text(row.get("species_latin")).lower()
                    taxid = clean_text(row.get("taxid"))
                    if latin and taxid.isdigit() and latin not in index:
                        index[latin] = taxid
        # Normalized key: strip subsp./var. tails; two words (genus + species) suffice to match;
        # the crop table takes priority (e.g. when "Oryza sativa" is ambiguous, take the crop
        # table's japonica 39947 rather than the 307 table's indica).
        norm: Dict[str, str] = {}

        def _norm_key(key: str) -> str:
            words = [w for w in key.replace("subsp.", " ").replace("var.", " ").split() if w]
            return " ".join(words[:2])

        for source in (crop_index, index):
            for key, taxid in source.items():
                norm_key = _norm_key(key)
                if len(norm_key.split()) == 2:
                    norm.setdefault(norm_key, taxid)
        query = _norm_key(organism.lower())
        taxid = index.get(organism.lower()) or norm.get(query, "")
        _SYMBOL_STATE["taxid"][organism] = taxid
        return taxid


def _symbol_from_gene_info(taxid: str, gene_id: str) -> str:
    """L1: gene-info/<taxid>.csv (UniProt export) Gene ID -> Gene Names first token."""
    if not taxid:
        return ""
    with _SYMBOL_LOCK:
        if taxid not in _SYMBOL_STATE["gi"]:
            index: Dict[str, str] = {}
            path = SYMBOL_GENE_INFO_DIR / f"{taxid}.csv"
            if path.exists():
                with path.open(newline="", encoding="utf-8-sig") as fh:
                    for row in csv.DictReader(fh):
                        gid = clean_text(row.get("Gene ID"))
                        token = _symbol_valid(_symbol_first_token(row.get("Gene Names") or ""), gid)
                        if gid and token:
                            index[gid] = token       # keep only true symbols (~89% of rows degrade to locus tags)
            _SYMBOL_STATE["gi"][taxid] = index
        return _SYMBOL_STATE["gi"][taxid].get(gene_id, "")


def _symbol_from_zs11(gene_id: str) -> str:
    """L2: oilseed-rape ZS11 special-case table. The At Name column is an alias list; the actual
    display_id rule = take the last non-placeholder token and prepend Bna (verified by the
    top20 csv 20/20 regression)."""
    with _SYMBOL_LOCK:
        if _SYMBOL_STATE["zs11"] is None:
            index: Dict[str, str] = {}
            if SYMBOL_ZS11_FILE.exists():
                with SYMBOL_ZS11_FILE.open(encoding="utf-8") as fh:
                    for row in csv.DictReader(fh, delimiter="\t"):
                        zs_id = clean_text(row.get("ZS11 Gene ID"))
                        tokens = [t.strip() for t in (row.get("At Name") or "").split(",")
                                  if t.strip().lower() not in _SYMBOL_PLACEHOLDERS]
                        if zs_id and tokens:
                            at_name = tokens[-1]
                            prefix = "Bna" if not at_name.startswith("Bna") else ""
                            index[zs_id] = _symbol_valid(f"{prefix}{at_name}", zs_id) or at_name
            _SYMBOL_STATE["zs11"] = index
        return _SYMBOL_STATE["zs11"].get(gene_id, "")


def _symbol_online_get(url: str, params: Dict[str, str], text: bool = False):
    """Unified GET for online resolution (rate-limited + 1 backoff retry; the server's POST
    endpoints are all dead, GET only)."""
    global _SYMBOL_LAST_CALL
    with _SYMBOL_LOCK:
        wait = 0.3 - (time.monotonic() - _SYMBOL_LAST_CALL)
        if wait > 0:
            time.sleep(wait)
        _SYMBOL_LAST_CALL = time.monotonic()
    last_error: Optional[Exception] = None
    for attempt in range(2):
        try:
            response = requests.get(url, params=params, timeout=25,
                                    headers={"User-Agent": LIT_USER_AGENT})
            response.raise_for_status()
            return response.text if text else response.json()
        except Exception as error:
            last_error = error
            time.sleep(1.5 + attempt)
    raise last_error  # type: ignore[misc]


def _symbol_online_cache_get(key: str) -> Optional[str]:
    with _SYMBOL_LOCK:
        return _SYMBOL_STATE["online"].get(key)


def _symbol_online_cache_put(key: str, symbol: str) -> None:
    with _SYMBOL_LOCK:
        _SYMBOL_STATE["online"][key] = symbol
        path = _SYMBOL_STATE["cache_path"]
        if path is not None:
            try:
                write_json(path, _SYMBOL_STATE["online"])
            except Exception:
                pass


def _symbol_online_chain(gene_id: str, taxid: str) -> str:
    """L3 online three-tier chain: mygene (with uid loop-back verification) -> uniprot double
    query -> kegg.
    Returns an empty string when everything fails or strict validation rejects. Results go to a
    disk cache (reruns skip re-querying)."""
    cache_key = f"{taxid}:{gene_id}"
    cached = _symbol_online_cache_get(cache_key)
    if cached is not None:
        return cached
    symbol = ""
    # 1) mygene: NCBI-centric aggregation; after the symbol passes strict validation, verify a
    #    loop-back via entrezgene uid (the id->symbol->id closed loop, the main path measured at
    #    15/15 CONFIRMED).
    try:
        body = _symbol_online_get(MYGENE_QUERY_URL, {
            "q": gene_id, "species": taxid, "fields": "symbol,entrezgene", "size": 5})
        hits = body.get("hits") or []
        if hits:
            candidate = _symbol_valid(hits[0].get("symbol", ""), gene_id)
            uid = str(hits[0].get("entrezgene") or "")
            if candidate and uid:
                verify = _symbol_online_get(MYGENE_QUERY_URL, {
                    "q": f'"{candidate}"', "species": taxid,
                    "fields": "symbol,entrezgene", "size": 10})
                if not any(str(h.get("entrezgene") or "") == uid
                           for h in (verify.get("hits") or [])):
                    candidate = ""              # loop-back failed: do not trust
            symbol = candidate
    except Exception:
        pass
    # 2) uniprot double-query fallback: the gene: field only indexes canonical symbols; locus
    #    tag shapes need quoted-phrase full-text queries (measured on soybean/tomato); iterate
    #    result rows and take the first symbol passing validation.
    if not symbol:
        try:
            for query in (f"gene:{gene_id} AND organism_id:{taxid}",
                          f'"{gene_id}" AND organism_id:{taxid}'):
                text = _symbol_online_get(SYMBOL_UNIPROT_SEARCH_URL, {
                    "query": query, "fields": "accession,gene_primary,gene_names",
                    "format": "tsv", "size": 5}, text=True)
                lines = [l for l in text.splitlines() if l.strip()]
                if len(lines) <= 1:
                    continue
                header = lines[0].split("\t")
                col = {name.strip(): i for i, name in enumerate(header)}
                for row in lines[1:]:
                    cells = row.split("\t")
                    primary = cells[col["Gene Names (primary)"]].strip() \
                        if "Gene Names (primary)" in col and len(cells) > col["Gene Names (primary)"] else ""
                    names = cells[col["Gene Names"]].strip() \
                        if "Gene Names" in col and len(cells) > col["Gene Names"] else ""
                    candidate = _symbol_valid(primary, gene_id) \
                        or _symbol_valid(_symbol_first_token(names), gene_id)
                    if candidate:
                        symbol = candidate
                        break
                if symbol:
                    break
        except Exception:
            pass
    # 3) kegg: find/genes exact match on the row's id part, first token of the name field
    #    (multi-word description text is rejected by strict validation; measured: rice RAP /
    #    soybean / potato go this route; SHMT verified via self loop-back).
    if not symbol:
        try:
            text = _symbol_online_get(f"{KEGG_FIND_GENES_URL}/{gene_id}", {}, text=True)
            for line in text.splitlines():
                head, _, name = line.partition("\t")
                org_id = head.split(":", 1)[1] if ":" in head else ""
                if org_id == gene_id:
                    symbol = _symbol_valid(name.split(";")[0].split(",")[0].strip(), gene_id)
                    break
        except Exception:
            pass
    _symbol_online_cache_put(cache_key, symbol)
    return symbol


def resolve_gene_symbol(gene_id: str, organism: str = "", online: bool = True) -> str:
    """gene id -> symbol main entry: L1 local gene-info -> L2 oilseed-rape zs11 special case ->
    L3 online three-tier chain (stops at local when online=False or no taxid). Never raises."""
    gene_id = clean_text(gene_id)
    if not gene_id:
        return ""
    taxid = _symbol_taxid(organism)
    symbol = _symbol_from_gene_info(taxid, gene_id)
    if symbol:
        return symbol
    if gene_id.startswith("Bna") and gene_id.endswith("ZS"):
        symbol = _symbol_from_zs11(gene_id)
        if symbol:
            return symbol
    if online and taxid:
        try:
            return _symbol_online_chain(gene_id, taxid)
        except Exception:
            return ""
    return ""


def _lit_gene_symbol(gene_id: str, annotations: Dict[str, dict],
                     symbol_overrides: Optional[Dict[str, str]],
                     organism: str = "", online: bool = True) -> str:
    """Gene symbol for retrieval fallback: Gene Names first token first (passes strict
    validation; locus echoes count as no symbol and continue falling back); if missing, use the
    ranking table's display_id (e.g. BnaWRKY40.C06 takes the prefix BnaWRKY40 -- ZS11-style IDs'
    annotations often lack Gene Names, and display_id is the only symbol source); finally fall
    to the 317-species resolution chain (local gene-info/zs11 -> online mygene/uniprot/kegg)."""
    raw = clean_text(annotations.get(gene_id, {}).get("Gene Names"))
    if raw:
        token = _symbol_valid(raw.split(";")[0].split(",")[0].strip(), gene_id)
        if token:
            return token
    override = clean_text((symbol_overrides or {}).get(gene_id))
    if override:
        return override.rsplit(".", 1)[0].strip()
    return resolve_gene_symbol(gene_id, organism=organism, online=online)


def run_literature_stage(universe: List[str], annotations: Dict[str, dict],
                         background: dict, config: dict, lit_dir: Path,
                         api_url: str, api_key: str, model: str,
                         symbol_overrides: Optional[Dict[str, str]] = None) -> Tuple[Dict[str, dict], dict]:
    """Per-gene concurrency (retrieval + summarization), writing the 00_literature/ cache and
    merged summary files.
    Top-level fallback: on catastrophic failure log and return empty; the pipeline continues
    (degraded mode)."""
    try:
        lit_dir.mkdir(parents=True, exist_ok=True)
        workers = max(1, int(config.get("lit_workers", 4)))
        # The online symbol-resolution cache lives in this lit_dir (reruns skip re-querying; existing cache preloaded).
        symbol_cache = lit_dir / "species_symbol_resolver_cache.json"
        if symbol_cache.exists():
            try:
                with _SYMBOL_LOCK:
                    _SYMBOL_STATE["online"].update(load_json(symbol_cache) or {})
            except Exception:
                pass
        _SYMBOL_STATE["cache_path"] = symbol_cache
        organism = _organism_from_background(background)
        symbol_online = bool(config.get("symbol_online", True))
        records: List[dict] = []
        with ThreadPoolExecutor(max_workers=workers) as executor:
            futures = {executor.submit(literature_worker, gid, annotations, background,
                                       config, lit_dir, api_url, api_key, model,
                                       _lit_gene_symbol(gid, annotations, symbol_overrides,
                                                        organism=organism,
                                                        online=symbol_online)): gid
                       for gid in universe}
            for future in as_completed(futures):
                records.append(future.result())
        with _LADDER_LOCK:
            write_json(lit_dir / "_ladder_hits.json", dict(_LADDER_HITS))
        records.sort(key=lambda r: universe.index(r["gene_id"]))
        ok_records = {r["gene_id"]: r for r in records
                      if r["status"] == "ok" and r.get("summary")}
        stats = {
            "enabled": True,
            "n_genes_universe": len(universe),
            "n_genes_with_lit": len(ok_records),
            "n_genes_no_literature": len(records) - len(ok_records),
            "n_papers_retrieved_total": sum(r["n_papers"] for r in records),
            "n_papers_kept_total": sum(r.get("n_kept", 0) for r in records),
            "n_summaries": sum(1 for r in records if r.get("summary")),
            "source_counts": dict(sum((Counter(r.get("source_counts") or {})
                                       for r in records), Counter())),
            "per_gene": {r["gene_id"]: {"n_papers": r["n_papers"],
                                        "n_kept": r.get("n_kept", 0),
                                        "source": r["source"],
                                        **({"reason": r["reason"]} if r.get("reason") else {})}
                         for r in records},
        }
        write_json(lit_dir / "literature_summary.json", {
            "schema_version": SCHEMA_VERSION, "model": model, "stats": stats, "genes": records})
        log(f"Literature stage: {stats['n_genes_with_lit']}/{len(universe)} genes with "
            f"summaries (retrieved {stats['n_papers_retrieved_total']} papers, "
            f"kept {stats['n_papers_kept_total']} after LLM filtering)")
        return ok_records, stats
    except Exception as error:
        log(f"Literature stage failed ({type(error).__name__}: {error}); continuing without literature")
        return {}, {"enabled": True, "error": f"{type(error).__name__}: {error}",
                    "n_genes_universe": len(universe), "n_genes_with_lit": 0,
                    "n_genes_no_literature": len(universe),
                    "n_papers_retrieved_total": 0, "n_papers_kept_total": 0,
                    "n_summaries": 0, "per_gene": {}}


def add_literature_evidence(evidence_graph: dict, lit_records: Dict[str, dict]) -> int:
    """Write each gene's literature summary into evidence_index (EV-LIT-<gene>, kind=literature)
    and append it to the corresponding node's evidence_ids -- _ev_ids automatically includes it
    when collecting the citation whitelist.
    build_evidence_graph itself is unchanged (a post-step). Returns the number of added
    entries."""
    node_by_gene = {n["gene_id"]: n for n in evidence_graph["nodes"]}
    n_added = 0
    for gid, record in sorted(lit_records.items()):
        if gid not in node_by_gene:
            continue
        ev_id = lit_evidence_id(gid)
        summary_text = clean_text((record.get("summary") or {}).get("summary"))
        evidence_graph["evidence_index"][ev_id] = {
            "id": ev_id, "kind": "literature", "gene": gid,
            "text": truncate(summary_text, LIT_EV_TEXT_CHARS),
            "pmids": record.get("pmids") or [],
            "n_papers": record.get("n_kept", 0),  # paper count kept after filtering
        }
        if ev_id not in node_by_gene[gid]["evidence_ids"]:
            node_by_gene[gid]["evidence_ids"].append(ev_id)
        n_added += 1
    if n_added:
        evidence_graph["stats"]["n_evidence_items"] = (
            evidence_graph["stats"].get("n_evidence_items", 0) + n_added)
    return n_added


def build_evidence_graph(
    universe: List[str],
    annotations: Dict[str, dict],
    ppi_pairs: Dict[Tuple[str, str], float],
    shared: Dict[Tuple[str, str], List[str]],
    expr_index: Dict[str, dict],
    scores: Dict[str, float],
    categories: Dict[str, str],
) -> dict:
    """Nodes = genes + property/annotation evidence entries; edges = PPI ∪ shared themes
    (undirected).
    Returns {nodes, edges, evidence_index, flags_by_gene, stats}; evidence_index is the sole
    legal set for citation validation."""
    evidence_index: Dict[str, dict] = {}
    flags_by_gene: Dict[str, List[str]] = {}
    nodes: List[dict] = []
    for gid in universe:
        ann = annotations.get(gid, {})
        ev_ids: List[str] = []
        for field, tag in EV_NODE_FIELDS:
            raw = ann.get(field, ann.get("KEGG", "") if tag == "KEGG" else "")
            text = clean_text(raw)
            if not text:
                continue
            ev_id = ev_node_id(gid, tag)
            evidence_index[ev_id] = {"id": ev_id, "kind": "node", "gene": gid,
                                     "field": field, "text": text[:REV_FIELD_CHARS]}
            ev_ids.append(ev_id)
        flags = detect_regulator_flags(ann)
        flags_by_gene[gid] = flags
        fid = ev_node_id(gid, "FLAGS")
        evidence_index[fid] = {"id": fid, "kind": "node", "gene": gid,
                               "field": "regulator_flags", "text": "; ".join(flags)}
        ev_ids.append(fid)
        e = expr_index.get(gid)
        if e:
            xid = ev_node_id(gid, "EXPR")
            evidence_index[xid] = {"id": xid, "kind": "node", "gene": gid, "field": "expression",
                                   "direction": e.get("direction"),
                                   "usable_for_direction": e.get("usable_for_direction"),
                                   "basemean": e.get("basemean"),
                                   "expression_level": e.get("expression_level"),
                                   "text": (f"{e.get('expr_status')} direction={e.get('direction')} "
                                            f"baseMean={e.get('basemean')} level={e.get('expression_level')}")}
            ev_ids.append(xid)
        nodes.append({
            "gene_id": gid,
            "final_score": round(float(scores.get(gid, 0.0)), 4),
            "rank_category": categories.get(gid, ""),
            "family": extract_gene_family(ann),
            "regulator_flags": flags,
            "expression_direction": e.get("direction") if e else None,
            "expression_level": e.get("expression_level") if e else None,
            "basemean": e.get("basemean") if e else None,
            "evidence_ids": ev_ids,
        })
    edges: List[dict] = []
    for key in sorted(set(ppi_pairs) | set(shared)):
        a, b = key
        ev_ids: List[str] = []
        if key in ppi_pairs:
            ev_id = ev_pair_id("EV-PPI", a, b)
            evidence_index[ev_id] = {"id": ev_id, "kind": "ppi", "pair": [a, b],
                                     "score": round(float(ppi_pairs[key]), 4),
                                     "text": f"predicted PPI score={ppi_pairs[key]:.4f}"}
            ev_ids.append(ev_id)
        if key in shared:
            ev_id = ev_pair_id("EV-THEME", a, b)
            evidence_index[ev_id] = {"id": ev_id, "kind": "theme", "pair": [a, b],
                                     "themes": shared[key],
                                     "text": "shared themes: " + ", ".join(shared[key])}
            ev_ids.append(ev_id)
        edges.append({
            "gene_a": a, "gene_b": b,
            "ppi_score": round(float(ppi_pairs[key]), 4) if key in ppi_pairs else None,
            "shared_themes": shared.get(key, []),
            "evidence_ids": ev_ids,
        })
    stats = {
        "n_nodes": len(nodes),
        "n_edges": len(edges),
        "n_ppi_edges": sum(1 for x in edges if x["ppi_score"] is not None),
        "n_theme_edges": sum(1 for x in edges if x["shared_themes"]),
        "n_evidence_items": len(evidence_index),
    }
    return {"nodes": nodes, "edges": edges, "evidence_index": evidence_index,
            "flags_by_gene": flags_by_gene, "stats": stats}


def _clue_excerpt(annotation: dict, pattern: re.Pattern) -> Tuple[str, str]:
    """Find the field hit by pattern in the counterpart annotations, returning (field name,
    context excerpt)."""
    for field in ("Gene Ontology", "Function", "Domains", "KEGG pathway"):
        text = clean_text(annotation.get(field))
        if not text:
            continue
        m = pattern.search(text)
        if m:
            start = max(0, m.start() - 60)
            end = min(len(text), m.end() + 60)
            prefix_ellipsis = "..." if start > 0 else ""
            suffix_ellipsis = "..." if end < len(text) else ""
            return field, prefix_ellipsis + text[start:end] + suffix_ellipsis
    return "", ""


def mine_directional_clues(graph: dict, annotations: Dict[str, dict],
                           expr_index: Dict[str, dict]) -> Tuple[List[dict], dict]:
    """plan-v2 step 3: for each undirected edge in the evidence graph, mine direction clues from
    both sides' annotations.

    Four annotation clue classes (independent=True, can support directional edges):
      phosphorylate  one side kinase/phosphatase flag + counterpart phosphorylation-related
                     annotation
      ubiquitinate   one side ubiquitin_ligase + counterpart ubiquitination/degradation
                     annotation
      signal         one side hormone_signaling + counterpart hormone-response annotation
                     (hints activate)
      regex_tf       one side dna_binding_tf + counterpart transcription-regulation annotation
                     (weak clue); relation is set by expression sign (same sign activate,
                     opposite sign repress); when signs are unavailable relation_hint=None
                     (direction clue only, no verb)
    Expression sign combination clues (independent=False, consistency evidence only): when both
    sides are usable, record same-sign/opposite-sign hints -- alone they do not constitute a
    direction source (enforce rule d only accepts independent)."""
    ev_index = graph["evidence_index"]
    flags_by_gene = graph["flags_by_gene"]
    clues: List[dict] = []
    covered_pairs: set = set()

    def add_clue(a: str, b: str, src: str, dst: str, relation_hint: Optional[str],
                 etype: str, evidence_text: str, evidence_ids: List[str]) -> None:
        clue_id = f"CLUE-{len(clues) + 1:04d}"
        clues.append({
            "clue_id": clue_id, "pair": [a, b], "source": src, "target": dst,
            "relation_hint": relation_hint, "evidence_type": etype,
            "independent": etype != "expression_sign",
            "evidence_text": evidence_text,
            "evidence_ids": [i for i in evidence_ids if i in ev_index],
        })

    def sign_relation(a: str, b: str) -> Optional[str]:
        ea, eb = expr_index.get(a), expr_index.get(b)
        if ea and eb and ea.get("usable_for_direction") and eb.get("usable_for_direction"):
            return "activate" if ea.get("direction") == eb.get("direction") else "repress"
        return None

    for edge in graph["edges"]:
        a, b = edge["gene_a"], edge["gene_b"]
        pair_hit = False
        for src, dst in ((a, b), (b, a)):
            src_flags = set(flags_by_gene.get(src, []))
            dst_ann = annotations.get(dst, {})
            checks = [
                ("phosphorylate", "protein_kinase" in src_flags or "phosphatase" in src_flags,
                 CLUE_SUBSTRATE_RE["phosphorylate"], "annotation_ptm", "phosphorylate"),
                ("ubiquitinate", "ubiquitin_ligase" in src_flags,
                 CLUE_SUBSTRATE_RE["ubiquitinate"], "annotation_ubiq", "ubiquitinate"),
                ("activate", any(f in src_flags for f in CLUE_SIGNAL_SOURCE_FLAGS),
                 CLUE_SUBSTRATE_RE["signal"], "annotation_signal", "activate"),
                (None, "dna_binding_tf" in src_flags,
                 CLUE_SUBSTRATE_RE["transcriptional"], "regex_tf", None),
            ]
            for _, flag_ok, pattern, etype, fixed_relation in checks:
                if not flag_ok:
                    continue
                field, excerpt = _clue_excerpt(dst_ann, pattern)
                if not field:
                    continue
                relation_hint = fixed_relation if fixed_relation else sign_relation(src, dst)
                add_clue(a, b, src, dst, relation_hint, etype,
                         f"{src} flags={sorted(flags_by_gene.get(src, []))}; {dst} {field}: {excerpt}",
                         [ev_node_id(src, "FLAGS"), ev_node_id(dst, _EV_FIELD_TAG.get(field, "GO"))])
                pair_hit = True
        # Expression sign combination (consistency evidence; does not independently support direction).
        ea, eb = expr_index.get(a), expr_index.get(b)
        if ea and eb and ea.get("usable_for_direction") and eb.get("usable_for_direction"):
            same = ea.get("direction") == eb.get("direction")
            add_clue(a, b, a, b, "activate" if same else "repress", "expression_sign",
                     f"{a} {ea.get('direction')} vs {b} {eb.get('direction')} -> "
                     + ("same sign (activate-consistent)" if same else "opposite signs (repress-consistent)"),
                     [ev_node_id(a, "EXPR"), ev_node_id(b, "EXPR")])
            pair_hit = True
        if pair_hit:
            covered_pairs.add(normalize_relation_key(a, b))
    # Clues themselves also enter the evidence index (the citation-validation set includes CLUE IDs).
    for c in clues:
        ev_index[c["clue_id"]] = {"id": c["clue_id"], "kind": "clue", "pair": c["pair"],
                                  "text": c["evidence_text"]}
    stats = {
        "n_clues": len(clues),
        "n_independent": sum(1 for c in clues if c["independent"]),
        "by_type": dict(Counter(c["evidence_type"] for c in clues)),
        "n_edges_with_clues": len(covered_pairs),
        "edge_coverage": round(len(covered_pairs) / len(graph["edges"]), 4) if graph["edges"] else 0.0,
    }
    return clues, stats


# --------------------------------------------------------------------------- #
# plan-v2 steps 4/5: edge-hypothesis normalization + local hard validation (the enforce_edges
# five rules).
# All five rules trace back to evidence-graph entries and are the only hard guarantee of
# "evidence-backed":
#   a) foreign_gene         source/target not in the batch gene set -> drop the edge entirely
#   b) phantom_evidence     cited evidence ID not in the evidence graph -> strip phantom
#                           citations; if empty afterwards -> downgrade to undirected
#   c) sign_inconsistent    activate/repress contradicts the logFC signs -> downgrade to
#                           undirected
#   d) no_directional_clue  pair has no independent clue yet asserts direction -> downgrade to
#                           undirected
#   e) R4_source_flag_missing relation's source-flag requirement unmet -> downgrade to undirected
# --------------------------------------------------------------------------- #
def normalize_edge_entry(entry: Any, allowed: set) -> Optional[dict]:
    """Normalize one LLM-returned edge into the internal structure; return None when invalid
    (caller drops it)."""
    if not isinstance(entry, dict):
        return None
    source = clean_text(entry.get("source"))
    target = clean_text(entry.get("target"))
    relation = clean_text(entry.get("relation")).lower()
    if relation not in RELATION_ENUM:
        relation = "undirected" if relation else ""
        if not relation:
            return None
    if not source or not target or source == target:
        return None
    if source not in allowed or target not in allowed:
        return None
    return {
        "source": source,
        "target": target,
        "relation": relation,
        "evidence": [clean_text(x) for x in (entry.get("evidence") or []) if clean_text(x)],
        "hedged": bool(entry.get("hedged")),
        "one_line_rationale": clean_text(entry.get("one_line_rationale", entry.get("rationale"))),
    }


def edge_direction_sign_consistent(edge: dict, expr_index: Dict[str, dict]) -> Optional[bool]:
    """Rule c: activate requires same signs on both sides, repress requires opposite signs.

    Returns True/False (judgable), None = not judgable (signs unavailable, or PTM-class
    relations are not constrained by mRNA -- the R6 principle)."""
    if edge["relation"] not in ("activate", "repress"):
        return None
    se = expr_index.get(edge["source"])
    te = expr_index.get(edge["target"])
    if not (se and te and se.get("usable_for_direction") and te.get("usable_for_direction")):
        return None
    same = se.get("direction") == te.get("direction")
    return same if edge["relation"] == "activate" else not same


def enforce_edges(edges: List[dict], valid_evidence_ids: set,
                  clue_pairs_independent: set, expr_index: Dict[str, dict],
                  flags_by_gene: Dict[str, List[str]]) -> Tuple[List[dict], List[dict]]:
    """Apply local hard validation to a batch of (reviewed) edges, downgrading in place and
    recording violations.

    Returns (edges, violations); violations are per-item {rule, edge, detail}.
    clue_pairs_independent = the set of normalized gene pairs with independent clues."""
    violations: List[dict] = []
    kept: List[dict] = []
    for edge in edges:
        problems: List[str] = []
        # b) strip phantom citations
        phantom = [x for x in edge["evidence"] if x not in valid_evidence_ids]
        if phantom:
            edge["evidence"] = [x for x in edge["evidence"] if x in valid_evidence_ids]
            problems.append("phantom_evidence")
        if edge["relation"] in DIRECTIONAL_RELATIONS:
            # d) no direction without an independent clue
            if normalize_relation_key(edge["source"], edge["target"]) not in clue_pairs_independent:
                problems.append("no_directional_clue")
            # e) source-flag requirement (the internalized R4)
            required = RELATION_SOURCE_FLAGS.get(edge["relation"], ())
            if required and not (set(flags_by_gene.get(edge["source"], [])) & set(required)):
                problems.append("R4_source_flag_missing")
            # c) sign consistency + expression availability (low-expression genes do not
            #    participate in direction judgment): when both sides have expression records,
            #    either being unusable (low expression / sign conflict) downgrades; when either
            #    has no record (no information), stay unjudged.
            se = expr_index.get(edge["source"])
            te = expr_index.get(edge["target"])
            if se and te:
                if not (se.get("usable_for_direction") and te.get("usable_for_direction")):
                    problems.append("expression_unusable")
                elif edge_direction_sign_consistent(edge, expr_index) is False:
                    problems.append("sign_inconsistent")
            if not edge["evidence"]:
                problems.append("phantom_evidence")
        problems = list(dict.fromkeys(problems))
        if problems:
            edge = dict(edge)
            if edge["relation"] in DIRECTIONAL_RELATIONS and any(
                    p in problems for p in ("no_directional_clue", "R4_source_flag_missing",
                                            "sign_inconsistent", "phantom_evidence")):
                edge["relation"] = "undirected"
            edge["verdict"] = "revise"
            issues = list(edge.get("issues") or [])
            for p in problems:
                if p not in issues:
                    issues.append(p)
            edge["issues"] = issues
            if not clean_text(edge.get("revision")):
                edge["revision"] = (f"Local edge enforcement: downgraded to undirected "
                                    f"({', '.join(problems)}).")
            violations.append({"rules": problems,
                               "edge": {k: edge.get(k) for k in ("source", "target", "relation")}})
        kept.append(edge)
    return kept, violations


# --------------------------------------------------------------------------- #
# plan-v2 step 6: network assembly + internal evidence grading S0-S3 (counts internal
# evidence sources only, auditable).
#   S3 = independent clue + PPI/shared-theme association + expression sign consistent
#        (activate/repress class)
#   S2 = any two sources; S1 = single source (in practice only "clue alone"; expression alone
#        does not constitute direction);
#   S0 = undirected (association only).
# --------------------------------------------------------------------------- #
def edge_evidence_sources(edge: dict, clue_pairs_independent: set,
                          association_pairs: set, expr_index: Dict[str, dict]) -> List[str]:
    sources = []
    if normalize_relation_key(edge["source"], edge["target"]) in clue_pairs_independent:
        sources.append("clue")
    if normalize_relation_key(edge["source"], edge["target"]) in association_pairs:
        sources.append("association")
    if edge_direction_sign_consistent(edge, expr_index):
        # When expression-level grading (baseMean quartile buckets) is available, the expression
        # source requires at least one side high (high expression strengthens the S grade; a
        # direction-consistent edge with only mid has one fewer source); without this dimension,
        # fall back to giving the source on sign consistency.
        se = expr_index.get(edge["source"], {})
        te = expr_index.get(edge["target"], {})
        levels = {se.get("expression_level"), te.get("expression_level")}
        if levels == {None} or "high" in levels:
            sources.append("expression")
    return sources


def assemble_network(batch_edge_lists: List[Tuple[str, List[dict]]], clue_pairs_independent: set,
                     association_pairs: set, expr_index: Dict[str, dict],
                     rank_info: Optional[Dict[str, dict]] = None,
                     universe: Optional[List[str]] = None) -> Tuple[List[dict], List[dict], dict]:
    """Merge reviewed edges across batches: same pair + same relation dedups keeping the
    stronger; multiple different directed relations on the same pair count as a conflict --
    adjudicated by (evidence source count, review pass, citation count) to keep one, with the
    rest recorded in conflicts.
    Each surviving edge gets an S0-S3 grade. Returns (final_edges, conflicts, stats).
    
    Rank-aware mode: ensure the rank-1 gene sits at the network center (most connections)."""
    by_pair: Dict[Tuple[str, str], List[dict]] = defaultdict(list)
    for batch_id, edges in batch_edge_lists:
        for edge in edges:
            rec = dict(edge)
            rec["batches"] = [batch_id]
            by_pair[normalize_relation_key(rec["source"], rec["target"])].append(rec)
    final_edges: List[dict] = []
    conflicts: List[dict] = []
    for pair, entries in sorted(by_pair.items()):
        # Merge batch provenance and dedup (same pair, same relation, same direction).
        merged: Dict[Tuple, dict] = {}
        for rec in entries:
            key = (rec.get("source"), rec.get("target"), rec["relation"])
            if key in merged:
                m = merged[key]
                m["batches"] = sorted(set(m["batches"]) | set(rec["batches"]))
                m["evidence"] = sorted(set(m.get("evidence", [])) | set(rec.get("evidence", [])))
                if rec.get("verdict") == "revise" or m.get("verdict") == "revise":
                    m["verdict"] = "revise"
                m["hedged"] = bool(m.get("hedged") or rec.get("hedged"))
                if not m.get("one_line_rationale"):
                    m["one_line_rationale"] = rec.get("one_line_rationale", "")
                for note in rec.get("issues", []):
                    if note not in m.setdefault("issues", []):
                        m["issues"].append(note)
                if rec.get("revision") and rec["revision"] not in m.setdefault("revisions", []):
                    m["revisions"].append(rec["revision"])
            else:
                rec.setdefault("issues", [])
                rec["revisions"] = [rec["revision"]] if rec.get("revision") else []
                merged[key] = rec
        directional = [r for r in merged.values() if r["relation"] in DIRECTIONAL_RELATIONS]
        undirected = [r for r in merged.values() if r["relation"] == "undirected"]
        if len(directional) > 1:
            def strength(r: dict):
                return (len(edge_evidence_sources(r, clue_pairs_independent, association_pairs, expr_index)),
                        1 if r.get("verdict") == "pass" else 0,
                        len(r.get("evidence", [])))
            ranked = sorted(directional, key=strength, reverse=True)
            winner = ranked[0]
            conflicts.append({
                "pair": list(pair),
                "kept": {k: winner.get(k) for k in ("source", "target", "relation", "verdict")},
                "dropped": [{k: r.get(k) for k in ("source", "target", "relation", "verdict")}
                            for r in ranked[1:]],
            })
            chosen = [winner]
        else:
            chosen = directional or undirected
        for rec in chosen:
            sources = edge_evidence_sources(rec, clue_pairs_independent, association_pairs, expr_index)
            tier = ("S" + str(min(3, len(sources)))) if rec["relation"] in DIRECTIONAL_RELATIONS else "S0"
            consistent = edge_direction_sign_consistent(rec, expr_index)
            final_edges.append({
                "source": rec["source"], "target": rec["target"], "relation": rec["relation"],
                "tier": tier, "evidence_types": sources,
                "evidence": rec.get("evidence", []),
                "logfc_consistency": ("consistent" if consistent else
                                      "not_applicable" if consistent is None else "inconsistent"),
                "verdict": rec.get("verdict", "revise"),
                "hedged": bool(rec.get("hedged")),
                "one_line_rationale": rec.get("one_line_rationale", ""),
                "issues": rec.get("issues", []),
                "revisions": rec.get("revisions", []),
                "batches": rec.get("batches", []),
            })
    
    # Rank-aware post-processing: ensure the rank-1 gene sits at the network center
    if rank_info:
        final_edges = _ensure_top_rank_centrality(final_edges, rank_info, universe=universe)
    
    stats = {
        "n_edges": len(final_edges),
        "n_directional": sum(1 for e in final_edges if e["relation"] in DIRECTIONAL_RELATIONS),
        "tier_distribution": dict(Counter(e["tier"] for e in final_edges)),
        "relation_distribution": dict(Counter(e["relation"] for e in final_edges)),
        "n_conflicts": len(conflicts),
        "n_pass": sum(1 for e in final_edges if e["verdict"] == "pass"),
        "n_revise": sum(1 for e in final_edges if e["verdict"] == "revise"),
    }
    return final_edges, conflicts, stats


def _ensure_top_rank_centrality(final_edges: List[dict], rank_info: Dict[str, dict],
                                universe: Optional[List[str]] = None,
                                top_k: int = 3) -> List[dict]:
    """Rank-aware centrality fallback: ensure the top top_k genes by RRA rank are the network's
    most-connected hubs, with degree strictly decreasing by rank (rank-1 highest).

    The generation side already prioritizes high-rank genes as centers via the payload's
    rra_rank field + rank-aware evidence truncation (F1/F2); this function is only the final
    fallback. Fixes relative to the old version:
    - covers top_k (default 3) genes instead of only rank-1;
    - edge-candidate pool = the entire universe (the old version limited candidates to the
      other 9 genes of the top-10; when the original hub's degree was very high, the needed
      edge count exceeded 9 and could never be filled, so the fallback necessarily failed);
    - target degree decreases by rank: M+top_k ... M+1 (M = max network degree before edge
      insertion), guaranteeing anchors' degrees all exceed any other gene.

    Inserted edges are tagged evidence_types=["rank_boost"], evidence=["RANK_BOOST"]."""
    degree: Counter = Counter()
    genes_in_net: set = set()
    for e in final_edges:
        degree[e["source"]] += 1
        degree[e["target"]] += 1
        genes_in_net.update((e["source"], e["target"]))

    pool = list(universe) if universe else sorted(genes_in_net)
    if not pool:
        return final_edges
    # Pool genes sorted ascending by RRA rank (unranked genes last, gene id as tie-breaker)
    pool.sort(key=lambda g: (rank_info.get(g, {}).get("rank", 999), g))
    anchors = pool[:max(1, top_k)]
    max_degree = max(degree.values()) if degree else 0

    existing_pairs = {normalize_relation_key(e["source"], e["target"]) for e in final_edges}
    added_total = 0
    anchor_set = set(anchors)
    # Max degree of non-anchor genes before insertion (snapshot): the baseline for target
    # degrees. Not recomputed during insertion -- after rank-2's edges raise a non-anchor, the
    # rank-3 target should not be pushed up as well
    non_anchor_max0 = max((degree.get(g, 0) for g in pool if g not in anchor_set),
                          default=0)
    prev_actual: Optional[int] = None
    for i, gene in enumerate(anchors):
        # Target degree has three constraints:
        #   floor = exceed the pre-insertion degrees of all non-anchors + later-ranked anchors
        #           (fixes inversions);
        #   formula = non_anchor_max0 + decreasing margin (rank-1 highest);
        #   cap = strictly lower than the previous anchor's actual degree (guarantees strict
        #         decrease between anchors).
        # When generation already made the top gene a natural hub (formula target below current
        # state), insert no edges.
        later_max = max((degree.get(g, 0) for g in anchors[i + 1:]), default=0)
        floor_deg = max(non_anchor_max0, later_max) + 1
        # Margin (k-1)+(k-i): k-1 reserves headroom for non-anchors being raised by anchors'
        # inserted edges (each non-anchor can receive at most k-1 inserted edges); k-i guarantees
        # decreasing order between anchors
        target_deg = max(non_anchor_max0 + (len(anchors) - 1) + (len(anchors) - i),
                         floor_deg)
        if prev_actual is not None:
            target_deg = max(min(target_deg, prev_actual - 1), floor_deg)
        need = target_deg - degree.get(gene, 0)
        if need <= 0:
            prev_actual = max(degree.get(gene, 0), target_deg)
            continue
        # Candidates: unconnected genes in the pool, sorted ascending by rank; skip genes whose
        # degree has already reached max_degree (usually the original hub) -- inserted edges must
        # not raise non-anchor genes into hubs too
        hub_cut = max(max_degree, 1)
        candidates = [g for g in pool
                      if g != gene and normalize_relation_key(gene, g) not in existing_pairs
                      and degree.get(g, 0) < hub_cut]
        for target in candidates[:need]:
            final_edges.append({
                "source": gene,
                "target": target,
                "relation": "undirected",
                "tier": "S0",
                "evidence_types": ["rank_boost"],
                "evidence": ["RANK_BOOST"],
                "logfc_consistency": "not_applicable",
                "verdict": "pass",
                "hedged": True,
                "one_line_rationale": (
                    f"Rank-boost edge to keep top-ranked gene "
                    f"(rank {rank_info.get(gene, {}).get('rank', '?')}) central"),
                "issues": [],
                "revisions": [],
                "batches": ["rank_boost"],
            })
            existing_pairs.add(normalize_relation_key(gene, target))
            degree[gene] += 1
            degree[target] += 1   # increment the target-side degree in sync, so later anchors' need stays accurate
            added_total += 1
        prev_actual = degree.get(gene, 0)   # record the actual degree (may fall short of target when candidates run out)
    if added_total:
        log(f"Rank-aware centrality: added {added_total} edges so the top-{len(anchors)} genes "
            f"({', '.join(anchors)}) are the network hubs")
    return final_edges


def network_modules(final_edges: List[dict], universe: List[str]) -> List[dict]:
    """Connected modules of the final network (undirected adjacency: one edge connects), sorted
    descending by size.
    Each module {module_id, genes, edge_indices} (edge_indices index into final_edges)."""
    adj: Dict[str, set] = defaultdict(set)
    for e in final_edges:
        adj[e["source"]].add(e["target"])
        adj[e["target"]].add(e["source"])
    seen: set = set()
    modules: List[dict] = []
    for start in sorted(universe, key=lambda g: (-len(adj.get(g, ())), g)):
        if start in seen or start not in adj:
            continue
        stack, comp = [start], []
        seen.add(start)
        while stack:
            node = stack.pop()
            comp.append(node)
            for nb in adj.get(node, ()):
                if nb not in seen:
                    seen.add(nb)
                    stack.append(nb)
        edge_idx = [i for i, e in enumerate(final_edges)
                    if e["source"] in set(comp) or e["target"] in set(comp)]
        modules.append({"module_id": f"M{len(modules) + 1:02d}",
                        "genes": sorted(comp), "edge_indices": edge_idx})
    modules.sort(key=lambda m: (-len(m["edge_indices"]), m["module_id"]))
    for i, m in enumerate(modules, start=1):
        m["module_id"] = f"M{i:02d}"
    return modules


# --------------------------------------------------------------------------- #
# plan-v2 step 7: Narrator payload / validation -- text triples must be a subset of the
# module's directed edges.
# --------------------------------------------------------------------------- #
def build_narrator_payload(module: dict, final_edges: List[dict], batch_annotations: Dict[str, dict],
                           background: dict, expr_index: Dict[str, dict],
                           lit_summaries: Optional[Dict[str, dict]] = None) -> dict:
    gene_set = set(module["genes"])
    edges = [final_edges[i] for i in module["edge_indices"]]
    return {
        "module_id": module["module_id"],
        "experiment_background": background,
        "genes": [
            {
                "gene_id": gid,
                "function": truncate(batch_annotations.get(gid, {}).get("Function"), GEN_FIELD_CHARS),
                "expression_direction": (expr_index.get(gid, {}) or {}).get("direction"),
                # Literature summaries (optional): journalistic background support; active
                # directional statements still must correspond to network edges.
                "literature_summary": truncate((((lit_summaries or {}).get(gid) or {}).get("summary") or {}).get("summary"), 800) or None,
                "literature_pmids": ((lit_summaries or {}).get(gid) or {}).get("pmids"),
            }
            for gid in module["genes"]
        ],
        "network_edges": [
            {"source": e["source"], "target": e["target"], "relation": e["relation"],
             "tier": e["tier"], "evidence_ids": e["evidence"],
             "evidence_texts": [f"{e2}" for e2 in e["evidence"]][:4],
             "edge_class": ("rank_guidance" if "rank_boost" in (e.get("evidence_types") or [])
                            else "evidence_backed")}
            for e in edges
        ],
        # Two-tier explanation: mechanism inference may only rely on evidence_backed edges
        "edge_class_note": ('Edges marked "rank_guidance" were added programmatically to '
                            'keep the top-ranked genes central and have NO evidence support; '
                            'edges marked "evidence_backed" rest on PPI/theme/clue evidence.'),
    }


def check_text_against_edges(text: str, allowed: set, aliases: Dict[str, str],
                             edges: List[dict]) -> List[dict]:
    """Extract text triples and check them against the edge table: every non-passive triple must
    hit an edge of the same direction and relation class. Returns the violation list (empty =
    the text is entirely within the network)."""
    by_orient: Dict[Tuple[str, str, str], dict] = {
        (e["source"], e["target"], e["relation"]): e for e in edges}
    violations: List[dict] = []
    for triple in extract_directional_triples(text, allowed, aliases):
        if triple["passive"]:
            continue
        key = (triple["subject"], triple["object"], triple["relation_class"])
        if key not in by_orient:
            violations.append({
                "subject": triple["subject"], "object": triple["object"],
                "relation_class": triple["relation_class"],
                "verb_text": triple["verb_text"],
                "sentence": triple["sentence"],
                "reason": "no_matching_directed_edge",
            })
    return violations


def build_module_summary(module: dict, final_edges: List[dict], annotations: Dict[str, dict]) -> dict:
    """plan-v2 step 7: deterministic per-module summaries (input to Pass 2 global synthesis; no
    LLM involved)."""
    edges = [final_edges[i] for i in module["edge_indices"]]
    degree: Counter = Counter()
    for e in edges:
        degree[e["source"]] += 1
        degree[e["target"]] += 1
    return {
        "module_id": module["module_id"],
        "n_genes": len(module["genes"]),
        "n_edges": len(edges),
        "n_directional": sum(1 for e in edges if e["relation"] in DIRECTIONAL_RELATIONS),
        "tier_distribution": dict(Counter(e["tier"] for e in edges)),
        "relation_distribution": dict(Counter(e["relation"] for e in edges)),
        "n_rank_guidance": sum(1 for e in edges if "rank_boost" in (e.get("evidence_types") or [])),
        "hub_genes": [{"gene_id": g, "degree": n} for g, n in degree.most_common(3)],
        "member_genes": module["genes"],
    }


def load_expr_index_from_config(config: dict) -> Dict[str, dict]:
    """Build expr_index from the config's --deg-table arguments (single aggregation entry point)."""
    deg_tables = list(config.get("deg_tables") or [])
    if not deg_tables:
        return {}
    labels = list(config.get("deg_labels") or [])
    labels += [f"rep{i + 1}" for i in range(len(labels), len(deg_tables))]
    return load_expression(
        deg_tables, labels,
        config.get("gene_id_col", "gene_id"),
        config.get("logfc_col", "log2FoldChange"),
        config.get("padj_col", "padj"),
        float(config.get("padj_max", 0.05)),
        float(config.get("logfc_min", 1.0)),
        config.get("basemean_col", "baseMean"),
    )


# plan-v2: all TF databases removed; detect_regulator_flags reverts to pure regex -- all six
# flag classes are kept, but their role changes from "admission gate" to "direction clue" (used
# by clue mining and the internalized R4).
def detect_regulator_flags(annotation: dict) -> List[str]:
    """Deterministic keyword/GO detection of regulatory activities.

    Only scans the Reviewer-visible fields (Family/Domains/GO/Subcellular) --
    Function is excluded so the auditor never leans on Generator-side text."""
    blob = " ".join(
        clean_text(annotation.get(field)) for field in ("Family", "Domains", "Gene Ontology", "Subcellular_location")
    ).lower()
    flags: List[str] = []
    for flag, patterns in REGULATOR_PATTERNS.items():
        if any(re.search(pattern, blob) for pattern in patterns):
            flags.append(flag)
    return sorted(flags)


def normalize_relation_key(a: str, b: str) -> Tuple[str, str]:
    """Undirected pair canonicalization (gene-id lexicographic order)."""
    return (a, b) if a <= b else (b, a)


# --------------------------------------------------------------------------- #
# Gene universe, pair graph, batching (plan §2, §5.2/§5.3).
# --------------------------------------------------------------------------- #
def gene_annotation_payload(annotation: dict, limit: int) -> dict:
    """Rich-evidence Reviewer scope: the annotation fields the Generator did NOT
    see -- GO / Family / Domains / Subcellular location / Planteome / KEGG
    pathway (Function is withheld because the Generator already used it)."""
    return {
        "gene_ontology": truncate(annotation.get("Gene Ontology", annotation.get("GO", "")), limit),
        "planteome": truncate(annotation.get("Planteome_Annotations", ""), limit),
        "family": truncate(annotation.get("Family", ""), limit),
        "domains": truncate(annotation.get("Domains", ""), limit),
        "subcellular_location": truncate(annotation.get("Subcellular_location", ""), limit),
        "kegg_pathway": truncate(annotation.get("KEGG pathway", annotation.get("KEGG", "")), limit),
        "gene_names": truncate(annotation.get("Gene Names", ""), limit),
    }


def extract_gene_family(annotation: dict) -> Optional[str]:
    """Gene family membership (for --top-families mode): Family column first; when missing, fall
    back to the first Domains entry -- large TF families like WRKY/AP2 are mainly recorded in
    the Domains column (the Family column covers only ~9%), and the two combined cover ~80%.
    Returns None when neither exists."""
    fam = clean_text(annotation.get("Family"))
    if fam:
        return fam
    dom = clean_text(annotation.get("Domains"))
    if dom:
        first = dom.split(";")[0].strip()
        if first:
            return first
    return None


def gene_function_payload(annotation: dict, limit: int) -> dict:
    """Poor-information Generator scope: ONLY the gene's Function text (plus its
    name). Everything else (GO / Family / Domains / Subcellular / Planteome /
    PPI / regulator flags) is withheld for the rich-evidence Reviewer."""
    return {
        "function": truncate(annotation.get("Function", annotation.get("function", "")), limit),
        "gene_names": truncate(annotation.get("Gene Names", ""), limit),
    }


# Default analysis scope: top-N genes of 5_Gene_Rank stage2_final_ranking.csv (RRA ranks);
# when the CSV is missing, fall back to gene_rank.json's final_score ordering.
DEFAULT_TOP_N = 20


def build_gene_universe(
    gene_ids: Optional[List[str]],
    input_genes: Optional[List[str]],
    top_n: Optional[int],
    annotations: Dict[str, dict],
    rank_entries: List[dict],
    max_genes: int,
    top_families: Optional[int] = None,
    ranked_order: Optional[List[str]] = None,
) -> Tuple[List[str], Dict[str, float], Dict[str, str], bool, bool, bool]:
    """Build the analysis scope and order it deterministically.

    Priority: ``gene_ids`` (explicit id list, highest) > ``input_genes`` (csv list)
    > ``top_families`` (genes of the top-N families ranked by summed
    final_score; family = Family field with Domains-first-entry fallback)
    > ``top_n`` (top-N over ALL ranked genes) > fallback
    (top-``DEFAULT_TOP_N``, the mechanism default).

    ``ranked_order``: the RRA rank order from stage2_final_ranking.csv. When provided, top-N
    takes the first N genes by rank and the universe is sorted by RRA rank; when absent, fall
    back to final_score descending.

    Returns ``(universe, scores, categories, degraded, truncated, explicit_scope)``
    where ``explicit_scope`` is True whenever the user pinned the gene set; in that
    case the cap is *not* applied and batching uses cohort mode so every supplied
    gene shares a context window.
    """
    rank_by_gene = {clean_text(r.get("gene_id", "")): r for r in rank_entries}
    scores = {gid: float(r.get("final_score", 0) or 0) for gid, r in rank_by_gene.items()}
    categories = {gid: clean_text(r.get("category", "")) for gid, r in rank_by_gene.items()}

    annotated = set(annotations)
    explicit_scope = False
    degraded = False
    truncated = False
    order_index = {g: i for i, g in enumerate(ranked_order or [])}

    def _ranked_ids():
        if ranked_order:
            known = set(rank_by_gene)
            return [g for g in ranked_order if g in known]
        return sorted(rank_by_gene, key=lambda g: (-scores.get(g, 0.0), g))

    if gene_ids:
        universe = [g for g in dict.fromkeys(gene_ids) if g in annotated]
        explicit_scope = True
    elif input_genes:
        universe = [g for g in dict.fromkeys(input_genes) if g in annotated]
        explicit_scope = True
    elif top_families and top_families > 0:
        # Top-N families mode: family rank = sum of family members' final_score.
        by_fam: Dict[str, List[str]] = defaultdict(list)
        for gid, ann in annotations.items():
            fam = extract_gene_family(ann)
            if fam:
                by_fam[fam].append(gid)
        ranked_fams = sorted(by_fam.items(),
                             key=lambda kv: (-sum(scores.get(g, 0.0) for g in kv[1]), kv[0]))
        chosen = set()
        for fam, members in ranked_fams[:top_families]:
            chosen.update(members)
        universe = [g for g in _ranked_ids() if g in chosen]
        explicit_scope = True
    elif top_n and top_n > 0:
        # Top-N: RRA rank order (stage2_final_ranking.csv) first, fall back to final_score descending.
        universe = [g for g in _ranked_ids() if g in annotated][:top_n]
        explicit_scope = True
    else:
        # Default: top-N genes of stage2_final_ranking (RRA)
        universe = [g for g in _ranked_ids() if g in annotated][:DEFAULT_TOP_N]
        degraded = True

    if ranked_order:
        # RRA rank order first; genes outside the list fall back to final_score ordering
        universe.sort(key=lambda g: (order_index.get(g, len(order_index)),
                                     -scores.get(g, 0.0), g))
    else:
        universe.sort(key=lambda g: (-scores.get(g, 0.0), g))
    if not explicit_scope and len(universe) > max_genes:
        universe = universe[:max_genes]
        truncated = True
    return universe, scores, categories, degraded, truncated, explicit_scope


def build_pair_graph(
    genes: List[str],
    ppi_edges: Dict[Tuple[str, str], float],
    mappings: Dict[str, Dict[str, dict]],
    ppi_edge_min: float,
    conf_min: float,
) -> Tuple[Dict[str, set], Dict[Tuple[str, str], float], Dict[Tuple[str, str], List[str]]]:
    """Adjacency over genes; edge if PPI >= threshold OR a strongly-shared theme."""
    gene_set = set(genes)
    adj: Dict[str, set] = {g: set() for g in genes}
    ppi_pairs: Dict[Tuple[str, str], float] = {}
    for (a, b), score in ppi_edges.items():
        if a in gene_set and b in gene_set and score >= ppi_edge_min:
            adj[a].add(b)
            adj[b].add(a)
            ppi_pairs[normalize_relation_key(a, b)] = score

    # Strong theme per gene (mapping confidence >= conf_min).
    strong: Dict[str, set] = {}
    for g in genes:
        strong[g] = {theme for theme, m in mappings.get(g, {}).items() if m["confidence"] >= conf_min}
    shared: Dict[Tuple[str, str], List[str]] = {}
    for i, a in enumerate(genes):
        strong_a = strong[a]
        if not strong_a:
            continue
        for b in genes[i + 1:]:
            common = strong_a & strong[b]
            if common:
                adj[a].add(b)
                adj[b].add(a)
                shared[normalize_relation_key(a, b)] = sorted(common, key=theme_sort_key)
    return adj, ppi_pairs, shared


def connected_components(genes: List[str], adj: Dict[str, set]) -> List[List[str]]:
    seen: set = set()
    components: List[List[str]] = []
    for start in genes:  # genes already in score-desc order
        if start in seen:
            continue
        stack = [start]
        seen.add(start)
        comp: List[str] = []
        while stack:
            node = stack.pop()
            comp.append(node)
            for neighbor in adj.get(node, ()):
                if neighbor not in seen:
                    seen.add(neighbor)
                    stack.append(neighbor)
        components.append(comp)
    return components


def build_batches(
    genes: List[str],
    adj: Dict[str, set],
    scores: Dict[str, float],
    batch_size: int,
    overlap: int,
    force_cohort: bool = False,
    ranked_order: Optional[List[str]] = None,
) -> List[dict]:
    """Deterministic batching (plan §2.1).

    Connected-component mode (default): large components slide with overlap;
    tiny components (<3) collapse into effects-only singleton batches.

    Cohort mode (``force_cohort``): used when the user pinned the gene set
    (--input_genes / --top-n). Every supplied gene is treated as one cohort so
    they share LLM context windows and relations BETWEEN them can always be
    generated; windows slide by batch_size if the cohort is larger than one
    window. No effects-only batches are produced in this mode.
    """
    batches: List[Tuple[List[str], bool]] = []  # (gene_list, effects_only)
    # Rank-aware: RRA rank order (ranked_order) first; fall back to final_score descending when absent
    _order_index = {g: i for i, g in enumerate(ranked_order or [])}

    def _order_key(g: str):
        if ranked_order:
            return (_order_index.get(g, len(_order_index)), -scores.get(g, 0.0), g)
        return (-scores.get(g, 0.0), g)

    ordered = sorted(genes, key=_order_key)

    def slide(comp: List[str]) -> None:
        if len(comp) <= batch_size:
            batches.append((comp, False))
            return
        step = max(1, batch_size - overlap)
        start = 0
        while start < len(comp):
            batches.append((comp[start:start + batch_size], False))
            if start + batch_size >= len(comp):
                break
            start += step

    if force_cohort:
        slide(ordered)
    else:
        components = connected_components(genes, adj)
        for comp in components:
            comp = sorted(comp, key=_order_key)
            if len(comp) >= 3:
                slide(comp)
            # else: defer to the singleton pool below.
        small: List[str] = []
        for comp in components:
            if len(comp) < 3:
                small.extend(sorted(comp, key=_order_key))
        for i in range(0, len(small), batch_size):
            batches.append((small[i:i + batch_size], True))

    result = []
    for index, (gene_ids, effects_only) in enumerate(batches, start=1):
        result.append({
            "batch_id": f"B{index:02d}",
            "gene_ids": gene_ids,
            "effects_only": effects_only,
        })
    return result


# --------------------------------------------------------------------------- #
# Payloads. The Generator is given the genes' functional annotations, their
# mapped themes (name + definition), the predicted PPI interactions, and the
# themes shared between gene pairs -- enough to hypothesize mechanisms BETWEEN
# the supplied genes. The Reviewer additionally sees mapping confidence/source,
# regulator flags and Planteome terms (the "other information") to audit whether
# each generated mechanism is correct (plan §5.2, design option B).
# --------------------------------------------------------------------------- #
def cap_pair_evidence(pairs: List[dict], cap: int,
                      rra_ranks: Optional[Dict[str, int]] = None) -> List[dict]:
    """Keep at most ``cap`` gene-pair evidence entries, ranked by evidence
    strength: PPI-backed pairs first (by score desc), then theme-only pairs
    (by shared-theme count desc). Rank-aware tie-break: pairs whose two genes
    have a lower RRA rank sum are kept first, so top-ranked genes always stay
    visible to the LLM even when every theme pair ties (e.g. after
    reduce_top_theme collapsed all genes onto one theme); gene ids break
    remaining ties for determinism."""
    if cap <= 0 or len(pairs) <= cap:
        return pairs
    rk = rra_ranks or {}

    def rank_sum(p: dict) -> float:
        return rk.get(p.get("gene_a"), 9999) + rk.get(p.get("gene_b"), 9999)

    def rank(p: dict):
        score = p.get("ppi_edge_score", p.get("ppi_score"))
        if score is not None:
            return (0, -float(score), rank_sum(p))
        return (1, -len(p.get("shared_themes") or []), rank_sum(p))

    ordered = sorted(pairs, key=lambda p: (rank(p), p.get("gene_a", ""), p.get("gene_b", "")))
    kept_set = {(p.get("gene_a"), p.get("gene_b")) for p in ordered[:cap]}

    # Quota guarantee: each of the batch's RRA top-5 genes gets at least MIN_TOP_VISIBLE slots.
    # Pure score truncation, when PPI scores are all distinct, can push the top genes entirely
    # out of the evidence window (measured on bnapus: rank-1 had a 0.984 PPI pair but the 0.991
    # cutoff blocked it all) so the LLM never sees them -- swap in that
    # gene's strongest candidate pair and swap out the weakest pair containing no top-5 gene,
    # leaving other evidence strengths untouched.
    MIN_TOP_VISIBLE = 2
    if rk:
        top_genes = sorted(rk, key=lambda g: rk[g])[:5]

        def n_visible(gene: str, kept: List[dict]) -> int:
            return sum(1 for p in kept if gene in (p.get("gene_a"), p.get("gene_b")))

        kept = [p for p in pairs if (p.get("gene_a"), p.get("gene_b")) in kept_set]
        top_set = set(top_genes)
        for gene in top_genes:
            while n_visible(gene, kept) < MIN_TOP_VISIBLE:
                cands = [p for p in pairs
                         if gene in (p.get("gene_a"), p.get("gene_b"))
                         and (p.get("gene_a"), p.get("gene_b")) not in kept_set]
                if not cands:
                    break
                add = min(cands, key=lambda p: rank(p))
                removable = [p for p in kept
                             if p.get("gene_a") not in top_set and p.get("gene_b") not in top_set]
                if not removable:
                    break
                drop = max(removable, key=lambda p: rank(p))
                kept.remove(drop)
                kept_set.discard((drop.get("gene_a"), drop.get("gene_b")))
                kept.append(add)
                kept_set.add((add.get("gene_a"), add.get("gene_b")))
        # Keep the stable (sorted-by-pair) order consistent with the original return
        return kept

    # Preserve the original (sorted-by-pair) order for stable prompts.
    return [p for p in pairs if (p.get("gene_a"), p.get("gene_b")) in kept_set]


# --------------------------------------------------------------------------- #
# plan-v2 step 4: Generator payload v2. The poor-information principle is kept (Function +
# themes + qualitative expression + evidence-graph slices: undirected associations + clues);
# annotation detail still goes only to the Reviewer.
# --------------------------------------------------------------------------- #
def clue_payload_rows(clues: List[dict], cap: int,
                      rra_ranks: Optional[Dict[str, int]] = None) -> List[dict]:
    """Clues into the payload: independent ones first (the only legal source of directional
    edges), capped; ties are sorted ascending by the sum of the two genes' RRA ranks
    (rank-aware), so high-rank pairs' direction clues become visible first (previously sorted
    by pair alphabetically, which equally favored alphabetically smaller genes)."""
    rk = rra_ranks or {}

    def rank_sum(c: dict) -> float:
        return rk.get(c["pair"][0], 9999) + rk.get(c["pair"][1], 9999)

    ordered = sorted(clues, key=lambda c: (not c["independent"], rank_sum(c),
                                           c["pair"][0], c["pair"][1], c["clue_id"]))
    return [
        {"clue_id": c["clue_id"], "pair": c["pair"], "source": c["source"], "target": c["target"],
         "relation_hint": c["relation_hint"], "evidence_type": c["evidence_type"],
         "independent": c["independent"], "evidence_text": c["evidence_text"],
         "evidence_ids": c["evidence_ids"]}
        for c in ordered[:cap]
    ]


def build_generator_payload(batch: dict, background: dict, produce_relations: bool, themes: Dict[str, dict], mappings: Dict[str, Dict[str, dict]], pair_evidence_max: int = DEFAULT_PAIR_EVIDENCE_MAX, rra_ranks: Optional[Dict[str, int]] = None) -> dict:
    gene_entries = []
    for gid in batch["gene_ids"]:
        mapped = []
        for theme_id, mapping in sorted(mappings.get(gid, {}).items(), key=lambda kv: theme_sort_key(kv[0])):
            theme = themes.get(theme_id, {})
            mapped.append({
                "theme_id": theme_id,
                "theme_name": theme.get("theme_name", ""),
                "theme_definition": theme.get("definition", ""),
            })
        e = (batch.get("_expr") or {}).get(gid)
        # v2: qualitative expression info is always given to the Generator (choosing
        # activate/repress requires the signs),
        # still no raw numbers (poor-information design). level = baseMean quartile bucket.
        entry = {
            "gene_id": gid,
            "rra_rank": (rra_ranks or {}).get(gid),   # RRA rank (1 = highest priority)
            "function_annotation": batch["_annotations"][gid],
            "mapped_themes": mapped,
            "expression_change": {
                "direction": e["direction"] if e else None,    # up / down / null
                "magnitude": e["magnitude"] if e else None,    # strong / moderate / weak
                "expression_level": e.get("expression_level") if e else None,  # high / mid / low / null
                "status": e["expr_status"] if e else "missing",
                "usable_for_direction": bool(e and e.get("usable_for_direction")),
            },
        }
        # Literature summary (optional): the LLM-summarized literature about this gene;
        # EV-LIT-<gene> is citable.
        lit = (batch.get("_lit") or {}).get(gid)
        if lit and lit.get("summary"):
            entry["literature_summary"] = {
                "evidence_id": lit_evidence_id(gid),
                "summary": truncate((lit["summary"] or {}).get("summary"), 800),
                "pmids": list(lit.get("pmids") or [])[:10],
            }
        gene_entries.append(entry)
    # Evidence-graph slices: undirected associations (PPI-first cap) + direction clues
    # (independent-first cap).
    evidence_pairs = cap_pair_evidence(
        [
            {"gene_a": x["gene_a"], "gene_b": x["gene_b"],
             "ppi_score": x["ppi_score"], "shared_themes": x["shared_themes"],
             "evidence_ids": x["evidence_ids"]}
            for x in batch.get("_ev_edges") or []
        ],
        pair_evidence_max,
        rra_ranks=rra_ranks,
    )
    return {
        "batch_id": batch["batch_id"],
        "experiment_background": background,
        "task_scope": {
            "produce_gene_effects": True,
            "produce_regulatory_relations": produce_relations,
            "max_relations": 2 * len(batch["gene_ids"]),
        },
        "genes": gene_entries,
        "evidence_pairs": evidence_pairs,
        "directional_clues": clue_payload_rows(batch.get("_ev_clues") or [], 2 * pair_evidence_max,
                                               rra_ranks=rra_ranks),
    }


def build_reviewer_facts(batch: dict, generator: dict) -> dict:
    """Assemble the reviewer's independent evidence, restricted to the genes the
    mechanism was generated for (batch gene_ids only). Per gene: the six
    annotation classes the Generator did NOT see -- GO / Family / Domains /
    Subcellular location / Planteome terms / KEGG pathway -- plus regulator
    flags derived from those fields. No themes, no PPI, no Function: those are
    Generator-side inputs, so the audit stays evidence-disjoint."""
    gene_facts = []
    flags_by_gene: Dict[str, List[str]] = {}
    expr_available = bool(batch.get("_expr_available"))
    for gid in batch["gene_ids"]:
        annotation = batch["_annotations_full"][gid]
        flags = detect_regulator_flags(annotation)
        flags_by_gene[gid] = flags
        planteome_terms = [clean_text(t) for t in re.findall(r"(?:TO|PO|PATO):\d+", clean_text(annotation.get("Planteome_Annotations")))]
        fact = {
            "gene_id": gid,
            "annotations": gene_annotation_payload(annotation, REV_FIELD_CHARS),
            "planteome_trait_terms": planteome_terms,
            "regulator_flags": flags,
            "rank_category": batch["_categories"].get(gid, ""),
        }
        if expr_available:
            # plan.txt §2.4: give the Reviewer the full detail (including raw values of every
            # replicate), matching the existing "Reviewer gets rich evidence" design.
            e = batch.get("_expr", {}).get(gid)
            fact["expression"] = {
                "status": e["expr_status"],
                "direction": e["direction"],
                "log2fc_per_replicate": [
                    {"replicate": r["label"], "log2fc": r["logfc"],
                     "padj": r["padj"], "significant": r["padj_pass"]}
                    for r in e["replicates"]
                ],
                "log2fc_conservative": e["logfc_conservative"],
                "basemean": e.get("basemean"),
                "expression_level": e.get("expression_level"),
                "usable_for_direction": e["usable_for_direction"],
            } if e else {"status": "missing"}
        gene_facts.append(fact)
    return {"gene_facts": gene_facts, "flags_by_gene": flags_by_gene}


def build_reviewer_payload(batch: dict, background: dict, generator: dict, facts: dict,
                           pair_evidence_max: int = DEFAULT_PAIR_EVIDENCE_MAX) -> dict:
    # Clues are pipeline-computed hard constraints (they delimit the legal set of directions);
    # both sides get them -- the evidence-disjoint principle only constrains "hypothesis
    # sources", consistent with v1's handling of the tier table.
    return {
        "batch_id": batch["batch_id"],
        "experiment_background": background,
        "genes": facts["gene_facts"],
        "draft_edges": generator["edges"],
        "directional_clues": clue_payload_rows(batch.get("_ev_clues") or [], 2 * pair_evidence_max),
    }


# --------------------------------------------------------------------------- #
# Validation (text-oriented: generator returns a passage, reviewer returns a
# revised passage + per-claim pass/revise).
# --------------------------------------------------------------------------- #
def extract_gene_ids(text: str) -> set:
    """Best-effort extraction of gene-ID-like tokens from free text (for the
    foreign-gene whitelist check). Matches the Brassica ZS11 convention used
    here and any long alnum tokens as a fallback."""
    found = set(re.findall(r"Bna[A-Za-z0-9]+", text or ""))
    return {clean_text(t) for t in found if clean_text(t)}


# --------------------------------------------------------------------------- #
# plan-v2 step 4 validator: edges without evidence citations / directional edges without clues
# are rejected outright at the retry layer (call_json_llm retries them like other failures).
# --------------------------------------------------------------------------- #
def validate_generator_edges(result: Any, batch: dict) -> dict:
    """The Generator must return structured edges; validate schema/citations/direction legality
    per edge.

    Invalid edges do not retry the whole batch; they are dropped per edge and recorded in
    rejected_edges (the enforce layer is a second safety net); but "the batch had independent
    clues yet not a single compliant edge" is treated as the model skipping the task and raises
    for a retry."""
    if not isinstance(result, dict):
        raise ValueError("Generator response is not a JSON object")
    raw_edges = result.get("edges")
    if raw_edges is None:
        raw_edges = result.get("relations") or []
    if not isinstance(raw_edges, list):
        raise ValueError("Generator 'edges' is not a list")
    allowed = set(batch["gene_ids"])
    valid_ids = set(batch.get("_ev_ids") or ())
    clue_pairs = set(batch.get("_ev_clue_pairs_independent") or ())
    edges: List[dict] = []
    rejected: List[dict] = []
    for entry in raw_edges:
        edge = normalize_edge_entry(entry, allowed)
        if edge is None:
            rejected.append({"reason": "invalid_entry"})
            continue
        problems: List[str] = []
        if not edge["evidence"]:
            problems.append("no_evidence_citation")
        elif any(x not in valid_ids for x in edge["evidence"]):
            problems.append("phantom_evidence_citation")
        if edge["relation"] in DIRECTIONAL_RELATIONS \
                and normalize_relation_key(edge["source"], edge["target"]) not in clue_pairs:
            problems.append("directional_without_clue")
        if problems:
            rejected.append({"reason": ",".join(problems),
                             "edge": {k: edge[k] for k in ("source", "target", "relation")}})
            continue
        edges.append(edge)
    if batch.get("produce_relations") and batch.get("_ev_clue_pairs_independent") and not edges:
        raise ValueError(
            "generator returned no valid edges although the batch has independent "
            "directional clues (task skipped)"
        )
    draft = (clean_text(result.get("draft_passage"))
             or clean_text(result.get("mechanism_text"))
             or clean_text(result.get("passage")))
    return {"batch_id": batch["batch_id"], "edges": edges, "draft_passage": draft,
            "rejected_edges": rejected}


def validate_reviewer_edges(result: Any, batch: dict, generator: dict) -> dict:
    """The Reviewer must return per-edge audits; downgrades only, no upgrades or new edges.

    - Every edge's gene pair must have appeared in the Generator draft (no new pairs);
    - A pair the Generator marked undirected must not be turned into a directional edge (no
      upgrades);
    - verdict is normalized to pass|revise.
    Empty edges (when the draft is non-empty) count as skipping the audit and raise for a
    retry."""
    if not isinstance(result, dict):
        raise ValueError("Reviewer response is not a JSON object")
    allowed = set(batch["gene_ids"])
    draft_pairs = {normalize_relation_key(e["source"], e["target"]) for e in generator["edges"]}
    draft_directional_pairs = {normalize_relation_key(e["source"], e["target"])
                               for e in generator["edges"]
                               if e["relation"] in DIRECTIONAL_RELATIONS}
    raw_edges = result.get("edges")
    if raw_edges is None:
        raw_edges = result.get("audited_edges") or []
    if not isinstance(raw_edges, list):
        raise ValueError("Reviewer 'edges' is not a list")
    edges: List[dict] = []
    for entry in raw_edges:
        edge = normalize_edge_entry(entry, allowed)
        if edge is None:
            continue
        pair = normalize_relation_key(edge["source"], edge["target"])
        if pair not in draft_pairs:
            continue  # a pair newly added by the review: drop it outright (no adding edges)
        if edge["relation"] in DIRECTIONAL_RELATIONS and pair not in draft_directional_pairs:
            edge = dict(edge)
            edge["relation"] = "undirected"  # no upgrades
            edge["verdict"] = "revise"
            edge["issues"] = list(dict.fromkeys(list(edge.get("issues") or []) + ["upgraded_direction_rejected"]))
        verdict = clean_text(entry.get("verdict")).lower() or "revise"
        if verdict not in {"pass", "revise"}:
            verdict = "revise"
        edge["verdict"] = verdict
        edge["revision"] = clean_text(entry.get("revision")) if verdict == "revise" else clean_text(entry.get("revision"))
        edge["issues"] = [clean_text(i) for i in entry.get("issues", []) if clean_text(i)]
        edges.append(edge)
    if generator["edges"] and not edges:
        raise ValueError(
            "reviewer returned no edge audit (edges list empty); "
            "review notes alone are not acceptable"
        )
    return {"batch_id": batch["batch_id"], "edges": edges,
            "review_notes": clean_text(result.get("review_notes"))}


def validate_narrator_schema(result: Any) -> dict:
    """Schema validation for the Narrator (checks empty text only; out-of-network checking
    happens in the narrate closure's feedback loop -- at temperature 0 pure retries loop
    forever, so violations must be fed back into the payload)."""
    if not isinstance(result, dict):
        raise ValueError("Narrator response is not a JSON object")
    text = (clean_text(result.get("module_passage"))
            or clean_text(result.get("passage"))
            or clean_text(result.get("mechanism_text")))
    if not text:
        raise ValueError("Narrator response has an empty module_passage")
    return {"module_passage": text}


# --------------------------------------------------------------------------- #
# plan-v2 step 6 wrap-up: convert final network edges into claims-perspective pseudo-assertions
# (reusing v1's expression_audit / evidence CSV / relations.tsv / overview machinery).
# --------------------------------------------------------------------------- #
def edge_pseudo_claim(edge: dict) -> dict:
    """Network edges -> pseudo-assertions. claim_summary uses RELATION_SUMMARY_VERB verbs so
    audit_claim_expression's regexes keep working (phosphorylate/ubiquitinate are not in the
    activation/repression regexes -> automatically skipped as non_directional, per the R6
    principle)."""
    verb = RELATION_SUMMARY_VERB.get(edge["relation"], edge["relation"])
    tier = edge.get("tier")
    return {
        "genes_involved": [edge["source"], edge["target"]],
        "claim_summary": f"{edge['source']} {verb} {edge['target']}" + (f" [{tier}]" if tier else ""),
        "verdict": edge.get("verdict", "revise"),
        "revision": "; ".join(edge.get("revisions") or []),
        "evidence": list(edge.get("evidence") or []),
        "issues": list(edge.get("issues") or []),
    }


def merge_network_outputs(final_edges: List[dict], universe: List[str]) -> dict:
    """claims = pseudo-assertions of the final network; gene_status = per-gene aggregation of
    edges' pass/revise."""
    claims = [edge_pseudo_claim(e) for e in final_edges]
    gene_status: Dict[str, dict] = {
        gid: {"pass": 0, "revise": 0, "claims": [], "notes": []} for gid in universe}
    for c, e in zip(claims, final_edges):
        for gid in c["genes_involved"]:
            if gid not in gene_status:
                continue
            gene_status[gid][c["verdict"]] = gene_status[gid].get(c["verdict"], 0) + 1
            gene_status[gid]["claims"].append(c["claim_summary"])
            if c["verdict"] == "revise" and c["revision"]:
                gene_status[gid]["notes"].append(c["revision"])
    for gid, st in gene_status.items():
        st["overall"] = "revise" if st["revise"] > 0 else ("pass" if st["pass"] > 0 else "not_mentioned")
    return {
        "claims": claims,
        "gene_status": gene_status,
        "n_pass": sum(1 for c in claims if c["verdict"] == "pass"),
        "n_revise": sum(1 for c in claims if c["verdict"] == "revise"),
    }


def validate_global_synth(response: dict) -> dict:
    """Minimal schema validation for Pass 2 output (empty narrative triggers a retry)."""
    if not clean_text(response.get("global_narrative")):
        raise ValueError("empty global_narrative")
    return response


# --------------------------------------------------------------------------- #
# Reporting (text-oriented: the mechanism passage + pass/revise audit).
# --------------------------------------------------------------------------- #
VERDICT_CN = {"pass": "pass", "revise": "revise", "not_mentioned": "not mentioned"}


def _gene_label(gene_id: str, gene_names: Dict[str, str]) -> str:
    name = gene_names.get(gene_id, "")
    return f"{gene_id}" + (f" ({name})" if name else "")


def render_mechanism_passage_txt(merged: dict) -> str:
    return (merged.get("final_text") or "").strip() + "\n"


def derive_relation_edges(claims: List[dict]) -> List[dict]:
    """Derive an undirected edge table from pass/revise claims (for Cytoscape)."""
    edges: List[dict] = []
    seen: set = set()
    for c in claims:
        genes = c.get("genes_involved", [])
        if len(genes) < 2:
            continue
        # Claim may name >2 genes; emit one edge per unordered pair.
        for i in range(len(genes)):
            for j in range(i + 1, len(genes)):
                key = normalize_relation_key(genes[i], genes[j])
                if key in seen:
                    continue
                seen.add(key)
                edges.append({
                    "gene_a": key[0], "gene_b": key[1],
                    "verdict": c["verdict"],
                    "claim_summary": c.get("claim_summary", ""),
                })
    return edges


# CSV column order: pass/revise summary columns first, gene evidence after; rank = position by
# final_score descending.
# expr_status/direction/log2fc_conservative/n_inconsistent_claims are the four expression-
# direction extension columns; basemean/expression_level are the two v2 expression-extension
# columns (baseMean quartile buckets).
GENE_EVIDENCE_COLUMNS = [
    "rank", "gene_id", "final_score", "category", "overall_verdict",
    "n_claims", "n_pass", "n_revise",
    "expr_status", "direction", "log2fc_conservative", "n_inconsistent_claims",
    "basemean", "expression_level",
    "evidence_category", "relevance_score", "theme_evidence_score", "ppi_support", "go_count",
    "function_rank", "Function", "Family", "Domains", "Subcellular_location",
    "Gene_Ontology", "Planteome_Annotations",
    "mapped_themes", "regulator_flags", "claim_evidence", "revise_notes", "claims",
]


def build_gene_evidence_rows(
    merged: dict,
    scores: Dict[str, float],
    categories: Dict[str, str],
    annotations_full: Dict[str, dict],
    rank_by_gene: Dict[str, dict],
    mappings: Dict[str, Dict[str, dict]],
    expr_index: Optional[Dict[str, dict]] = None,
    n_inconsistent: Optional[Dict[str, int]] = None,
) -> List[dict]:
    """One row per gene = pass/revise summary + all available evidence columns,
    ordered by geneprioritizer final_score DESC (then gene_id ASC)."""
    # Collect claim-level evidence per gene (deduped, in claim order).
    claim_ev: Dict[str, List[str]] = defaultdict(list)
    for c in merged.get("claims", []):
        ev = "; ".join(e for e in c.get("evidence", []) if clean_text(e))
        if not ev:
            continue
        for gid in c.get("genes_involved", []):
            claim_ev[gid].append(ev)

    rows: List[dict] = []
    for gid, st in merged.get("gene_status", {}).items():
        ann = annotations_full.get(gid, {})
        rank = rank_by_gene.get(gid, {})
        mapped = []
        for tid, m in sorted(mappings.get(gid, {}).items(), key=lambda kv: theme_sort_key(kv[0])):
            mapped.append(f"{tid}:{m['confidence']:.2f}:{m['mapping_source']}")
        flags = detect_regulator_flags(ann)
        # dedup claim evidence
        seen_ev: set = set()
        ev_list = [e for e in claim_ev.get(gid, []) if not (e in seen_ev or seen_ev.add(e))]
        e = (expr_index or {}).get(gid)
        rows.append({
            "exprStatus": e["expr_status"] if e else "missing",
            "exprDirection": e["direction"] if e else "",
            "log2fcConservative": e["logfc_conservative"] if e else "",
            "nInconsistentClaims": (n_inconsistent or {}).get(gid, 0),
            "basemean": e.get("basemean") if e else "",
            "expressionLevel": e.get("expression_level") if e else "",
            "gene_id": gid,
            "final_score": round(float(scores.get(gid, 0.0)), 4),
            "category": categories.get(gid, "") or clean_text(rank.get("category", "")),
            "overallVerdict": st.get("overall", ""),
            "nClaims": (st.get("pass", 0) or 0) + (st.get("revise", 0) or 0),
            "nPass": st.get("pass", 0) or 0,
            "nRevise": st.get("revise", 0) or 0,
            "evidenceCategory": clean_text(rank.get("evidence_category", "")),
            "relevanceScore": rank.get("relevance_score"),
            "themeEvidenceScore": rank.get("theme_evidence_score"),
            "ppiSupport": rank.get("ppi_support"),
            "goCount": rank.get("go_count"),
            "functionRank": clean_text(rank.get("function", "")),
            "Function": clean_text(ann.get("Function")),
            "Family": clean_text(ann.get("Family")),
            "Domains": clean_text(ann.get("Domains")),
            "Subcellular_location": clean_text(ann.get("Subcellular_location")),
            "Gene_Ontology": clean_text(ann.get("Gene Ontology")),
            "Planteome_Annotations": clean_text(ann.get("Planteome_Annotations")),
            "mappedThemes": ";".join(mapped),
            "regulatorFlags": ";".join(flags),
            "claimEvidence": " | ".join(ev_list),
            "reviseNotes": " | ".join(n for n in st.get("notes", []) if clean_text(n)),
            "claims": " | ".join(c for c in st.get("claims", []) if clean_text(c)),
        })
    rows.sort(key=lambda r: (-r["final_score"], r["gene_id"]))
    # Map internal camelCase keys -> CSV columns + add rank.
    out: List[dict] = []
    for idx, r in enumerate(rows, start=1):
        out.append({
            "rank": idx,
            "gene_id": r["gene_id"],
            "final_score": r["final_score"],
            "category": r["category"],
            "overall_verdict": r["overallVerdict"],
            "n_claims": r["nClaims"],
            "n_pass": r["nPass"],
            "n_revise": r["nRevise"],
            "expr_status": r["exprStatus"],
            "direction": r["exprDirection"],
            "log2fc_conservative": r["log2fcConservative"],
            "n_inconsistent_claims": r["nInconsistentClaims"],
            "basemean": r["basemean"],
            "expression_level": r["expressionLevel"],
            "evidence_category": r["evidenceCategory"],
            "relevance_score": r["relevanceScore"],
            "theme_evidence_score": r["themeEvidenceScore"],
            "ppi_support": r["ppiSupport"],
            "go_count": r["goCount"],
            "function_rank": r["functionRank"],
            "Function": r["Function"],
            "Family": r["Family"],
            "Domains": r["Domains"],
            "Subcellular_location": r["Subcellular_location"],
            "Gene_Ontology": r["Gene_Ontology"],
            "Planteome_Annotations": r["Planteome_Annotations"],
            "mapped_themes": r["mappedThemes"],
            "regulator_flags": r["regulatorFlags"],
            "claim_evidence": r["claimEvidence"],
            "revise_notes": r["reviseNotes"],
            "claims": r["claims"],
        })
    return out


def write_gene_evidence_csv(path: Path, rows: List[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=GENE_EVIDENCE_COLUMNS, extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


def render_mechanism_overview_md(merged: dict, gene_names: Dict[str, str], background: dict, manifest: dict, gene_scores: Optional[Dict[str, float]] = None) -> str:
    """Human-readable Chinese overview: the audited mechanism passage + per-gene
    pass/revise summary + per-claim pass/revise detail. Entry point for a reader.

    The pass/revise table is ordered by geneprioritizer final_score DESC (matching
    the 03_final CSV), with rank + final_score columns."""
    gene_status = merged["gene_status"]
    gene_scores = gene_scores or {}
    lines: List[str] = ["# Gene Mechanism Inference Overview", ""]
    lines.append(f"- Experimental background: {background.get('raw', '').splitlines()[0] if background.get('raw') else ''}")
    lines.append(f"- Phenotype keywords: {', '.join(background.get('phenotype_terms') or []) or '(none extracted)'}")
    lines.append(f"- Analysis scope: {manifest.get('analysis_scope', '')} ({manifest.get('n_universe_genes', 0)} genes / {merged.get('n_batches', 0)} batches)")
    lines.append(f"- Models: generator {manifest.get('generator_model')} / reviewer {manifest.get('reviewer_model') or 'disabled'}")
    lines.append(f"- Review outcome: {merged.get('n_pass', 0)} passed, {merged.get('n_revise', 0)} revised")
    # Literature extension: retrieval/summary coverage (hidden with --no-literature).
    lit = manifest.get("literature") or {}
    if lit.get("enabled"):
        src_counts = lit.get("source_counts") or {}
        src_text = " / ".join(f"{name} {n}" for name, n in sorted(src_counts.items())) or "0 from all four sources"
        lines.append(f"- Literature evidence: {lit.get('n_genes_with_lit', 0)}/{lit.get('n_genes_universe', 0)} "
                     f"genes have literature summaries ({lit.get('n_papers_retrieved_total', 0)} papers retrieved across four sources: {src_text}; "
                     f"{lit.get('n_papers_kept_total', 0)} kept after LLM filtering by annotation/GO/KEGG relevance + phenotype conditional rules; "
                     f"literature only supports undirected associations and narrative background; directional edges still require internal independent clues)")
    lines.append("")
    lines.append("## 1. Gene pass / revise summary (sorted by final_score)")
    lines.append("")
    lines.append("| Rank | Gene | final_score | Claims involved | Pass | Revise | Verdict |")
    lines.append("|------|------|-------------|---------|------|------|--------|")
    ordered = sorted(gene_status.keys(), key=lambda g: (-(gene_scores.get(g, 0.0)), g))
    for rank, gid in enumerate(ordered, start=1):
        st = gene_status[gid]
        total = st.get("pass", 0) + st.get("revise", 0)
        score = gene_scores.get(gid, 0.0)
        lines.append(f"| {rank} | `{_gene_label(gid, gene_names)}` | {score:.4f} | {total} | {st.get('pass', 0)} | {st.get('revise', 0)} | {VERDICT_CN.get(st.get('overall'), st.get('overall'))} |")
    lines.append("")
    lines.append("## 2. Reviewed mechanism text (regulatory relationships among genes)")
    lines.append("")
    lines.append((merged.get("final_text") or "(empty)").strip())
    lines.append("")
    lines.append("## 3. Per-claim pass / revise details")
    lines.append("")
    if not merged.get("claims"):
        lines.append("(review produced no entries)")
    for i, c in enumerate(merged.get("claims", []), 1):
        genes = ", ".join(f"`{g}`" for g in c.get("genes_involved", [])) or "(no genes specified)"
        lines.append(f"   - Claim: {c.get('claim_summary', '')}")
        if c["verdict"] == "revise" and c.get("revision"):
            lines.append(f"   - Revision: {c['revision']}")
        if c.get("evidence"):
            lines.append(f"   - Evidence: {'; '.join(c['evidence'])}")
        if c.get("issues"):
            lines.append(f"   - Triggered rules: {'; '.join(c['issues'])}")
    lines.append("")
    lines.append("## 4. Reading guide")
    lines.append("")
    lines.append("- All protein-protein interactions (PPI) in the final network are **computational predictions** with no direction; sources without regulator-flag support make no activation/repression/modification claims.")
    lines.append("- This dataset has empty Planteome phenotype annotations; all phenotype/disease-resistance associations are hypothetical statements.")
    lines.append("")
    # plan-v2 steps 6/7: network statistics + text out-of-network rate (the hard-validation result of triples ⊆ edges).
    quality = manifest.get("quality") or {}
    if quality:
        lines += [
            "## 5. Quality diagnostics",
            "",
            f"- Total network edges: **{quality.get('n_edges', 0)}** (directed {quality.get('n_directional', 0)})",
            f"- Evidence-tier distribution: **{quality.get('tier_distribution', {})}**",
            f"- Conflicting edges (same pair, multiple directions, adjudicated): **{quality.get('n_conflicts', 0)}**",
            f"- Directional text triples: **{quality.get('n_text_triples', 0)}**, out-of-network (not in the network): **{quality.get('n_beyond_network', 0)}**",
            "",
        ]
    return "\n".join(lines)


def render_review_issues_md(merged: dict) -> str:
    """Summary of the pass/revise audit (the 'issues found in review')."""
    lines = ["# Review Issues Summary (pass / revise)", ""]
    lines.append("## Statistics")
    lines.append("")
    lines.append(f"- Claims passed (pass): {merged.get('n_pass', 0)}")
    lines.append(f"- Claims revised (revise): {merged.get('n_revise', 0)}")
    revise_claims = [c for c in merged.get("claims", []) if c.get("verdict") == "revise"]
    lines.append("")
    lines.append("## Revised claims (revise)")
    lines.append("")
    if not revise_claims:
        lines.append("(none)")
    for i, c in enumerate(revise_claims, 1):
        genes = ", ".join(f"`{g}`" for g in c.get("genes_involved", [])) or "(unspecified)"
        lines.append(f"{i}. {genes} — {c.get('claim_summary', '')}")
        if c.get("revision"):
            lines.append(f"   - Revision: {c['revision']}")
        if c.get("issues"):
            lines.append(f"   - Triggered rules: {'; '.join(c['issues'])}")
    lines.append("")
    lines.append("## Per-gene revision notes")
    lines.append("")
    any_note = False
    for gid in sorted(merged.get("gene_status", {}).keys()):
        notes = merged["gene_status"][gid].get("notes", [])
        if notes:
            any_note = True
            lines.append(f"- **`{gid}`**: " + "; ".join(notes))
    if not any_note:
        lines.append("(none)")
    lines.append("")
    return "\n".join(lines)


def render_readme_md(manifest: dict) -> str:
    lines = [
        "# mechanism_agent_gene v2 (network-first) result directory",
        "",
        f"Analysis scope: **{manifest.get('analysis_scope', '')}** ({manifest.get('n_universe_genes', 0)} genes / "
        f"{manifest.get('n_batches', 0)} batches); models: generator {manifest.get('generator_model')} / reviewer {manifest.get('reviewer_model') or 'disabled'}.",
        "",
        "Pipeline: **evidence graph → direction clues → ① Generator proposes structured directed-edge hypotheses (each edge cites evidence IDs) "
        "→ ② Reviewer audits edges with evidence disjointness + local five-rule hard validation → ③ assemble the directed network (S0-S3 graded) "
        "→ the Narrator writes mechanism text around the network (triples ⊆ edges)**. Zero external TF databases.",
        "",
        "This directory is organized as **evidence → generation → review → final results → global** (directory/file names are all in English):",
        "",
        "```",
        "00_evidence/          Evidence graph: nodes/undirected edges/direction clues, all evidence entries carry citable IDs",
        "01_generator/         Step ①: the Generator's structured edge hypotheses + draft passage",
        "02_review/            Step ②: Reviewer edge audits + local hard-validation violation records",
        "03_final/             Step ③: final directed network + mechanism text around the network + pass/revise",
        "04_global/            Pass 2: module summaries + cross-module global narrative (--global-synthesis)",
        "```",
        "",
        "## Recommended reading order",
        "",
        "1. **`overview.md`** (this directory's root) -- network statistics + final mechanism text + gene pass/revise table + per-edge details.",
        "2. **`03_final/directed_network.tsv`** -- the primary product: a directed, per-edge evidence-cited network edge table.",
        "3. To see how it was produced: `00_evidence/` (evidence and clues) → `01_generator/` (edge hypotheses) → `02_review/` (what was audited).",
        "",
        "## Directory details",
        "",
        "| Path | Stage | Content |",
        "|------|------|------|",
        "| `overview.md` | — | Network statistics + final mechanism text + gene pass/revise summary + per-edge details (most intuitive) |",
        "| `00_evidence/evidence_graph.json` | Evidence | Nodes/undirected edges/direction clues (EV-*/CLUE-* entries, traceable to source) |",
        "| `01_generator/batch_*.json` | ① Generate | Generator output: `edges` (structured edge hypotheses) + `draft_passage` |",
        "| `02_review/batch_*_reviewer.json` | ② Review | Reviewer output: per-edge pass/revise + revisions |",
        "| `02_review/edge_enforcement.json` | ② Review | Local five-rule hard-validation violation details (phantom citations / sign conflicts / unauthorized directions etc.) |",
        "| `02_review/review_issues.md` | ② Review | List of revised (revise) edges + per-gene revision notes |",
        "| `03_final/directed_network.tsv` | ③ Final | **Primary product**: source/target/relation/tier/evidence/logfc consistency |",
        "| `03_final/network_summary.json` | ③ Final | Network statistics: tier distribution / relation distribution / modules / hubs / conflicts |",
        "| `03_final/mechanism_text.md|.txt` | ③ Final | Mechanism text around the network (Narrator; .md includes a draft comparison) |",
        "| `03_final/gene_pass_revise.json` | ③ Final | Each gene's pass/revise statistics (aggregated per edge) |",
        "| `03_final/gene_pass_revise_evidence.csv` | ③ Final | Per-gene pass/revise + all evidence (scores/annotations/themes/regulator_flags) |",
        "| `03_final/relations.tsv` | ③ Final | Claims-perspective undirected comparison edge table (importable into Cytoscape) |",
        "| `batches/batch_*.json` | Traceability | Batch definitions + local evidence (the parts not sent to the LLM) |",
        "| `errors/` | — | LLM call failure records (normally empty) |",
        "| `run_manifest.json` | — | Full metadata of this run |",
    ]
    # Literature extension: when enabled, append the 00_literature/ directory explanation and detail rows (hidden with --no-literature).
    lit_enabled = bool(manifest.get("literature", {}).get("enabled"))
    if lit_enabled:
        fence = lines.index("00_evidence/          Evidence graph: nodes/undirected edges/direction clues, all evidence entries carry citable IDs")
        lines.insert(fence + 1,
                     "00_literature/        Literature retrieval + LLM summaries (EV-LIT-<gene> citable evidence; disabled by --no-literature)")
        row = lines.index("| `00_evidence/evidence_graph.json` | Evidence | Nodes/undirected edges/direction clues (EV-*/CLUE-* entries, traceable to source) |")
        lines.insert(row + 1,
                     "| `00_literature/<gene>.json`, `00_literature/literature_summary.json` | Literature | Per-gene Europe PMC/PubMed/OpenAlex/Crossref four-source retrieval (no paper cap) + LLM relevance filtering (annotation/GO/KEGG + phenotype conditions) + English summaries (EV-LIT-<gene> citable IDs) |")
    if manifest.get("expression"):
        lines.append("| `03_final/expression_audit.json` | ③ Final | Local (no-LLM) edge direction-consistency audit: consistent/INCONSISTENT counts |")
        lines.append("| the expr_* columns of `gene_pass_revise_evidence.csv` | ③ Final | Per-gene expr_status / direction / log2fc_conservative / n_inconsistent_claims |")
    if manifest.get("global_synthesis", {}).get("enabled"):
        lines.append("| `04_global/global_narrative.md` | Pass 2 | Cross-module global narrative (synthesized from module summaries) |")
        lines.append("| `04_global/module_summaries.json` | Pass 2 | Deterministic summary per module (members/edge count/grading/hubs) |")
    lines += [
        "",
        "## Key conventions",
        "",
        "- The only source of directional edges is annotation clues + expression sign consistency; PPI/shared themes only provide undirected associations.",
        "- Directional assertions in the text must correspond to a network edge (hard-validated by the validator; violations trigger a retry).",
        "- The S tier counts internal evidence sources only (clues/associations/expression consistency); S0=undirected, S1=clue only, S2=two sources, S3=three sources.",
        "- This dataset has empty Planteome phenotype annotations; all phenotype/disease-resistance associations are hypothetical statements.",
        "",
    ]
    if lit_enabled:
        anchor = lines.index("- The only source of directional edges is annotation clues + expression sign consistency; PPI/shared themes only provide undirected associations.")
        lines.insert(anchor + 1,
                     "- Literature summaries (EV-LIT-*) only support undirected associations and background narration; directional-edge judgment does not use literature evidence.")
    return "\n".join(lines)


# --------------------------------------------------------------------------- #
# Main orchestrator.
# --------------------------------------------------------------------------- #
def prepare_batches(output_base: Path, background: dict, config: dict) -> List[dict]:
    # Input paths: new layout (<Agent>/<stage>/) first, old directory names (evidence_agent/ etc.) as fallback
    evidence_dir = resolve_input(output_base, "evidence")
    rank_path = resolve_input(output_base, "rank", "gene_rank.json")
    themes_path = resolve_input(output_base, "themes", "Thememiner.json")
    required = [
        evidence_dir / "final_mapping.json",
        evidence_dir / "genes_with_planteome_annotations.json",
        themes_path,
        rank_path,
    ]
    missing = [str(p) for p in required if not p.exists()]
    if missing:
        raise FileNotFoundError("Missing Stage 3 inputs:\n  - " + "\n  - ".join(missing))

    annotations = annotation_index(evidence_dir / "genes_with_planteome_annotations.json")
    mappings = mapping_index(evidence_dir / "final_mapping.json")
    themes = theme_index(themes_path)
    # Theme scope: by default keep only each gene's highest-confidence theme (payload slimming;
    # averaging 6-7 full themes per 10 genes once pushed the reviewer payload to ~40KB and
    # triggered GLM empty responses);
    # all themes are kept only when reduce_top_theme=False is set explicitly.
    if config.get("reduce_top_theme", True):
        mappings = reduce_mappings_to_top_conf(
            mappings, load_theme_confidence(evidence_dir / "theme_gene_pairs.json"))
        log("Theme scope: each gene reduced to its top-confidence theme")
    else:
        log("Theme scope: ALL themes per gene (no reduction)")
    rank_entries = parse_rank_entries(rank_path)

    # Ranking source: 5_Gene_Rank's stage2_final_ranking.csv (RRA ranks) first;
    # fall back to gene_rank.json's final_score ordering when missing.
    rank_csv = resolve_input(output_base, "rank_csv", "stage2_final_ranking.csv")
    ranked_order = parse_rank_csv(rank_csv) if rank_csv.is_file() else None
    log(f"Ranking source: {rank_csv} [{len(ranked_order)} genes, RRA rank order]"
        if ranked_order else
        f"Ranking source: {rank_path} (final_score; stage2_final_ranking.csv not found)")

    # Load ranking info (for rank-aware network centrality adjustment)
    # Tolerant numeric parsing: empty strings/missing columns/non-numeric all take the default.
    # (The old row.get(key, default) only guarded against missing columns, not empty strings;
    # this dataset's all-empty rank_expression
    # once made every row's float("") raise ValueError, the except dropped whole rows,
    # rank_info loaded 0 genes, and the centrality adjustment silently failed)
    def _num(row: dict, key: str, default):
        s = str(row.get(key, "")).strip()
        if not s:
            return default
        try:
            return float(s)
        except ValueError:
            return default

    rank_info = {}
    if rank_csv.is_file():
        with rank_csv.open(newline="", encoding="utf-8-sig") as fh:
            for row in csv.DictReader(fh):
                gid = clean_text(row.get("gene_id"))
                if gid:
                    rank_info[gid] = {
                        "rank": int(_num(row, "rank", 999)),
                        "rank_evidence": _num(row, "rank_evidence", 999),
                        "rank_network": _num(row, "rank_network", 999),
                        "rank_expression": _num(row, "rank_expression", 999),
                        "evidence_raw": _num(row, "evidence_raw", 0),
                        "network_degree": int(_num(row, "network_degree", 0)),
                        # display_id (e.g. BnaWRKY40.C06): the symbol fallback source for literature retrieval.
                        "display_id": clean_text(row.get("display_id")),
                    }
        log(f"Loaded ranking info for {len(rank_info)} genes (for centrality adjustment)")
    config["_rank_info"] = rank_info

    input_genes = load_input_genes(Path(config["input_genes"]) if config.get("input_genes") else None)
    raw_gene_ids = config.get("gene_ids")
    if isinstance(raw_gene_ids, str):
        gene_ids = [g.strip() for g in raw_gene_ids.split(",") if g.strip()] or None
    else:
        gene_ids = list(raw_gene_ids) if raw_gene_ids else None
    top_n = config.get("top_n")
    universe, scores, categories, degraded, truncated, explicit_scope = build_gene_universe(
        gene_ids, input_genes, top_n, annotations, rank_entries, int(config["max_genes"]),
        top_families=config.get("top_families"), ranked_order=ranked_order,
    )
    if not universe:
        raise ValueError("No genes survived gene_ids/input_genes/top-families/top-n ∩ annotation coverage")
    if gene_ids:
        scope_note = "gene_ids list"
    elif input_genes:
        scope_note = "input_genes list"
    elif config.get("top_families"):
        scope_note = f"top-{config['top_families']} families by summed final_score"
    elif top_n:
        scope_note = f"top-{top_n} by RRA rank (stage2_final_ranking)"
    else:
        scope_note = f"stage2_final_ranking top-{DEFAULT_TOP_N} (default)"
    log(f"Gene universe: {len(universe)} genes (scope: {scope_note})"
        + (f" (truncated to --max-genes {config['max_genes']})" if truncated else "")
        + (" [cohort batching: all genes share context]" if explicit_scope else ""))

    # Family statistics for --top-families mode (for the manifest; family aggregation over universe members).
    if config.get("top_families"):
        fam_of = {g: extract_gene_family(annotations.get(g, {})) for g in universe}
        fam_stats: Dict[str, Dict[str, float]] = defaultdict(lambda: {"n_genes": 0, "sum_score": 0.0})
        for g, f in fam_of.items():
            if f:
                fam_stats[f]["n_genes"] += 1
                fam_stats[f]["sum_score"] += scores.get(g, 0.0)
        config["_top_families_stats"] = {
            "n_families_requested": int(config["top_families"]),
            "n_universe": len(universe),
            "families": sorted(
                ({"family": f, **v} for f, v in fam_stats.items()),
                key=lambda x: (-x["sum_score"], x["family"])),
        }

    ppi_edges = load_ppi_edges(output_base)
    ppi_pairs_all = {normalize_relation_key(a, b): s for (a, b), s in ppi_edges.items()}
    adj, ppi_pairs, shared = build_pair_graph(
        universe, ppi_pairs_all, mappings, float(config["ppi_edge_min"]), float(config.get("shared_theme_conf_min", 0.75))
    )

    # Expression-direction extension (plan.txt §2.3): mount the expression index after loading
    # annotations/mappings/themes/rank_entries/ppi_edges.
    expr_index: Dict[str, dict] = load_expr_index_from_config(config)
    deg_tables = list(config.get("deg_tables") or [])
    if deg_tables:
        n_hit = sum(1 for g in universe if g in expr_index)
        status_counts = Counter(expr_index[g]["expr_status"] for g in universe if g in expr_index)
        log(f"Expression index: {n_hit}/{len(universe)} universe genes covered by "
            f"{len(deg_tables)} DEG table(s); status_counts={dict(status_counts)}")
        if n_hit < len(universe):
            log(f"Warning: {len(universe) - n_hit} universe genes have no DEG record "
                f"(ID namespace mismatch?) -> expr_status=missing")

    # plan-v2 steps 2/3: evidence graph (all non-TF information normalized into citable
    # entries) + direction clues.
    evidence_graph = build_evidence_graph(
        universe, annotations, ppi_pairs, shared, expr_index, scores, categories,
    )
    clues, clue_stats = mine_directional_clues(evidence_graph, annotations, expr_index)
    log(f"Evidence graph: {evidence_graph['stats']}")
    log(f"Directional clues: {clue_stats}")

    # Literature extension: per-gene four-source (Europe PMC/PubMed/OpenAlex/Crossref)
    # retrieval + LLM summaries -> EV-LIT-<gene> evidence.
    # dry_run skips it (keeping the "0 LLM calls" promise); with --no-literature the original
    # path is used entirely.
    lit_records: Dict[str, dict] = {}
    if config.get("literature_enabled") and not config.get("dry_run"):
        lit_dir = output_base / (config.get("mechanism_dir") or "Mechanism_Agent") / "00_literature"
        lit_model = config.get("literature_model") or config.get("model") or DEFAULT_MODEL
        # Symbol fallback source: the ranking table's display_id (datasets whose annotations lack Gene Names rely on it).
        display_ids = {gid: info["display_id"] for gid, info in rank_info.items()
                       if info.get("display_id")}
        lit_records, lit_stats = run_literature_stage(
            universe, annotations, background, config, lit_dir,
            config.get("api_url") or DEFAULT_API_URL,
            config.get("api_key") or DEFAULT_API_KEY, lit_model,
            symbol_overrides=display_ids)
        config["_lit_stats"] = lit_stats
        n_lit = add_literature_evidence(evidence_graph, lit_records)
        log(f"Literature evidence: {n_lit} EV-LIT entries -> evidence graph")
    config["_lit_summaries"] = lit_records

    # plan-v2: batching falls back to component/cohort modes (regulon batching was removed with the TF data).
    batches = build_batches(
        universe, adj, scores, int(config["batch_size"]), int(config["batch_overlap"]),
        force_cohort=explicit_scope, ranked_order=ranked_order,
    )

    relation_mode = config.get("relation_mode", "both")
    produce_relations_global = relation_mode != "effects_only"

    clue_pairs_independent = {
        normalize_relation_key(c["pair"][0], c["pair"][1])
        for c in clues if c["independent"]
    }
    association_pairs = {normalize_relation_key(e["gene_a"], e["gene_b"]) for e in evidence_graph["edges"]}

    for batch in batches:
        # Poor-information Generator: function text only (the poor-information principle is kept;
        # annotation detail still goes only to the Reviewer).
        batch["_annotations"] = {gid: gene_function_payload(annotations.get(gid, {}), GEN_FIELD_CHARS) for gid in batch["gene_ids"]}
        batch["_annotations_full"] = {gid: annotations.get(gid, {}) for gid in batch["gene_ids"]}
        batch["_categories"] = {gid: categories.get(gid, "") for gid in batch["gene_ids"]}
        batch["_scores"] = {gid: scores.get(gid, 0.0) for gid in batch["gene_ids"]}
        # RRA rank (used by rank-aware evidence truncation / the payload's rra_rank field)
        batch["_rra_rank"] = {gid: int(rank_info.get(gid, {}).get("rank", 999) or 999)
                              for gid in batch["gene_ids"]}
        batch["produce_relations"] = (not batch["effects_only"]) and produce_relations_global
        # This batch's expression records (local evidence; used by Reviewer facts and batches/*.json).
        batch["_expr"] = {gid: expr_index[gid] for gid in batch["gene_ids"] if gid in expr_index}
        batch["_expr_available"] = bool(expr_index)
        # Literature-summary slices: visible to Generator/Narrator; the Reviewer stays evidence-disjoint (not given).
        batch["_lit"] = {gid: lit_records[gid] for gid in batch["gene_ids"] if gid in lit_records}
        # Evidence-graph slices: in-batch undirected associations + in-batch clues + the legal citation ID set.
        batch_gene_set = set(batch["gene_ids"])
        batch["_ev_edges"] = [e for e in evidence_graph["edges"]
                              if e["gene_a"] in batch_gene_set and e["gene_b"] in batch_gene_set]
        batch["_ev_clues"] = [c for c in clues
                              if c["pair"][0] in batch_gene_set and c["pair"][1] in batch_gene_set]
        batch["_ev_clue_pairs_independent"] = {
            normalize_relation_key(c["pair"][0], c["pair"][1])
            for c in batch["_ev_clues"] if c["independent"]}
        batch["_ev_ids"] = set()
        for gid in batch["gene_ids"]:
            node = next(n for n in evidence_graph["nodes"] if n["gene_id"] == gid)
            batch["_ev_ids"].update(node["evidence_ids"])
        for e in batch["_ev_edges"]:
            batch["_ev_ids"].update(e["evidence_ids"])
        for c in batch["_ev_clues"]:
            batch["_ev_ids"].add(c["clue_id"])

    config["_themes"] = themes
    config["_mappings"] = mappings
    config["_gene_names"] = {gid: clean_text(annotations.get(gid, {}).get("Gene Names")) for gid in universe}
    # Unambiguous short symbols -> gene_id, for triple extraction in narration validation.
    config["_gene_aliases"] = build_gene_alias_index(config["_gene_names"])
    # For 03_final's gene_pass_revise_evidence.csv: per-gene score/classification/annotation/ranking entries.
    config["_scores"] = scores
    config["_categories"] = categories
    config["_annotations_full"] = {gid: annotations.get(gid, {}) for gid in universe}
    config["_rank_by_gene"] = {clean_text(r.get("gene_id", "")): r for r in rank_entries}
    config["_n_ppi_edges_total"] = len(ppi_pairs_all)
    config["_n_universe"] = len(universe)
    config["_universe"] = universe
    config["_expr_index"] = expr_index
    config["_evidence_graph"] = evidence_graph
    config["_clues"] = clues
    config["_clue_stats"] = clue_stats
    config["_clue_pairs_independent"] = clue_pairs_independent
    config["_association_pairs"] = association_pairs
    config["_degraded"] = degraded
    config["_truncated"] = truncated
    config["_explicit_scope"] = explicit_scope
    config["_scope_note"] = scope_note
    config["_phenotype_source"] = background.get("phenotype_source")
    return batches


def run_mechanism_gene_centric(config: dict) -> dict:
    output_base = Path(config["output_name"]).resolve()
    background_path = Path(config["background"]).resolve()
    if not background_path.exists():
        raise FileNotFoundError("Stage 3 requires config['background'] pointing to a non-empty background file")
    background = parse_background(background_path.read_text(encoding="utf-8"))
    if not background["raw"]:
        raise ValueError(f"Background file is empty: {background_path}")

    mechanism_dir = output_base / (config.get("mechanism_dir") or "Mechanism_Agent")
    # Clear stale outputs so the directory always reflects one coherent run
    # (avoids the old/new-structure confusion of half-overwritten results).
    # Literature cache 00_literature/ exception: move it aside first, clean, then move back (reruns skip re-retrieval).
    lit_cache_keep: Optional[Path] = None
    if config.get("clear_output", True) and mechanism_dir.exists():
        if config.get("literature_enabled") and (mechanism_dir / "00_literature").exists():
            lit_cache_keep = output_base / f".{mechanism_dir.name}_00_literature_keep"
            if lit_cache_keep.exists():
                shutil.rmtree(lit_cache_keep)
            shutil.move(str(mechanism_dir / "00_literature"), str(lit_cache_keep))
        shutil.rmtree(mechanism_dir)
        log(f"Cleared existing output directory: {mechanism_dir}")
    # Three-stage layout: 01_generator (first-pass LLM) -> 02_review (audit) -> 03_final (final).
    batches_dir = mechanism_dir / "batches"
    gen_dir = mechanism_dir / "01_generator"
    rev_dir = mechanism_dir / "02_review"
    final_dir = mechanism_dir / "03_final"
    errors_dir = mechanism_dir / "errors"
    for directory in (mechanism_dir, batches_dir, gen_dir, rev_dir, final_dir, errors_dir):
        directory.mkdir(parents=True, exist_ok=True)
    if lit_cache_keep is not None:
        lit_cache_keep.rename(mechanism_dir / "00_literature")
        log(f"Literature cache preserved across clear: {mechanism_dir / '00_literature'}")

    if config.get("evidence_top_k") is not None:
        log("Deprecation: --evidence-top-k is ignored; use --batch-size / --max-genes instead.")

    generator_api_url = config.get("generator_api_url") or config.get("api_url") or DEFAULT_API_URL
    generator_api_key = config.get("generator_api_key") or config.get("api_key") or DEFAULT_API_KEY
    generator_model = config.get("generator_model") or config.get("model") or DEFAULT_MODEL
    reviewer_api_url = config.get("reviewer_api_url") or config.get("api_url") or DEFAULT_API_URL
    reviewer_api_key = config.get("reviewer_api_key") or config.get("api_key") or DEFAULT_API_KEY
    reviewer_model = config.get("reviewer_model") or config.get("model") or DEFAULT_MODEL
    no_review = bool(config.get("no_review", False))
    # Defaults are no longer built into source: missing config produces a clear error pointing to main/.env.
    if not generator_api_url or not generator_api_key or not generator_model:
        raise ValueError(
            "Generator LLM config incomplete: set GLM_BASE_URL / GLM_API_KEY / "
            "GLM_MODEL_NAME in main/.env (or export them, or pass "
            "--api_url / --api_key / --model)"
        )
    if not no_review and (not reviewer_api_url or not reviewer_api_key or not reviewer_model):
        raise ValueError(
            "Reviewer LLM config incomplete: set GLM_BASE_URL / GLM_API_KEY / "
            "GLM_MODEL_NAME in main/.env (or export them, or pass --reviewer-*)"
        )
    log(f"LLM config (GLM_* from process env or {PROJECT_ROOT / '.env'}): "
        f"api_url={generator_api_url}, generator_model={generator_model}"
        + ("" if no_review else f", reviewer_model={reviewer_model}"))

    batches = prepare_batches(output_base, background, config)
    themes: Dict[str, dict] = config["_themes"]
    mappings = config["_mappings"]
    evidence_graph: dict = config["_evidence_graph"]
    expr_index_run: Dict[str, dict] = config.get("_expr_index") or {}

    log(f"Prepared {len(batches)} batches "
        f"(effects_only={sum(1 for b in batches if b['effects_only'])}, "
        f"with_relations={sum(1 for b in batches if b['produce_relations'])}); "
        f"PPI edges available={config['_n_ppi_edges_total']}; "
        f"phenotype_source={config['_phenotype_source']}")

    # plan-v2 steps 2/3: write the evidence graph and clues to disk (00_evidence/, offline traceable).
    write_json(mechanism_dir / "00_evidence" / "evidence_graph.json", {
        "schema_version": SCHEMA_VERSION,
        "stats": evidence_graph["stats"],
        "clue_stats": config["_clue_stats"],
        "nodes": evidence_graph["nodes"],
        "edges": evidence_graph["edges"],
        "clues": config["_clues"],
        "literature": [{"id": lit_evidence_id(gid), "gene": gid,
                        "n_retrieved": r["n_papers"], "n_kept": r.get("n_kept", 0),
                        "pmids": r["pmids"]}
                       for gid, r in (config.get("_lit_summaries") or {}).items()],
    })

    for batch in batches:
        batch_record = {
            "schema_version": SCHEMA_VERSION,
            "batch_id": batch["batch_id"],
            "effects_only": batch["effects_only"],
            "produce_relations": batch["produce_relations"],
            "batch_kind": "cohort" if config.get("_explicit_scope") else "component",
            "gene_ids": batch["gene_ids"],
            "gene_scores": batch["_scores"],
            "gene_categories": batch["_categories"],
            "n_evidence_pairs": len(batch["_ev_edges"]),
            "n_directional_clues": len(batch["_ev_clues"]),
        }
        # plan.txt §2.3: write the expression aggregation into the local batch record (not into the
        # LLM payload), for offline verification of load_expression's aggregation.
        if batch.get("_expr_available"):
            batch_record["expression"] = {
                gid: batch["_expr"][gid] for gid in batch["gene_ids"] if gid in batch["_expr"]
            }
            batch_record["expression_missing_gene_ids"] = [
                gid for gid in batch["gene_ids"] if gid not in batch["_expr"]
            ]
        write_json(batches_dir / f"batch_{batch['batch_id']}.json", batch_record)

    # --dry-run: after batch records are written, print the plan and exit (0 LLM).
    if config.get("dry_run"):
        log(f"Dry run: {len(batches)} batches planned (0 LLM calls); records in {batches_dir}")
        for b in batches:
            log(f"  {b['batch_id']} kind={b.get('batch_kind') or ('cohort' if config.get('_explicit_scope') else 'component')} "
                f"size={len(b['gene_ids'])} ev_pairs={len(b['_ev_edges'])} clues={len(b['_ev_clues'])} "
                f"effects_only={b['effects_only']}")
        return {"dry_run": True, "n_batches": len(batches), "batches_dir": str(batches_dir),
                "evidence_stats": evidence_graph["stats"], "clue_stats": config.get("_clue_stats") or {}}

    generator_workers = max(1, int(config.get("generator_workers", 8)))
    reviewer_workers = max(1, int(config.get("reviewer_workers", 8)))
    pair_evidence_max = int(config.get("pair_evidence_max", DEFAULT_PAIR_EVIDENCE_MAX))
    gene_aliases: Dict[str, str] = config.get("_gene_aliases") or {}

    def run_enforce(bid: str, edges: List[dict], batch: dict) -> Tuple[List[dict], List[dict]]:
        """plan-v2 step 5: local five-rule hard validation (no LLM; downgrade in place and record)."""
        return enforce_edges(
            edges, set(batch.get("_ev_ids") or ()),
            set(batch.get("_ev_clue_pairs_independent") or ()),
            expr_index_run, evidence_graph["flags_by_gene"],
        )

    def generate(batch: dict) -> dict:
        bid = batch["batch_id"]
        output = None
        try:
            payload = build_generator_payload(
                batch, background, batch["produce_relations"], themes, mappings, pair_evidence_max,
                rra_ranks=batch.get("_rra_rank"))
            output = call_json_llm(generator_system(), payload, generator_api_url, generator_api_key, generator_model, f"Generator {bid}", thinking_enabled=config.get("thinking_enabled", False), validator=lambda r: validate_generator_edges(r, batch))
            generator = output  # already validated inside the retry loop
            write_json(gen_dir / f"batch_{bid}.json", generator)
            return {"status": "success", "batch": batch, "generator": generator}
        except Exception as error:
            failure = {"phase": "generator", "batch_id": bid, "error": f"{type(error).__name__}: {error}", "parsed_response": output}
            write_json(errors_dir / f"generator_batch_{bid}.json", failure)
            log(f"Generator {bid} failed: {failure['error']}")
            return {"status": "failed", "batch_id": bid, "error": f"Generator {failure['error']}"}

    log(f"Generator phase: {len(batches)} batches, workers={generator_workers}, model={generator_model}")
    generated: List[dict] = []
    with ThreadPoolExecutor(max_workers=generator_workers) as executor:
        futures = [executor.submit(generate, batch) for batch in batches]
        for future in as_completed(futures):
            result = future.result()
            log(f"Generator {result.get('batch_id') or result.get('batch', {}).get('batch_id')}: {result['status']}")
            generated.append(result)

    reviewed: List[dict] = []
    enforcement_records: List[dict] = []
    if no_review:
        for item in generated:
            if item["status"] == "success":
                batch, generator = item["batch"], item["generator"]
                edges = [dict(e, verdict="pass") for e in generator["edges"]]
                edges, violations = run_enforce(batch["batch_id"], edges, batch)
                enforcement_records.append({"batch_id": batch["batch_id"], "violations": violations})
                reviewed.append({"status": "success", "batch": batch, "generator": generator,
                                 "reviewer": {"edges": edges, "review_notes": "review_skipped"}, "facts": None})
            else:
                reviewed.append(item)
    else:
        def review(item: dict) -> dict:
            batch, generator = item["batch"], item["generator"]
            bid = batch["batch_id"]
            output = None
            try:
                facts = build_reviewer_facts(batch, generator)
                payload = build_reviewer_payload(batch, background, generator, facts, pair_evidence_max)
                output = call_json_llm(reviewer_system(bool(expr_index_run)), payload, reviewer_api_url, reviewer_api_key, reviewer_model, f"Reviewer {bid}", thinking_enabled=config.get("thinking_enabled", False), validator=lambda r: validate_reviewer_edges(r, batch, generator))
                reviewer = output  # already validated inside the retry loop
                # plan-v2 step 5: local five-rule hard validation -- check each reviewed edge before
                # writing to disk; violations force a downgrade to undirected with an issue tag.
                edges, violations = run_enforce(bid, reviewer["edges"], batch)
                reviewer["edges"] = edges
                enforcement_records.append({"batch_id": bid, "violations": violations})
                n_violations = len(violations)
                by_rule: Counter = Counter(rule for x in violations for rule in x["rules"])
                if n_violations:
                    log(f"Edge enforcement {bid}: {n_violations} violation(s) ({dict(by_rule)})")
                write_json(rev_dir / f"batch_{bid}_reviewer.json", reviewer)
                return {"status": "success", "batch": batch, "generator": generator, "reviewer": reviewer, "facts": facts}
            except Exception as error:
                failure = {"phase": "reviewer", "batch_id": bid, "error": f"{type(error).__name__}: {error}", "parsed_response": output}
                write_json(errors_dir / f"reviewer_batch_{bid}.json", failure)
                log(f"Reviewer {bid} failed: {failure['error']}")
                return {"status": "failed", "batch": batch, "generator": generator, "reviewer": None, "facts": None, "batch_id": bid, "error": f"Reviewer {failure['error']}"}

        generator_successes = [item for item in generated if item["status"] == "success"]
        log(f"Reviewer phase: {len(generator_successes)} generator successes, workers={reviewer_workers}, model={reviewer_model}")
        with ThreadPoolExecutor(max_workers=reviewer_workers) as executor:
            futures = [executor.submit(review, item) for item in generator_successes]
            for future in as_completed(futures):
                result = future.result()
                log(f"Reviewer {result.get('batch_id') or result.get('batch', {}).get('batch_id')}: {result['status']}")
                reviewed.append(result)
        reviewed.extend(item for item in generated if item["status"] == "failed")
        # Batches whose review failed: fall back to the Generator edges (passed through enforce) and mark review_failed.
        for item in list(reviewed):
            if item.get("status") == "success" or item.get("reviewer") is not None:
                continue
            batch, generator = item["batch"], item.get("generator")
            if not generator:
                continue
            edges = [dict(e, verdict="pass") for e in generator["edges"]]
            edges, violations = run_enforce(batch["batch_id"], edges, batch)
            enforcement_records.append({"batch_id": batch["batch_id"], "violations": violations})
            item["reviewer"] = {"edges": edges, "review_notes": "review_failed; generator edges kept"}

    # plan-v2 step 5: edge-level hard-validation report.
    all_violations = [v for r in enforcement_records for v in r.get("violations", [])]
    edge_enforcement_report = {
        "schema_version": SCHEMA_VERSION,
        "n_violations": len(all_violations),
        "by_rule": dict(Counter(rule for v in all_violations for rule in v["rules"])),
        "per_batch": [{"batch_id": r["batch_id"], "n_violations": len(r["violations"])} for r in enforcement_records],
        "violations": all_violations,
    }
    write_json(rev_dir / "edge_enforcement.json", edge_enforcement_report)
    log(f"Edge enforcement total: {edge_enforcement_report['n_violations']} violation(s) "
        f"({edge_enforcement_report['by_rule']})")

    # --------------------------------------------------------------------------- #
    # plan-v2 step 6: assemble the network across batches (dedup / conflict adjudication /
    # S0-S3 grading) + module partitioning.
    # --------------------------------------------------------------------------- #
    # Assembly inputs: batches with successful review + batches whose review failed but that
    # already fell back to Generator edges (the fallback path only fills item["reviewer"]
    # without changing status; collect by presence of edges here).
    batch_edge_lists = [
        (item["batch"]["batch_id"], (item.get("reviewer") or {}).get("edges") or [])
        for item in reviewed if item.get("reviewer")
    ]
    final_edges, conflicts, network_stats = assemble_network(
        batch_edge_lists, config["_clue_pairs_independent"], config["_association_pairs"],
        expr_index_run, rank_info=config.get("_rank_info"),
        universe=config.get("_universe"))
    universe: List[str] = config.get("_universe") or []
    modules = network_modules(final_edges, universe)
    log(f"Network assembled: {network_stats}")

    with (final_dir / "directed_network.tsv").open("w", encoding="utf-8", newline="\n") as handle:
        handle.write("source\ttarget\trelation\ttier\tevidence_types\tevidence_ids\t"
                     "logfc_consistency\tverdict\thedged\n")
        for e in sorted(final_edges, key=lambda x: (x["source"], x["target"], x["relation"])):
            handle.write("\t".join([
                e["source"], e["target"], e["relation"], e["tier"],
                ";".join(e["evidence_types"]), ";".join(e["evidence"]),
                e["logfc_consistency"], e["verdict"], str(bool(e["hedged"])).lower(),
            ]) + "\n")
    degree: Counter = Counter()
    for e in final_edges:
        degree[e["source"]] += 1
        degree[e["target"]] += 1
    write_json(final_dir / "network_summary.json", {
        "schema_version": SCHEMA_VERSION,
        "stats": network_stats,
        "conflicts": conflicts,
        "hubs": [{"gene_id": g, "degree": n} for g, n in degree.most_common(10)],
        "modules": [{"module_id": m["module_id"], "n_genes": len(m["genes"]),
                     "n_edges": len(m["edge_indices"]), "genes": m["genes"]} for m in modules],
    })

    # --------------------------------------------------------------------------- #
    # plan-v2 step 7: the Narrator narrates the final network per module (the validator hard-checks triples ⊆ edges).
    # --------------------------------------------------------------------------- #
    annotations_full: Dict[str, dict] = config.get("_annotations_full", {})
    narratable = [m for m in modules if m["edge_indices"]]

    def narrate(module: dict) -> dict:
        """Narrator feedback loop: out-of-network triples are injected into the payload as
        corrections_required and revised (up to 3 rounds). At temperature 0, pure retries produce
        the same out-of-network text; feedback is the only way to converge. After 3 failed rounds,
        the module gets no narration (the network itself is unaffected)."""
        mid = module["module_id"]
        edges = [final_edges[i] for i in module["edge_indices"]]
        allowed = set(module["genes"])
        output = None
        try:
            feedback: List[dict] = []
            text = ""
            for round_i in range(3):
                payload = build_narrator_payload(module, final_edges, annotations_full, background, expr_index_run,
                                                lit_summaries=config.get("_lit_summaries") or None)
                if feedback:
                    payload["corrections_required"] = [
                        {"statement": f"{v['subject']} {v['relation_class']} {v['object']}",
                         "problem": "this directed pair is NOT an edge in network_edges; "
                                    "reverse it to match an existing edge, or restate it as "
                                    "an undirected association"}
                        for v in feedback
                    ]
                output = call_json_llm(NARRATOR_SYSTEM, payload, generator_api_url, generator_api_key,
                                       generator_model, f"Narrator {mid}",
                                       thinking_enabled=config.get("thinking_enabled", False),
                                       validator=validate_narrator_schema)
                text = output["module_passage"]
                feedback = check_text_against_edges(text, allowed, gene_aliases, edges)
                if not feedback:
                    write_json(final_dir / f"narration_{mid}.json",
                               {"module_id": mid, "rounds": round_i + 1, "module_passage": text})
                    return {"status": "success", "module": module, "passage": text}
            raise ValueError(f"narrative exceeds the network after 3 feedback rounds "
                             f"({len(feedback)} triple(s)): "
                             + "; ".join(f"{v['subject']} -{v['verb_text']}-> {v['object']}"
                                         for v in feedback[:3]))
        except Exception as error:
            failure = {"phase": "narrator", "module_id": mid, "error": f"{type(error).__name__}: {error}", "parsed_response": output}
            write_json(errors_dir / f"narrator_{mid}.json", failure)
            log(f"Narrator {mid} failed: {failure['error']}")
            return {"status": "failed", "module_id": mid, "error": str(error)}

    if narratable:
        log(f"Narrator phase: {len(narratable)} modules, model={generator_model}")
    passages_by_module: Dict[str, str] = {}
    with ThreadPoolExecutor(max_workers=generator_workers) as executor:
        futures = [executor.submit(narrate, m) for m in narratable]
        for future in as_completed(futures):
            r = future.result()
            if r["status"] == "success":
                passages_by_module[r["module"]["module_id"]] = r["passage"]
                log(f"Narrator {r['module']['module_id']}: success")
    final_text = "\n\n".join(passages_by_module[m["module_id"]] for m in narratable
                             if m["module_id"] in passages_by_module).strip()
    draft_text = "\n\n".join((item.get("generator") or {}).get("draft_passage") or ""
                             for item in reviewed if item.get("status") == "success").strip()

    # Out-of-network metric: final text triples vs network directed edges (the validator already
    # guarantees 0; re-verified here).
    text_triples = extract_directional_triples(final_text, set(universe), gene_aliases)
    beyond_network = check_text_against_edges(final_text, set(universe), gene_aliases, final_edges)

    merged = {
        **merge_network_outputs(final_edges, universe),
        "final_text": final_text,
        "generator_text": draft_text,
        "n_batches": len(batches),
    }

    # plan-v2 step 7: deterministic module summaries (written unconditionally) + optional Pass 2 global synthesis.
    module_summaries = [build_module_summary(m, final_edges, annotations_full) for m in modules]
    global_synthesis_report: Optional[dict] = None
    if module_summaries:
        global_dir = mechanism_dir / "04_global"
        global_dir.mkdir(parents=True, exist_ok=True)
        write_json(global_dir / "module_summaries.json", {
            "schema_version": SCHEMA_VERSION,
            "n_modules": len(module_summaries),
            "summaries": module_summaries,
        })
        if config.get("global_synthesis") and len(module_summaries) >= 2:
            synth_model = config.get("synthesis_model") or generator_model
            try:
                out = call_json_llm(
                    GLOBAL_SYNTH_SYSTEM,
                    {"experiment_background": background, "module_summaries": module_summaries,
                     "tier_totals": network_stats["tier_distribution"]},
                    generator_api_url, generator_api_key, synth_model, "GlobalSynthesis",
                    thinking_enabled=config.get("thinking_enabled", False),
                    validator=validate_global_synth,
                )
                narrative = out["global_narrative"]
                write_json(global_dir / "global_narrative.json", {
                    "schema_version": SCHEMA_VERSION, "model": synth_model,
                    "n_summaries": len(module_summaries), "narrative": narrative,
                })
                (global_dir / "global_narrative.md").write_text(
                    "# Cross-Module Global Narrative (Pass 2)\n\n## Experimental background\n\n"
                    + (background.get("raw") or "").strip()[:2000]
                    + "\n\n## Global narrative\n\n" + narrative.strip() + "\n",
                    encoding="utf-8")
                global_synthesis_report = {"enabled": True, "model": synth_model,
                                           "n_summaries": len(module_summaries)}
                log(f"Global synthesis: narrative from {len(module_summaries)} module "
                    f"summaries -> {global_dir / 'global_narrative.md'}")
            except Exception as error:
                write_json(errors_dir / "global_synthesis.json",
                           {"phase": "global_synthesis", "error": f"{type(error).__name__}: {error}"})
                log(f"Global synthesis failed (main outputs unaffected): {error}")

    # Primary outputs: the network is the primary product (directed_network.tsv already written); the text is its narration.
    now = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
    edges = derive_relation_edges(merged["claims"])
    final_report = {
        "schema_version": SCHEMA_VERSION,
        "created_at_utc": now,
        "experiment_background": background,
        "selection": {
            "n_universe_genes": config["_n_universe"],
            "degraded_input": config["_degraded"],
            "truncated": config["_truncated"],
            "max_genes": config["max_genes"],
            "batch_size": config["batch_size"],
            "batch_overlap": config["batch_overlap"],
            "ppi_edge_min": config["ppi_edge_min"],
            "phenotype_source": config["_phenotype_source"],
        },
        "generator": {"model": generator_model, "api_url": generator_api_url},
        "reviewer": {"enabled": not no_review, "model": reviewer_model if not no_review else None, "api_url": reviewer_api_url if not no_review else None},
        "network": {"stats": network_stats, "n_modules": len(modules),
                    "n_narrated_modules": len(passages_by_module)},
        "n_pass": merged["n_pass"],
        "n_revise": merged["n_revise"],
        "mechanism_text": merged["final_text"],
        "gene_status": merged["gene_status"],
        "claims": merged["claims"],
    }
    write_json(final_dir / "mechanism_text.json", final_report)
    (final_dir / "mechanism_text.txt").write_text((merged.get("final_text") or "").strip() + "\n", encoding="utf-8")
    # Side-by-side: generator's draft passages vs the final network narration.
    passage_md = [
        "# Mechanism text (generated around the network)",
        "",
        "## 1. Generator draft passage (original narration of the edge hypotheses, unreviewed)",
        "",
        merged["generator_text"].strip() or "(none)",
        "",
        "## 2. Narrator mechanism text around the final network (final result)",
        "",
        (merged["final_text"] or "(no module to narrate)").strip(),
        "",
    ]
    (final_dir / "mechanism_text.md").write_text("\n".join(passage_md), encoding="utf-8")
    # Per-gene pass/revise record + per-edge detail.
    write_json(final_dir / "gene_pass_revise.json", {
        "schema_version": SCHEMA_VERSION,
        "n_pass": merged["n_pass"],
        "n_revise": merged["n_revise"],
        "gene_status": merged["gene_status"],
        "claims": merged["claims"],
    })
    # Per-gene pass/revise summary + all evidence columns, ordered by final_score.
    # plan.txt §2.6: local (no-LLM) edge direction-consistency audit -- an independent measuring
    # instrument of LLM behavior; results go to 03_final/expression_audit.json, and each gene's
    # INCONSISTENT count is merged into the evidence CSV.
    expr_index = config.get("_expr_index") or {}
    expression_audit_report: Optional[dict] = None
    n_inconsistent_by_gene: Dict[str, int] = {}
    if expr_index:
        expression_audit_report, n_inconsistent_by_gene = run_expression_audit(merged["claims"], expr_index)
        write_json(final_dir / "expression_audit.json", {
            "schema_version": SCHEMA_VERSION,
            "n_universe_genes": config["_n_universe"],
            "n_genes_with_expr": sum(1 for g in config.get("_universe", []) if g in expr_index),
            **expression_audit_report,
        })
        log(f"Expression audit: {expression_audit_report['n_inconsistent']} INCONSISTENT / "
            f"{expression_audit_report['n_claims_audited']} audited edge claims "
            f"({expression_audit_report['verdict_counts']})")
    evidence_rows = build_gene_evidence_rows(
        merged, config.get("_scores", {}), config.get("_categories", {}),
        config.get("_annotations_full", {}), config.get("_rank_by_gene", {}), mappings,
        expr_index=expr_index, n_inconsistent=n_inconsistent_by_gene,
    )
    write_gene_evidence_csv(final_dir / "gene_pass_revise_evidence.csv", evidence_rows)
    # Claims-perspective undirected comparison edge table (importable into Cytoscape; the
    # directed truth lives in directed_network.tsv).
    with (final_dir / "relations.tsv").open("w", encoding="utf-8", newline="\n") as handle:
        handle.write("gene_a\tgene_b\tverdict\tclaim_summary\n")
        for e in edges:
            handle.write("\t".join([
                e["gene_a"], e["gene_b"], e["verdict"],
                " ".join(e.get("claim_summary", "").split()),
            ]) + "\n")
    quality = {
        "n_edges": network_stats["n_edges"],
        "n_directional": network_stats["n_directional"],
        "tier_distribution": network_stats["tier_distribution"],
        "n_conflicts": network_stats["n_conflicts"],
        "n_text_triples": len(text_triples),
        "n_beyond_network": len(beyond_network),
    }
    log(f"Quality diagnostic: text has {quality['n_text_triples']} directional triple(s), "
        f"{quality['n_beyond_network']} beyond the network (target 0)")
    # Review issues summary (the 'issues found in review').
    (rev_dir / "review_issues.md").write_text(render_review_issues_md(merged), encoding="utf-8")

    manifest = {
        "schema_version": SCHEMA_VERSION,
        "background_file": str(background_path),
        "phenotype_source": config["_phenotype_source"],
        "phenotype_terms": background["phenotype_terms"],
        "input_genes": config.get("input_genes"),
        "top_n": config.get("top_n"),
        "analysis_scope": config.get("_scope_note"),
        "explicit_scope": config.get("_explicit_scope", False),
        "degraded_input": config["_degraded"],
        "truncated": config["_truncated"],
        "n_universe_genes": config["_n_universe"],
        "n_batches": len(batches),
        "batch_size": config["batch_size"],
        "batch_overlap": config["batch_overlap"],
        "ppi_edge_min": config["ppi_edge_min"],
        "ppi_available": config["_n_ppi_edges_total"] > 0,
        "n_ppi_edges_total": config["_n_ppi_edges_total"],
        "n_pass": merged["n_pass"],
        "n_revise": merged["n_revise"],
        "n_claims": len(merged["claims"]),
        "n_relation_edges": len(edges),
        "review_enabled": not no_review,
        "generator_workers": generator_workers,
        "reviewer_workers": reviewer_workers,
        "generator_model": generator_model,
        "reviewer_model": reviewer_model if not no_review else None,
    }
    # plan-v2: evidence graph / clues / network / edge-level hard validation / quality diagnostics statistics.
    manifest["evidence_graph"] = evidence_graph["stats"]
    # Family composition for --top-families mode.
    if config.get("_top_families_stats"):
        manifest["top_families"] = config["_top_families_stats"]
    manifest["directional_clues"] = config.get("_clue_stats") or {}
    # Literature extension: retrieval/summary coverage statistics (with --no-literature only enabled=false is recorded).
    manifest["literature"] = {
        "enabled": bool(config.get("literature_enabled")),
        "model": (config.get("literature_model") or generator_model)
                 if config.get("literature_enabled") else None,
        **(config.get("_lit_stats") or {"n_genes_universe": len(universe),
                                        "n_genes_with_lit": 0,
                                        "n_papers_retrieved_total": 0,
                                        "n_papers_kept_total": 0}),
    }
    manifest["network"] = {**network_stats, "n_modules": len(modules),
                           "n_narrated_modules": len(passages_by_module)}
    manifest["edge_enforcement"] = {
        "n_violations": edge_enforcement_report["n_violations"],
        "by_rule": edge_enforcement_report["by_rule"],
    }
    # plan-v2 step 7: Pass 2 global synthesis status.
    manifest["global_synthesis"] = global_synthesis_report or {
        "enabled": bool(config.get("global_synthesis")),
        "n_summaries": len(module_summaries),
    }
    # plan-v2 steps 6/7: quality diagnostic counts (network size/grading/conflicts + text out-of-network rate).
    manifest["quality"] = quality
    # plan.txt §2.3: record expression coverage in run_manifest (the first metric for evaluating step 1's effect).
    if expr_index:
        manifest["expression"] = {
            "n_deg_tables": len(config.get("deg_tables") or []),
            "deg_tables": config.get("deg_tables") or [],
            "deg_labels": config.get("deg_labels") or [],
            "n_genes_with_expr": sum(1 for g in universe if g in expr_index),
            "n_universe": len(universe),
            "status_counts": dict(Counter(expr_index[g]["expr_status"] for g in universe if g in expr_index)),
            "level_counts": dict(Counter(expr_index[g].get("expression_level")
                                         for g in universe if g in expr_index
                                         if expr_index[g].get("expression_level"))),
            "audit": {
                "n_claims_audited": expression_audit_report["n_claims_audited"] if expression_audit_report else 0,
                "n_inconsistent": expression_audit_report["n_inconsistent"] if expression_audit_report else 0,
                "verdict_counts": expression_audit_report["verdict_counts"] if expression_audit_report else {},
            },
        }
    write_json(mechanism_dir / "run_manifest.json", manifest)

    # Human-readable entry points (Chinese): the mechanism overview + directory README.
    gene_names = config.get("_gene_names", {})
    (mechanism_dir / "overview.md").write_text(
        render_mechanism_overview_md(merged, gene_names, background, manifest, config.get("_scores", {})), encoding="utf-8")
    (mechanism_dir / "README.md").write_text(render_readme_md(manifest), encoding="utf-8")

    log(f"Done: {merged['n_pass']} pass, {merged['n_revise']} revise, "
        f"{len(merged['claims'])} claims, {len(edges)} relation edges.")

    return {
        "mechanism_text_path": str(final_dir / "mechanism_text.json"),
        "mechanism_overview_path": str(mechanism_dir / "overview.md"),
        "run_manifest_path": str(mechanism_dir / "run_manifest.json"),
        "n_pass": merged["n_pass"],
        "n_revise": merged["n_revise"],
        "n_claims": len(merged["claims"]),
        "output_base": str(output_base),
    }


def parse_arguments() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Stage 3 (gene-centric): gene->phenotype effects + gene<->gene relations with asymmetric LLM review")
    parser.add_argument("--output_name", required=True, help="Analysis output directory (new layout GenePrioritizer_Agent//BioTheme_Agent/ or legacy evidence_agent/ etc.)")
    parser.add_argument("--mechanism_dir", default="Mechanism_Agent", help="Subdirectory under output_name for this agent's outputs (default: Mechanism_Agent, mirroring main/agents/)")
    parser.add_argument("--no-clear-output", action="store_true", help="Keep existing mechanism_dir contents instead of clearing before run (default: clear)")
    parser.add_argument("--background", required=True, help="Experiment background YAML/text file")
    parser.add_argument("--gene_ids", default=None, help="Comma-separated gene IDs to analyze (highest priority; overrides --input_genes/--top-n/default)")
    parser.add_argument("--input_genes", help="Single-column CSV of gene IDs defining the analysis scope; header row (e.g. gene/gene_id) auto-detected and skipped")
    parser.add_argument("--top-n", type=int, default=None, help="Take the top-N genes by RRA rank from GenePrioritizer_Agent/5_Gene_Rank/scheme_3/stage2_final_ranking.csv (fallback: final_score from gene_rank.json); default: 20")
    parser.add_argument("--top-families", type=int, default=None,
                        help="Take all genes of the 'top N gene families' as the analysis scope: family = Family column first, "
                             "first Domains entry as fallback; family rank = sum of family members' final_score (gene_rank). "
                             "cohort batching, not truncated by --max-genes")
    parser.add_argument("--batch-size", type=int, default=15, help="Genes per LLM batch (default: 15)")
    parser.add_argument("--batch-overlap", type=int, default=3, help="Sliding-window overlap for large components (default: 3)")
    parser.add_argument("--ppi-edge-min", type=float, default=0.5, help="PPI score threshold for the pair graph (default: 0.5)")
    parser.add_argument("--max-genes", type=int, default=300,
                        help="Max number of universe genes (truncated by final_score; default 300)")
    parser.add_argument("--relation-mode", choices=["both", "pairs_only", "effects_only"], default="both")
    parser.add_argument("--shared-theme-conf-min", type=float, default=0.75, help="Mapping confidence for a shared theme to count as a pair edge (default: 0.75)")
    parser.add_argument("--pair-evidence-max", type=int, default=DEFAULT_PAIR_EVIDENCE_MAX, help=f"Max gene-pair evidence entries per LLM payload (PPI pairs kept first; default: {DEFAULT_PAIR_EVIDENCE_MAX})")
    parser.add_argument("--no-reduce-top-theme", action="store_false", dest="reduce_top_theme", help="Keep ALL mapped themes per gene (default: only the top-confidence theme, to slim the payload)")
    parser.set_defaults(reduce_top_theme=True)
    # Deprecated but kept so old invocations do not crash.
    parser.add_argument("--evidence-top-k", type=int, default=None, help=argparse.SUPPRESS)
    # Credentials. Defaults come from GLM_* in main/.env (loaded at startup);
    # process env vars and explicit CLI flags take precedence over the file.
    parser.add_argument("--api_url", default=DEFAULT_API_URL, help=f"Default API URL (default: GLM_BASE_URL from process env or main/.env{f', currently {DEFAULT_API_URL}' if DEFAULT_API_URL else ''})")
    parser.add_argument("--api_key", default=DEFAULT_API_KEY, help="Default API key (default: GLM_API_KEY from process env or main/.env)")
    parser.add_argument("--model", default=DEFAULT_MODEL, help=f"Default model for generator and reviewer (default: GLM_MODEL_NAME from process env or main/.env{f', currently {DEFAULT_MODEL}' if DEFAULT_MODEL else ''})")
    parser.add_argument("--generator-api-url")
    parser.add_argument("--generator-api-key")
    parser.add_argument("--generator-model")
    parser.add_argument("--reviewer-api-url")
    parser.add_argument("--reviewer-api-key")
    parser.add_argument("--reviewer-model")
    parser.add_argument("--generator-workers", type=int, default=8)
    parser.add_argument("--reviewer-workers", type=int, default=8)
    parser.add_argument("--no-review", action="store_true", help="Generate without independent review")
    parser.add_argument("--thinking", action="store_true", help="Enable model thinking/reasoning (default: disabled for deterministic JSON)")
    # Expression-direction extension (plan.txt §2.1). Column names are parameters: DESeq2 emits
    # log2FoldChange/padj, edgeR emits logFC/FDR, limma differs again; this dataset's
    # merged_DE_results_final_DEG.csv only has gene + combined_logFC (no padj column;
    # significance filtering is skipped automatically when the padj column is missing).
    parser.add_argument("--deg-table", action="append", default=None,
                        help="DEG table path, repeatable (one per repeat). Without it the expression-direction extension is disabled")
    parser.add_argument("--deg-label", action="append", default=None,
                        help="Label for each DEG table, in --deg-table order, default rep1/rep2/...")
    parser.add_argument("--gene-id-col", default="gene_id")
    parser.add_argument("--logfc-col", default="log2FoldChange")
    parser.add_argument("--padj-col", default="padj")
    parser.add_argument("--padj-max", type=float, default=0.05)
    parser.add_argument("--logfc-min", type=float, default=1.0,
                        help="Below this value a gene's expr_status degrades to weak and it does not participate in direction judgment")
    parser.add_argument("--basemean-col", default="baseMean",
                        help="Expression level column name (DESeq2 baseMean; bucketed high/mid/low by quartiles "
                             "over the full DEG table set; low does not participate in direction judgment). Auto-disabled when the column is missing")
    parser.add_argument("--dry-run", action="store_true",
                        help="Print the batch plan and exit after batches are prepared (0 LLM; validates batching)")
    # plan-v2 step 7: Pass 2 global synthesis.
    parser.add_argument("--global-synthesis", action="store_true",
                        help="Pass 2: feed each module's deterministic summary to one Generator call for a cross-module "
                             "global narrative (requires >= 2 modules; outputs 04_global/)")
    parser.add_argument("--synthesis-model", default=None,
                        help="Model for Pass 2 global synthesis (default same as --model)")
    # Literature extension: per-gene Europe PMC / PubMed / OpenAlex / Crossref four-source retrieval + LLM summaries -> EV-LIT-<gene> evidence
    # (visible to Generator/Narrator; directional edges still require internal independent clues).
    parser.add_argument("--no-literature", action="store_false", dest="literature_enabled",
                        help="Disable the literature retrieval/summary extension (enabled by default; disabling matches pre-extension behavior)")
    parser.set_defaults(literature_enabled=True)
    parser.add_argument("--lit-workers", type=int, default=4,
                        help="Concurrent threads for literature retrieval + summarization (default 4)")
    parser.add_argument("--literature-model", default=None,
                        help="Model for literature summarization (default same as --model)")
    parser.add_argument("--ncbi-api-key", default=None,
                        help="Optional NCBI api_key (E-utilities rate limit 3/s -> 10/s)")
    return parser.parse_args()


def build_config(args: argparse.Namespace) -> dict:
    return {
        "output_name": args.output_name, "background": args.background, "gene_ids": args.gene_ids, "input_genes": args.input_genes, "top_n": args.top_n, "top_families": args.top_families, "mechanism_dir": args.mechanism_dir, "clear_output": not args.no_clear_output,
        "batch_size": args.batch_size, "batch_overlap": args.batch_overlap, "ppi_edge_min": args.ppi_edge_min,
        "max_genes": args.max_genes, "relation_mode": args.relation_mode, "shared_theme_conf_min": args.shared_theme_conf_min,
        "pair_evidence_max": args.pair_evidence_max, "reduce_top_theme": args.reduce_top_theme,
        "evidence_top_k": args.evidence_top_k,
        "api_url": args.api_url, "api_key": args.api_key, "model": args.model,
        "generator_api_url": args.generator_api_url, "generator_api_key": args.generator_api_key, "generator_model": args.generator_model,
        "reviewer_api_url": args.reviewer_api_url, "reviewer_api_key": args.reviewer_api_key, "reviewer_model": args.reviewer_model,
        "generator_workers": args.generator_workers, "reviewer_workers": args.reviewer_workers, "no_review": args.no_review, "thinking_enabled": args.thinking,
        "deg_tables": args.deg_table, "deg_labels": args.deg_label,
        "gene_id_col": args.gene_id_col, "logfc_col": args.logfc_col, "padj_col": args.padj_col,
        "padj_max": args.padj_max, "logfc_min": args.logfc_min, "basemean_col": args.basemean_col,
        "dry_run": args.dry_run,
        "global_synthesis": args.global_synthesis, "synthesis_model": args.synthesis_model,
        "literature_enabled": args.literature_enabled,
        "lit_workers": args.lit_workers, "literature_model": args.literature_model,
        "ncbi_api_key": args.ncbi_api_key,
    }


def main() -> None:
    args = parse_arguments()
    config = build_config(args)
    result = run_mechanism_gene_centric(config)
    if result.get("dry_run"):
        log(f"Dry run complete: {result['n_batches']} batches, "
            f"evidence={result.get('evidence_stats')}, clues={result.get('clue_stats')}")
        return
    log(f"Completed: {result['n_pass']} pass, {result['n_revise']} revise, {result['n_claims']} edge claims")


if __name__ == "__main__":
    main()
