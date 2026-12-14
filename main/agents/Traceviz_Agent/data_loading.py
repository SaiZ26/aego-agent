# -*- coding: utf-8 -*-
"""data_loading.py — load and join all pipeline outputs for one dataset.

The dataset root supports multiple layout generations, uniformly resolved via resolve()
by "latest first, old name fallback":

  current layout (mirrors main/agents/<Agent>/<step>, e.g. out/new):
    BioTheme_Agent/1_Detect_extract/     input_profile.json
    BioTheme_Agent/2_Enrich/             gokegg/*.json + rescue_filter/go_sig_merged.json
    BioTheme_Agent/3_Themebuild/         Thememiner.json / 01_term_table.csv / 03_module_themes.csv
    BioTheme_Agent/4_Gene_annotate/      GeneProfiler.json
    BioTheme_Agent/5_Evidence_map/       final_mapping.json / theme_gene_pairs.json
    GenePrioritizer_Agent/1_Gene_PPI/        all_themes/all_themes_ppi_edges.json
    GenePrioritizer_Agent/2_Gene_evidence/   gene_rank.json / deterministic/theme_scores.json
    GenePrioritizer_Agent/3_Gene_Rank/       stage2_final_ranking.csv (RRA rank, rank-aware)
    Mechanism_Agent/03_final/               directed_network.tsv + network_summary.json (optional)
  older layout (steps under numbered GenePrioritizer_Agent dirs):
    GenePrioritizer_Agent/1_Gene_annotate/ 2_Evidence_map/ 3_Gene_PPI/ 4_Gene_evidence/
    GenePrioritizer_Agent/5_Gene_Rank/      (old numbering RRA rank, fallback)
  oldest layout (flat *_agent dirs):
    enrich_agent/ thememiner_agent/ geneprofiler_agent/ evidence_agent/[ppi_api/]
    geneprioritizer_agent/

Rank-aware updates synced from other agents (2026-10):
  - The RRA rank (stage2_final_ranking.csv) is the pipeline-wide gene priority (rra_rank,
    1 = highest); Mechanism_Agent anchors its hubs on it; this agent likewise sorts the
    Top-N gene ring by rra_rank and carries display_id in the payload.
  - Mechanism_Agent's rank_boost edges are added only to keep top genes central and have
    no evidence support; they are loaded in a separate category (rank_boost=True) and the
    display layer must never use them for mechanism attribution.

Quirks handled here:
  - several confidence fields are strings ("0.6950")  -> to_float()
  - CSV booleans are "True"/"False" strings           -> to_bool()
  - GeneProfiler is column-oriented, multi-values " | "-separated
  - core-term mappings have semantic_score = null
  - dataset paths contain spaces (pathlib everywhere)
"""
from __future__ import annotations

import csv
import json
import re
from pathlib import Path

PPI_TOP_PARTNERS = 8

# Gene display-name/symbol mapping table (user-provided, optional): resolved under the
# dataset root by these filenames -> {gene_id: {display_id, symbol, chromosome}}.
# display_id is used as the gene node label and the front-end search/table display name
# (Top-N gene ids replaced by display_id); falls back to gene_id when missing.
GENE_SYMBOL_MAP_FILENAMES = ("top20_gene_symbols.csv", "gene_symbol_map.csv")

# input subdirectories: current layout (mirrors main/agents/) first, old numbered layout /
# old directory names as fallback
_DIRS = {
    "enrich": ("BioTheme_Agent/2_Enrich", "BioTheme_Agent/1_Enrich", "enrich_agent"),
    "themes": ("BioTheme_Agent/3_Themebuild", "BioTheme_Agent/2_Themebuild", "thememiner_agent"),
    "profiler": ("BioTheme_Agent/4_Gene_annotate", "BioTheme_Agent/3_Gene_annotate",
                 "GenePrioritizer_Agent/1_Gene_annotate", "geneprofiler_agent"),
    "evidence": ("BioTheme_Agent/5_Evidence_map", "BioTheme_Agent/4_Evidence_map",
                 "GenePrioritizer_Agent/2_Evidence_map", "evidence_agent"),
    "ppi": ("GenePrioritizer_Agent/1_Gene_PPI",
            "GenePrioritizer_Agent/3_Gene_PPI", "evidence_agent/ppi_api"),
    "rank": ("GenePrioritizer_Agent/2_Gene_evidence",
             "GenePrioritizer_Agent/4_Gene_evidence", "geneprioritizer_agent"),
    # RRA rank: current-layout 3_Gene_Rank first, old numbered layout 5_Gene_Rank fallback
    # (same resolve convention as Mechanism_Agent/plot_network_simple.R)
    "rra": ("GenePrioritizer_Agent/3_Gene_Rank", "GenePrioritizer_Agent/5_Gene_Rank"),
    # Mechanism_Agent standard output (optional: available=False when that stage did not run)
    "mechanism": ("Mechanism_Agent",),
}


def resolve(ds: Path, key: str, filename: str = "", mechanism_dir: str | None = None) -> Path:
    """Resolve an input path inside the dataset by "new layout first, old name fallback";
    when all are missing, return the new-layout path (for error pointing).

    mechanism_dir: overrides the default mechanism source directory name (relative to
    the dataset root), used to point Mechanism_Agent's reads at another result directory
    (e.g. mechanism_new).
    """
    dirs = _DIRS[key]
    if key == "mechanism" and mechanism_dir:
        dirs = (mechanism_dir,)
    candidates = [ds / rel / filename for rel in dirs]
    return next((c for c in candidates if c.exists()), candidates[0])


def _tid(v):
    """Display-level theme id: M01 -> T01 (applied once, after all joins)."""
    if isinstance(v, str):
        return re.sub(r"^M(\d+)$", r"T\1", v)
    return v


def to_float(v, default=None):
    if v is None:
        return default
    if isinstance(v, bool):
        return float(v)
    try:
        return float(str(v).strip())
    except (TypeError, ValueError):
        return default


def to_bool(v, default=None):
    if v is None:
        return default
    if isinstance(v, bool):
        return v
    s = str(v).strip().lower()
    if s in ("true", "1", "yes"):
        return True
    if s in ("false", "0", "no"):
        return False
    return default


def _read_json(path: Path):
    with open(path, encoding="utf-8") as f:
        return json.load(f)


def _read_csv(path: Path) -> list[dict]:
    with open(path, encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def _split_multi(s: str) -> list[str]:
    """GeneProfiler multi-values are ' | '-separated."""
    if not s:
        return []
    return [x.strip() for x in s.split("|") if x.strip()]


def _split_kegg(s: str) -> list[str]:
    """KEGG pathway column additionally separates multiple pathways with ';'."""
    out: list[str] = []
    for part in _split_multi(s):
        out.extend(x.strip() for x in part.split(";") if x.strip())
    return out


def load_profiler(path: Path) -> dict:
    """Column-oriented {col: {row_idx: value}} -> {gene_id: row dict with split lists}."""
    raw = _read_json(path)
    gene_ids = raw.get("Gene ID", {})
    rows = {}
    n = len(gene_ids)
    for i in range(n):
        key = str(i)
        gene_id = str(gene_ids.get(key, "")).strip()
        if not gene_id:
            continue
        rows[gene_id] = {
            "function": str(raw.get("Function", {}).get(key, "") or ""),
            "family": _split_multi(raw.get("Family", {}).get(key, "") or ""),
            "domains": _split_multi(raw.get("Domains", {}).get(key, "") or ""),
            "subcellular_location": _split_multi(raw.get("Subcellular_location", {}).get(key, "") or ""),
            "gene_ontology": str(raw.get("Gene Ontology", {}).get(key, "") or ""),
            "kegg_pathway": _split_kegg(raw.get("KEGG pathway", {}).get(key, "") or ""),
        }
    return rows


def load_term_stats(ds: Path) -> tuple[dict, dict]:
    """GO stats index (native -> term) and KEGG stats index (native -> term).

    GO priority: go_sig_merged -> go_nonsig -> go_highlighted.
    KEGG: kegg_sig -> kegg_nonsig.
    """
    go: dict = {}
    kegg: dict = {}

    def _index(paths, target):
        for p in paths:
            fp = resolve(ds, "enrich", p)
            if not fp.exists():
                continue
            for t in _read_json(fp):
                nat = t.get("native")
                if nat and nat not in target:
                    target[nat] = t

    _index(["rescue_filter/go_sig_merged.json", "gokegg/go_nonsig_terms.json", "gokegg/go_highlighted_terms.json"], go)
    _index(["gokegg/kegg_sig_terms.json", "gokegg/kegg_nonsig_terms.json"], kegg)
    return go, kegg


def load_term_stats_all(ds: Path, term_table: dict) -> tuple[dict, dict]:
    """GO/KEGG full-set union index (for auditing, Plan A Phase 2).

    Unlike load_term_stats' priority version: when the same term appears in multiple
    files, genes take the union, p-values take the minimum, rescued takes an OR —
    priority-based overwrite would drop genes present only in overwritten files,
    causing false unsupported support verdicts.

    rescued determination: the 01_term_table.csv rescued field takes priority; entries
    not covered by term_table fall back to source-based judgment (present only in
    go_sig_merged but not in go_sig counts as rescued).
    """
    def _read(path_rel: str) -> list[dict]:
        fp = resolve(ds, "enrich", path_rel)
        if not fp.exists():
            return []
        return _read_json(fp)

    go_sig_ids = {t.get("native") for t in _read("gokegg/go_sig_terms.json")}

    def _merge(dst: dict, items: list[dict], source_tag: str, source_rescued: bool = False):
        for t in items:
            tid = t.get("native") or t.get("term_id") or t.get("id")
            if not tid:
                continue
            tt = term_table.get(tid, {})
            rec = dst.setdefault(tid, {
                "genes": set(), "p_adjusted": None, "p_value": None,
                "term_size": None, "rescued": False, "sources": [],
                "name": t.get("name") or t.get("term_name") or tid,
            })
            rec["genes"].update(t.get("genes") or [])
            for k in ("p_adjusted", "p_value"):
                v = to_float(t.get(k))
                if v is not None and (rec[k] is None or v < rec[k]):
                    rec[k] = v
            if rec["term_size"] is None:
                rec["term_size"] = t.get("term_size")
            if tt.get("rescued") is not None:
                rec["rescued"] = rec["rescued"] or bool(tt.get("rescued"))
            else:
                # source fallback: entries unique to merged (absent from go_sig) = rescued by the rescue stage
                rec["rescued"] = rec["rescued"] or (source_rescued and tid not in go_sig_ids)
            rec["sources"].append(source_tag)

    go_all: dict = {}
    _merge(go_all, _read("gokegg/go_sig_terms.json"), "go_sig")
    _merge(go_all, _read("gokegg/go_nonsig_terms.json"), "go_nonsig")
    _merge(go_all, _read("gokegg/go_highlighted_terms.json"), "go_highlighted")
    _merge(go_all, _read("rescue_filter/go_sig_merged.json"), "go_sig_merged", source_rescued=True)

    kegg_all: dict = {}
    _merge(kegg_all, _read("gokegg/kegg_sig_terms.json"), "kegg_sig")
    _merge(kegg_all, _read("gokegg/kegg_nonsig_terms.json"), "kegg_nonsig")

    # convert genes back to list for JSON serialization (provenance.build_term_index normalizes to set again)
    for rec in list(go_all.values()) + list(kegg_all.values()):
        rec["genes"] = sorted(rec["genes"])
    return go_all, kegg_all


def load_gene_best_terms(go_stats: dict, kegg_stats: dict) -> dict:
    """Per-gene most-significant enriched GO / KEGG term.

    A term "corresponds to" a gene when the gene is in the term's genes list;
    significance = min p_adjusted (ties broken by p_value).
    Returns {gene_id: {"go": row|"None", "kegg": row|None}} with row =
    {term_id, name, p_value, p_adjusted, significant}.
    """
    def _sig(t):
        pa = to_float(t.get("p_adjusted"))
        pv = to_float(t.get("p_value"))
        return (pa if pa is not None else float("inf"),
                pv if pv is not None else float("inf"))

    def _row(nat: str, t: dict) -> dict:
        return {"term_id": nat, "name": t.get("name") or "", "source": t.get("source", ""),
                "p_value": to_float(t.get("p_value")), "p_adjusted": to_float(t.get("p_adjusted")),
                "significant": t.get("significant")}

    best: dict[str, dict] = {}
    for target, stats in (("go", go_stats), ("kegg", kegg_stats)):
        for nat, t in stats.items():
            row = None
            for g in t.get("genes", []) or []:
                cur = best.setdefault(g, {}).get(target)
                if row is None:
                    row = _row(nat, t)
                if cur is None or _sig(row) < _sig(cur):
                    best[g][target] = row
    return best


def load_term_table(ds: Path) -> dict:
    """01_term_table.csv rows indexed by term_id (GO:… or ko…)."""
    out: dict = {}
    fp = resolve(ds, "themes", "01_term_table.csv")
    if not fp.exists():
        return out
    for row in _read_csv(fp):
        tid = (row.get("term_id") or "").strip()
        if not tid:
            continue
        out[tid] = {
            "module": row.get("module", ""),
            "description": row.get("description", ""),
            "source": row.get("source", ""),
            "category": row.get("category", ""),
            "term_size": to_float(row.get("term_size")),
            "n_gene": to_float(row.get("n_gene")),
            "p_value": to_float(row.get("p_value")),
            "p_adjusted": to_float(row.get("p_adjusted")),
            "significant": to_bool(row.get("significant")),
            "rescued": to_bool(row.get("rescued")),
            "genes": [g for g in (row.get("genes") or "").split("/") if g.strip()],
        }
    return out


def load_ppi_partners(ds: Path) -> tuple[dict, int, dict]:
    """all_themes_ppi_edges.json -> ({gene_id: top-8 partners sorted by score desc},
    total edge count, {sorted "g1|g2": best score across themes}).

    The third return value is a per-pair best ESMAraPPI score index (the same gene pair
    is scored once under each shared theme; take the cross-theme maximum), used by the
    gene hover PPI row to annotate mechanism network partner scores.
    """
    fp = resolve(ds, "ppi", "all_themes/all_themes_ppi_edges.json")
    per_gene: dict[str, list] = {}
    pair_best: dict[str, float] = {}
    if not fp.exists():
        return per_gene, 0, pair_best
    edges = _read_json(fp).get("edges", [])
    for e in edges:
        g1, g2 = e.get("gene1"), e.get("gene2")
        score = to_float(e.get("score"), 0.0) or 0.0
        per_gene.setdefault(g1, []).append({"gene": g2, "theme_id": e.get("theme_id"), "score": score})
        per_gene.setdefault(g2, []).append({"gene": g1, "theme_id": e.get("theme_id"), "score": score})
        pk = "|".join(sorted((g1, g2)))
        if score > pair_best.get(pk, -1.0):
            pair_best[pk] = score
    # the same pair is scored once per shared theme -> dedup by partner, keep best score + theme list
    top: dict[str, list] = {}
    for g, partners in per_gene.items():
        best: dict[str, dict] = {}
        for p in partners:
            cur = best.get(p["gene"])
            if cur is None:
                best[p["gene"]] = {"gene": p["gene"], "score": p["score"], "theme_ids": [p["theme_id"]]}
            else:
                cur["score"] = max(cur["score"], p["score"])
                if p["theme_id"] not in cur["theme_ids"] and len(cur["theme_ids"]) < 6:
                    cur["theme_ids"].append(p["theme_id"])
        top[g] = sorted(best.values(), key=lambda x: -x["score"])[:PPI_TOP_PARTNERS]
    return top, len(edges), pair_best


def load_rra_ranking(ds: Path) -> tuple[dict, int]:
    """stage2_final_ranking.csv -> ({gene_id: {rra_rank, display_id, rra_p, per-leg …}}, n_total).

    The RRA rank is the pipeline-wide gene priority after the rank-aware update
    (Mechanism_Agent anchors the network on the top-N RRA genes), and is also this
    agent's displayed gene rank source. When the file is missing, return an empty dict
    (gene ranks then fall back to the genes_order tail, no longer the final_score
    sorting logic).

    Per-leg fields (gene hover three-leg bar + LLM mechanism_inference input):
      rank_evidence/rank_network/rank_expression  per-leg rank within the full dataset
      evidence_raw/network_degree/expression_raw  per-leg raw value (score/degree/log2FC)
      in_network/has_de  whether the leg participated (0 = gene has no such data, rank sinks)
      rra_best_k         number of order statistics driving the RRA p-value (Kolde RRA)
    """
    fp = resolve(ds, "rra", "stage2_final_ranking.csv")
    if not fp.exists():
        return {}, 0
    out: dict = {}
    for row in _read_csv(fp):
        gid = (row.get("gene_id") or "").strip()
        try:
            rank = int(str(row.get("rank", "")).strip())
        except (TypeError, ValueError):
            continue
        out[gid] = {
            "rra_rank": rank,
            "display_id": (row.get("display_id") or "").strip(),
            "rra_p": to_float(row.get("rra_p")),
            "rra_rho": to_float(row.get("rra_rho")),
            "mean_leg_rank": to_float(row.get("mean_leg_rank")),
            "rra_best_k": int(to_float(row.get("rra_best_k"), 0) or 0) or None,
            "rank_evidence": to_float(row.get("rank_evidence")),
            "rank_network": to_float(row.get("rank_network")),
            "rank_expression": to_float(row.get("rank_expression")),
            "evidence_raw": to_float(row.get("evidence_raw")),
            "network_degree": to_float(row.get("network_degree")),
            "expression_raw": to_float(row.get("expression_raw")),
            "in_network": to_bool(row.get("in_network"), False),
            "has_de": to_bool(row.get("has_de"), False),
        }
    return out, len(out)


def _has_cjk(s) -> bool:
    """True if the string contains CJK ideographs / kana / fullwidth forms.

    HTML output must be English-only: bibliographic records occasionally contain
    non-Latin characters (e.g. CJK ideographs/kana in journal or title fields),
    so judge per field and substitute/degrade to English.
    """
    return any("\u3040" <= ch <= "\u30ff" or "\u4e00" <= ch <= "\u9fff"
               or "\uff00" <= ch <= "\uffef" for ch in (s or ""))


def _lit_summary_text(summary) -> str:
    """Mechanism_Agent literature summary field -> plain text.

    The new schema is a structured dict (phenotype_relevance / regulatory_findings /
    summary keys); the old version is a plain string. str() on a dict yields a Python
    repr (escaped single quotes), both hard to read and disruptive to LLM grounding,
    so assemble it into readable text.
    """
    if summary is None:
        return ""
    if isinstance(summary, str):
        return summary.strip()
    if isinstance(summary, dict):
        parts: list[str] = []
        rel = str(summary.get("phenotype_relevance") or "").strip()
        if rel and rel.lower() != "unknown":
            parts.append("Phenotype relevance: " + rel)
        findings = [str(x).strip() for x in (summary.get("regulatory_findings") or [])
                    if str(x).strip()]
        if findings:
            parts.append("Reported findings: " + " | ".join(findings))
        overall = str(summary.get("summary") or "").strip()
        if overall:
            parts.append(overall)
        return "\n".join(parts)[:900]
    return str(summary).strip()


def load_literature(ds: Path, mechanism_dir: str | None = None) -> dict:
    """Mechanism_Agent/00_literature/*.json -> {gene_id: {papers, summary_text}}.

    Per-gene retrieved literature (grounding source for LLM gene explanations): papers
    keep all retrieved papers (v6: the hover shows citations of all literature, and
    Reported evidence summarizes all of it), each {title, year, journal, pmid, doi,
    abstract} — abstract truncated to ~900 chars, only fed into the LLM input (stripped
    before HTML build to prevent size bloat), summary truncated to ~900 chars.
    literature_summary.json is an aggregate file, skipped.

    Local literature JSON has no authors (some journals are empty too); the citation
    format (author. year. journal. article title. doi) needs them, so authors and journal
    source are backfilled at build time via PubMed esummary in batches (first 3 authors
    + et al., journal source), cached in <dataset>/Traceviz_Agent/pubmed_cache.json.
    When the network is unavailable or the fetch fails, gracefully degrade to citations
    with missing fields (the other fields still come from the local files).
    """
    out: dict = {}
    lit_dir = resolve(ds, "mechanism", "00_literature", mechanism_dir=mechanism_dir)
    if not lit_dir.is_dir():
        return out
    for fp in sorted(lit_dir.glob("*.json")):
        if fp.name == "literature_summary.json":
            continue
        try:
            rec = _read_json(fp)
        except Exception:
            continue
        gid = str(rec.get("gene_id") or "").strip()
        if not gid:
            continue
        papers = [{
            "title": str(p.get("title") or "").strip(),
            "year": p.get("year"),
            "journal": str(p.get("journal") or "").strip(),
            "pmid": str(p.get("pmid") or "").strip(),
            "doi": str(p.get("doi") or "").strip(),
            # the abstract only feeds the LLM summary (Reported evidence is based on article
            # abstracts); it is stripped by build_trace_network._strip_lit_abstracts before HTML render
            "abstract": (str(p.get("abstract") or "").strip())[:900],
        } for p in (rec.get("papers") or []) if (p.get("title") or p.get("pmid"))]
        out[gid] = {
            "papers": papers,
            "summary_text": _lit_summary_text(rec.get("summary"))[:900],
        }
    if out:
        cache = _load_pubmed_cache(ds)
        # esummary only accepts purely numeric pmids; some records have "doi:..." in the
        # pmid field — mixing them in would fail the whole batch, so filter first.
        all_pmids = {p["pmid"] for v in out.values() for p in v["papers"]
                     if p["pmid"] and p["pmid"].isdigit()}
        # only pmids whose local file lacks authors or journal need (re)fetching
        missing = sorted(pm for pm in all_pmids
                         if pm not in cache
                         or not cache[pm].get("authors") or not cache[pm].get("journal"))
        if missing:
            print(f"[literature] PubMed esummary backfilling authors/journal: {len(missing)} papers (cache {len(cache)})")
            fetched = _pubmed_meta(missing)
            for pm, meta in fetched.items():
                cache.setdefault(pm, {}).update(meta)
            _save_pubmed_cache(ds, cache)
        for v in out.values():
            for p in v["papers"]:
                meta = cache.get(p["pmid"]) or {} if p["pmid"] else {}
                p["authors"] = meta.get("authors", "")
                if not p["journal"] and meta.get("journal"):
                    p["journal"] = meta["journal"]   # backfill esummary journal when the local JSON journal is empty
                # English-only HTML requirement: non-Latin title/journal are preferably replaced
                # with the PubMed (English) record; when the journal has no English record,
                # degrade to empty (citation formatting skips missing fields automatically, so
                # non-Latin text is never rendered on the page).
                if _has_cjk(p["title"]):
                    if meta.get("title") and not _has_cjk(meta["title"]):
                        p["title"] = meta["title"]
                if _has_cjk(p["journal"]):
                    p["journal"] = "" if not meta.get("journal") or _has_cjk(meta["journal"]) \
                        else meta["journal"]
    return out


EUTILS_ESUMMARY = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi"
PUBMED_CACHE_REL = "Traceviz_Agent/pubmed_cache.json"


def _load_pubmed_cache(ds: Path) -> dict:
    """{pmid: {"authors": str, "journal": str}}; old plain-string entries are treated as authors-only for compatibility."""
    fp = ds / PUBMED_CACHE_REL
    if fp.is_file():
        try:
            data = json.loads(fp.read_text(encoding="utf-8"))
            if not isinstance(data, dict):
                return {}
            return {k: (v if isinstance(v, dict) else {"authors": str(v or ""), "journal": ""})
                    for k, v in data.items()}
        except Exception:
            return {}
    return {}


def _save_pubmed_cache(ds: Path, cache: dict) -> None:
    try:
        fp = ds / PUBMED_CACHE_REL
        fp.parent.mkdir(parents=True, exist_ok=True)
        fp.write_text(json.dumps(cache, ensure_ascii=False, indent=1, sort_keys=True),
                      encoding="utf-8")
    except Exception as exc:  # noqa: BLE001 - cache write failure does not affect the build
        print(f"[literature] pubmed_cache write failed: {exc}")


def _pubmed_meta(pmids: list[str]) -> dict[str, dict]:
    """PubMed esummary batch fetch of authors + journal + title ->
    {pmid: {"authors": "Wang R, Wu G, Zhang J, et al.", "journal": "Front Plant Sci",
            "title": "..."}}.

    50 pmids per batch; any failure only skips that batch (returns what was fetched so
    far), the build is not interrupted.
    title allows non-Latin (CJK) local records to be replaced with English titles
    (English-only HTML requirement).
    """
    import urllib.parse
    import urllib.request

    out: dict[str, dict] = {}
    for i in range(0, len(pmids), 50):
        chunk = pmids[i:i + 50]
        url = EUTILS_ESUMMARY + "?" + urllib.parse.urlencode(
            {"db": "pubmed", "retmode": "json", "id": ",".join(chunk)})
        try:
            with urllib.request.urlopen(url, timeout=30) as resp:
                data = json.loads(resp.read().decode("utf-8"))
            result = data.get("result") or {}
            for uid in chunk:
                rec = result.get(uid) or {}
                names = [a.get("name") for a in rec.get("authors") or [] if a.get("name")]
                meta: dict = {"journal": str(rec.get("source") or "").strip(),
                              "title": str(rec.get("title") or "").strip()}
                if names:
                    meta["authors"] = ", ".join(names[:3]) + (", et al." if len(names) > 3 else ".")
                out[uid] = meta
        except Exception as exc:  # noqa: BLE001 - network failure -> citations degrade to no authors
            print(f"[literature] PubMed esummary failed ({len(chunk)} papers, {chunk[0]}…): {exc}")
    return out


def load_phenotype_terms(ds: Path, mechanism_dir: str | None = None) -> list[str]:
    """Mechanism_Agent/run_manifest.json phenotype_terms -> list of studied phenotype descriptions.

    The gene LLM explanation must anchor the Reported evidence literature summary and
    mechanism_inference to "this gene's relation to the studied phenotype"; returns an
    empty list when missing/unparseable (the prompt side treats it as not provided).
    """
    fp = resolve(ds, "mechanism", "run_manifest.json", mechanism_dir=mechanism_dir)
    if not fp.exists():
        return []
    try:
        terms = _read_json(fp).get("phenotype_terms") or []
        return [str(t).strip() for t in terms if str(t).strip()]
    except Exception:
        return []


def load_gene_symbol_map(ds: Path) -> dict:
    """Gene display-name/symbol mapping table under the dataset root (optional).

    Parses top20_gene_symbols.csv (columns: gene_id,display_id,symbol,chromosome) ->
    {gene_id: {display_id, symbol, chromosome}}; returns {} when the file is missing.
    display_id is used for gene node labels/search/table; symbol is an extra display symbol.
    """
    out: dict = {}
    for name in GENE_SYMBOL_MAP_FILENAMES:
        fp = ds / name
        if not fp.is_file():
            continue
        for row in _read_csv(fp):
            gid = (row.get("gene_id") or "").strip()
            if not gid:
                continue
            out[gid] = {
                "display_id": (row.get("display_id") or "").strip(),
                "symbol": (row.get("symbol") or "").strip(),
                "chromosome": (row.get("chromosome") or "").strip(),
            }
        break
    return out


def load_mechanism(ds: Path, mechanism_dir: str | None = None) -> dict:
    """Mechanism_Agent/03_final -> {available, edges, hubs, modules, stats}.

    Rank-aware two-tier network presentation (same convention as the updated
    plot_network_simple.R):
      - evidence edges (evidence_types containing clue/association/PPI etc.) = basis of
        mechanism inference;
      - rank_boost edges = guidance edges added programmatically only to keep top RRA
        genes central, with no evidence support whatsoever; consumers must not use them
        for mechanism attribution.
    available=False when directed_network.tsv is missing (Mechanism stage not run).
    """
    empty = {"available": False, "edges": [], "hubs": [], "modules": [],
             "stats": {}, "skipped_unranked": 0}
    tsv = resolve(ds, "mechanism", "03_final/directed_network.tsv", mechanism_dir=mechanism_dir)
    if not tsv.exists():
        return empty

    edges: list[dict] = []
    with open(tsv, encoding="utf-8", newline="") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            s, t = (row.get("source") or "").strip(), (row.get("target") or "").strip()
            if not s or not t or s == t:
                continue
            ev_types = [x.strip() for x in (row.get("evidence_types") or "").split(";") if x.strip()]
            edges.append({
                "source": s,
                "target": t,
                "relation": (row.get("relation") or "undirected").strip(),
                "tier": (row.get("tier") or "S0").strip(),
                "evidence_types": ev_types,
                "evidence_ids": (row.get("evidence_ids") or "").strip(),
                "logfc_consistency": (row.get("logfc_consistency") or "").strip(),
                "verdict": (row.get("verdict") or "").strip(),
                "hedged": to_bool(row.get("hedged")),
                # rank_boost/RANK_BOOST guidance edges: for topology maintenance, zero evidence (rank-aware update convention)
                "rank_boost": any("rank" in x.lower() and "boost" in x.lower() for x in ev_types),
            })

    summary: dict = {}
    summary_fp = resolve(ds, "mechanism", "03_final/network_summary.json", mechanism_dir=mechanism_dir)
    if summary_fp.exists():
        try:
            summary = _read_json(summary_fp) or {}
        except Exception:
            summary = {}
    return {
        "available": True,
        "edges": edges,
        "hubs": summary.get("hubs") or [],
        "modules": summary.get("modules") or [],
        "stats": summary.get("stats") or {},
        "skipped_unranked": 0,   # backfilled by graph_builder based on whether both endpoint genes are in ranking
    }


def load_dataset(ds_path: str | Path, mechanism_dir: str | None = None) -> dict:
    """Load all dataset inputs.

    mechanism_dir: mechanism result directory name relative to the dataset root
    (optional) — overrides the default Mechanism_Agent, used to point at another copy
    of mechanism output (e.g. mechanism_new).
    """
    ds = Path(ds_path)
    if not ds.is_dir():
        raise FileNotFoundError(f"dataset dir not found: {ds}")

    gene_rank = _read_json(resolve(ds, "rank", "gene_rank.json"))
    ranking = gene_rank.get("ranking", [])
    params = gene_rank.get("params", {})
    theme_weights = gene_rank.get("theme_weights", {})

    profiler = load_profiler(resolve(ds, "profiler", "GeneProfiler.json"))

    themes_raw = _read_json(resolve(ds, "themes", "Thememiner.json"))
    theme_scores = {t["theme_id"]: t for t in _read_json(
        resolve(ds, "rank", "deterministic/theme_scores.json")).get("themes", [])}
    module_themes = {r["module"]: r for r in _read_csv(resolve(ds, "themes", "03_module_themes.csv"))}

    gene_pairs = {r["theme_id"]: r for r in _read_json(resolve(ds, "evidence", "theme_gene_pairs.json"))}

    themes = []
    for t in themes_raw:
        tid = t["module_id"]
        sc = theme_scores.get(tid, {})
        mt = module_themes.get(tid, {})
        gp = gene_pairs.get(tid, {})
        themes.append({
            "theme_id": tid,
            "name_en": t.get("theme_name") or mt.get("label_en", ""),
            "name_zh": mt.get("label_zh", ""),
            "label_en": mt.get("label_en", ""),
            "description": t.get("theme_description", "") or sc.get("theme_description", ""),
            "term_ids": list(t.get("term_ids", [])),          # GO only — authoritative
            "kegg_pathways": list(t.get("kegg_pathways", [])),
            "weight": to_float(sc.get("theme_weight"), to_float(theme_weights.get(tid))),
            "relevance": to_float(sc.get("theme_relevance")),
            "semantic_similarity": to_float(sc.get("semantic_similarity")),
            "mean_mapping_confidence": to_float(sc.get("mean_mapping_confidence")),
            "gene_count_scores": sc.get("gene_count"),
            "theme_confidence": to_float(gp.get("theme_confidence")),
            "theme_confidence_mode": gp.get("theme_confidence_mode", ""),
            "mean_gene_confidence": to_float(gp.get("mean_gene_confidence")),
            "core_term_similarity": to_float(gp.get("core_term_similarity")),
            "llm_relevance_score": to_float(gp.get("llm_relevance_score")),
            "coherent": to_bool(mt.get("coherent")),
            "n_core": to_float(mt.get("n_core")),
            "best_p_adjusted": to_float(mt.get("best_p_adjusted")),
            "rationale": mt.get("rationale", ""),
            "member_gene_ids": (gp.get("Gene ID") or "").split(),
        })

    # gene->theme provenance: (gene_id, theme_id) -> match details from final_mapping
    mapping: dict = {}
    final_mapping = _read_json(resolve(ds, "evidence", "final_mapping.json"))
    for g in final_mapping.get("genes", []):
        gid = g.get("Gene ID")
        for m in g.get("matches", []):
            mapping[(gid, m.get("theme_id"))] = {
                "confidence": to_float(m.get("confidence")),
                "rationale": m.get("rationale", ""),
                "mapping_source": m.get("mapping_source", ""),
                "evidence_terms": list(m.get("evidence_terms") or []),
                "semantic_score": m.get("semantic_score"),  # None for Stage1_core_term
            }

    go_stats, kegg_stats = load_term_stats(ds)
    term_table = load_term_table(ds)
    go_stats_all, kegg_stats_all = load_term_stats_all(ds, term_table)
    ppi_partners, ppi_edges_total, ppi_pair_best = load_ppi_partners(ds)
    gene_best_terms = load_gene_best_terms(go_stats, kegg_stats)

    # rank-aware sync: RRA rank + Mechanism_Agent directed network (both optional)
    rra_by_gene, rra_n_total = load_rra_ranking(ds)
    # per-gene literature retrieved by Mechanism_Agent (grounding for LLM gene explanations, optional)
    literature_by_gene = load_literature(ds, mechanism_dir=mechanism_dir)
    # studied phenotype descriptions (phenotype anchoring for gene LLM explanations, optional)
    phenotype_terms = load_phenotype_terms(ds, mechanism_dir=mechanism_dir)
    # user-provided display-name/symbol mapping table (optional): overrides display_id,
    # supplements symbol/chromosome; only supplements genes already in stage2 (no new
    # entries), so it does not affect RRA rank/availability determination.
    symbol_map = load_gene_symbol_map(ds)
    gene_meta: dict = {
        gid: {"display_id": rec.get("display_id") or "", "symbol": "", "chromosome": ""}
        for gid, rec in rra_by_gene.items()
    }
    for gid, info in symbol_map.items():
        m = gene_meta.setdefault(gid, {"display_id": "", "symbol": "", "chromosome": ""})
        if info.get("display_id"):
            m["display_id"] = info["display_id"]
        m["symbol"] = info.get("symbol") or ""
        m["chromosome"] = info.get("chromosome") or ""
    mechanism = load_mechanism(ds, mechanism_dir=mechanism_dir)

    # PPI-leg backfill: when gene_rank.json was produced by a GenePrioritizer run without
    # the PPI leg (params.fusion_weights lacks ppi_support), ranking rows carry no ppi_*
    # fields at all and direct reads would be all zeros. 1_Gene_PPI/ppi_gene_features.json
    # is the authoritative per-gene output of the PPI stage; backfill missing fields by
    # gene_id so the display matches the dataset's actual data.
    ppi_backfilled = 0
    ppi_feat_fp = resolve(ds, "ppi", "ppi_gene_features.json")
    if ppi_feat_fp.exists():
        feats = {f.get("gene_id"): f for f in _read_json(ppi_feat_fp).get("gene_features", []) or []}
        for g in ranking:
            f = feats.get(g["gene_id"])
            if not f:
                continue
            for k in ("ppi_support", "ppi_best_theme_id", "ppi_best_theme_name",
                      "ppi_core_score_in_best_theme", "ppi_weighted_degree_in_best_theme"):
                if g.get(k) is None and f.get(k) is not None:
                    g[k] = f[k]
                    if k == "ppi_support":
                        ppi_backfilled += 1

    genes_by_id = {g["gene_id"]: g for g in ranking}
    rank_ids = set(genes_by_id)

    # ---- display-level theme id rename M->T (single pass, after all joins) ----
    for t in themes:
        t["theme_id"] = _tid(t["theme_id"])
    theme_weights = {_tid(k): v for k, v in gene_rank.get("theme_weights", {}).items()}
    mapping = {(_gid, _tid(_m)): v for (_gid, _m), v in mapping.items()}
    for g in ranking:
        for m in g.get("themes", []):
            m["theme_id"] = _tid(m.get("theme_id"))
        g["top_conf_theme_id"] = _tid(g.get("top_conf_theme_id"))
        g["ppi_best_theme_id"] = _tid(g.get("ppi_best_theme_id"))
    for partners in ppi_partners.values():
        for p in partners:
            p["theme_ids"] = [_tid(x) for x in p.get("theme_ids", [])]

    return {
        "dataset_path": str(ds),
        "params": params,
        "fusion_weights": params.get("fusion_weights", {}),
        "score_version": gene_rank.get("score_version", ""),
        "theme_weights": theme_weights,
        "ranking": ranking,
        "genes_by_id": genes_by_id,
        "profiler": profiler,
        "themes": themes,
        "mapping": mapping,
        "go_stats": go_stats,
        "kegg_stats": kegg_stats,
        "go_stats_all": go_stats_all,
        "kegg_stats_all": kegg_stats_all,
        "term_table": term_table,
        "ppi_partners": ppi_partners,
        "gene_best_terms": gene_best_terms,
        "rra_by_gene": rra_by_gene,
        "rra_n_total": rra_n_total,
        "gene_meta": gene_meta,
        "mechanism": mechanism,
        # new inputs for the gene hover (used at build time, not embedded wholesale into the HTML):
        #   ppi_pair_best      per-pair best ESMAraPPI score (mechanism partner score annotation)
        #   literature_by_gene per-gene retrieved literature (Reported evidence / Literature row)
        "ppi_pair_best": ppi_pair_best,
        "literature_by_gene": literature_by_gene,
        # studied phenotype descriptions (phenotype anchoring for the gene LLM input)
        "phenotype_terms": phenotype_terms,
        "counts": {
            "genes_ranked": len(ranking),
            "profiler_genes": len(profiler),
            "themes": len(themes),
            "go_terms_in_themes": sum(len(t["term_ids"]) for t in themes),
            "gene_theme_pairs": len(mapping),
            "ppi_edges_total": ppi_edges_total,
            "go_terms_all": len(go_stats_all),
            "kegg_terms_all": len(kegg_stats_all),
            "genes_with_best_go": sum(1 for g in rank_ids if gene_best_terms.get(g, {}).get("go")),
            "genes_with_best_kegg": sum(1 for g in rank_ids if gene_best_terms.get(g, {}).get("kegg")),
            "rra_genes": sum(1 for g in rank_ids if g in rra_by_gene),
            "literature_genes": len(literature_by_gene),
            "symbols_mapped": len(symbol_map),
            "ppi_backfilled": ppi_backfilled,
            "mechanism_edges": len(mechanism["edges"]),
            "mechanism_rank_boost": sum(1 for e in mechanism["edges"] if e["rank_boost"]),
        },
    }
