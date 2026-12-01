# -*- coding: utf-8 -*-
"""data_loading.py — load and join all pipeline outputs for one dataset.

数据集根目录支持多代布局, 统一经 resolve() 按「最新优先、旧名回退」解析:

  当前布局 (镜像 main/agents/ 的 <Agent>/<步骤>, 如 out/new):
    BioTheme_Agent/1_Enrich/             gokegg/*.json + rescue_filter/go_sig_merged.json
    BioTheme_Agent/2_Themebuild/         Thememiner.json / 01_term_table.csv / 03_module_themes.csv
    BioTheme_Agent/3_Gene_annotate/      GeneProfiler.json
    BioTheme_Agent/4_Evidence_map/       final_mapping.json / theme_gene_pairs.json
    GenePrioritizer_Agent/1_Gene_PPI/        all_themes/all_themes_ppi_edges.json
    GenePrioritizer_Agent/2_Gene_evidence/   gene_rank.json / deterministic/theme_scores.json
    GenePrioritizer_Agent/3_Gene_Rank/       stage2_final_ranking.csv (RRA 排名, 排序感知)
    Mechanism_Agent/03_final/               directed_network.tsv + network_summary.json (可选)
  旧布局 (步骤归在 GenePrioritizer_Agent 下的编号目录):
    GenePrioritizer_Agent/1_Gene_annotate/ 2_Evidence_map/ 3_Gene_PPI/ 4_Gene_evidence/
    GenePrioritizer_Agent/5_Gene_Rank/      (旧编号 RRA 排名, 回退)
  更旧布局 (扁平 *_agent 目录):
    enrich_agent/ thememiner_agent/ geneprofiler_agent/ evidence_agent/[ppi_api/]
    geneprioritizer_agent/

同步自其他 agent 的排序感知更新 (2026-10):
  - RRA 排名 (stage2_final_ranking.csv) 是全管线统一的基因优先级 (rra_rank,
    1 = 最高), Mechanism_Agent 以其为 hub 锚定; 本 agent 同样以 rra_rank
    排 Top-N 基因环、并在 payload 中携带 display_id。
  - Mechanism_Agent 的 rank_boost 边只为维持 top 基因中心性而补, 无证据支持,
    加载时单列 (rank_boost=True), 展示层绝不作机制归因。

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

# 基因展示名/符号映射表（用户提供，可选）: 数据集根目录下按此文件名解析 →
# {gene_id: {display_id, symbol, chromosome}}。display_id 用作基因节点标签
# 与前端搜索/表格展示名（Top-N 基因 id 以 display_id 代替）；缺失时回退 gene_id。
GENE_SYMBOL_MAP_FILENAMES = ("top20_gene_symbols.csv", "gene_symbol_map.csv")

# 输入子目录: 当前布局 (镜像 main/agents/) 优先, 旧编号布局/旧目录名回退
_DIRS = {
    "enrich": ("BioTheme_Agent/1_Enrich", "enrich_agent"),
    "themes": ("BioTheme_Agent/2_Themebuild", "thememiner_agent"),
    "profiler": ("BioTheme_Agent/3_Gene_annotate",
                 "GenePrioritizer_Agent/1_Gene_annotate", "geneprofiler_agent"),
    "evidence": ("BioTheme_Agent/4_Evidence_map",
                 "GenePrioritizer_Agent/2_Evidence_map", "evidence_agent"),
    "ppi": ("GenePrioritizer_Agent/1_Gene_PPI",
            "GenePrioritizer_Agent/3_Gene_PPI", "evidence_agent/ppi_api"),
    "rank": ("GenePrioritizer_Agent/2_Gene_evidence",
             "GenePrioritizer_Agent/4_Gene_evidence", "geneprioritizer_agent"),
    # RRA 排名: 当前布局 3_Gene_Rank 优先, 旧编号布局 5_Gene_Rank 回退
    # (与 Mechanism_Agent/plot_network_simple.R 的 resolve 约定一致)
    "rra": ("GenePrioritizer_Agent/3_Gene_Rank", "GenePrioritizer_Agent/5_Gene_Rank"),
    # Mechanism_Agent 标准输出 (可选: 未跑该阶段时 available=False)
    "mechanism": ("Mechanism_Agent",),
}


def resolve(ds: Path, key: str, filename: str = "", mechanism_dir: str | None = None) -> Path:
    """按「新布局优先、旧名回退」解析数据集内输入路径; 都缺失时返回新布局路径 (供报错指位)。

    mechanism_dir: 覆盖默认的 mechanism 源目录名（相对数据集根），用于把
    Mechanism_Agent 的读取源指向另一份结果目录（如 mechanism_new）。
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
    """GO/KEGG 全集并集索引（审计用，方案 A Phase 2）。

    与 load_term_stats 的优先级版本不同：同一 term 在多个文件出现时 genes 取并集、
    p 值取最小、rescued 取或——优先级覆盖会让被覆盖文件中的基因丢失，导致支撑度
    判定出现假的 unsupported。

    rescued 判定：01_term_table.csv 的 rescued 字段优先；term_table 未覆盖的条目
    回退为按来源判定（仅出现在 go_sig_merged 而不在 go_sig 的即视为 rescued）。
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
                # 来源回退：merged 独有（不在 go_sig）的条目 = rescue 阶段捞回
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

    # genes 转回 list 以便 JSON 化（provenance.build_term_index 会再归一化为 set）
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

    第三个返回值是逐对最优 ESMAraPPI 分索引（同一基因对在多个共享主题下各打
    分一次，取跨主题最大值），供基因悬浮窗 PPI 行给机制网络伙伴标注分数。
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
    """stage2_final_ranking.csv -> ({gene_id: {rra_rank, display_id, rra_p, 逐腿…}}, n_total)。

    RRA 排名是排序感知更新后全管线统一的基因优先级（Mechanism_Agent 以
    top-N RRA 基因为网络锚点），也是本 agent 展示的基因位次来源。文件缺失
    时返回空 dict（此时基因位次回退为 genes_order 顺序垫底，不再是
    final_score 排序逻辑）。

    逐腿字段（基因悬浮窗三腿 bar + LLM mechanism_inference 输入）：
      rank_evidence/rank_network/rank_expression  各腿在全数据集内的位次
      evidence_raw/network_degree/expression_raw  各腿原始值（分数/度数/log2FC）
      in_network/has_de  该腿是否参与（0 = 基因无该数据，位次垫底）
      rra_best_k         驱动 RRA p 值的最小次序统计量条数（Kolde RRA）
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

    HTML 输出要求全英文：文献题录里偶有非拉丁字符（如日文期刊名
    日本植物病理學會報），据此字段级判定并做英文替换/降级。
    """
    return any("぀" <= ch <= "ヿ" or "一" <= ch <= "鿿"
               or "＀" <= ch <= "￯" for ch in (s or ""))


def _lit_summary_text(summary) -> str:
    """Mechanism_Agent 文献 summary 字段 -> 纯文本。

    新版 schema 是结构化 dict（phenotype_relevance / regulatory_findings /
    summary 等键）；旧版是纯字符串。dict 直接 str() 会得到 Python repr（单引号
    转义），既难读也干扰 LLM grounding，故拼成可读文本。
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
    """Mechanism_Agent/00_literature/*.json -> {gene_id: {papers, summary_text}}。

    每基因的检索文献（LLM 基因解释的 grounding 来源）：papers 保留检索到的
    全部论文（v6：悬浮窗要展示全部文献的引用，Reported evidence 要总结全部
    文献），每篇 {title, year, journal, pmid, doi, abstract}——abstract 截断到
    ~900 字符，只进 LLM 输入（构建 HTML 前剥离，防体积膨胀），summary 截断到
    ~900 字符。literature_summary.json 是汇总文件，跳过。

    本地文献 JSON 不含 authors（个别 journal 也为空）；引用格式
    （作者. 年份. 期刊. 文章名. doi）需要它们，故构建期经 PubMed esummary
    批量补齐（前 3 位作者 + et al.、期刊 source），结果缓存到
    <dataset>/Traceviz_Agent/pubmed_cache.json。网络不可用/失败时优雅降级为
    缺失字段的引用（其余字段仍来自本地文件）。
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
            # abstract 只作 LLM 总结的输入（Reported evidence 依据文章摘要），
            # 渲染 HTML 前会被 build_trace_network._strip_lit_abstracts 剥掉
            "abstract": (str(p.get("abstract") or "").strip())[:900],
        } for p in (rec.get("papers") or []) if (p.get("title") or p.get("pmid"))]
        out[gid] = {
            "papers": papers,
            "summary_text": _lit_summary_text(rec.get("summary"))[:900],
        }
    if out:
        cache = _load_pubmed_cache(ds)
        # esummary 只接受纯数字 pmid；个别记录 pmid 字段实为 "doi:..."，
        # 混入请求会导致整批失败，故先过滤。
        all_pmids = {p["pmid"] for v in out.values() for p in v["papers"]
                     if p["pmid"] and p["pmid"].isdigit()}
        # 本地文件缺 authors 或 journal 的 pmid 才需要（重新）取
        missing = sorted(pm for pm in all_pmids
                         if pm not in cache
                         or not cache[pm].get("authors") or not cache[pm].get("journal"))
        if missing:
            print(f"[literature] PubMed esummary 补作者/期刊：{len(missing)} 篇（缓存 {len(cache)}）")
            fetched = _pubmed_meta(missing)
            for pm, meta in fetched.items():
                cache.setdefault(pm, {}).update(meta)
            _save_pubmed_cache(ds, cache)
        for v in out.values():
            for p in v["papers"]:
                meta = cache.get(p["pmid"]) or {} if p["pmid"] else {}
                p["authors"] = meta.get("authors", "")
                if not p["journal"] and meta.get("journal"):
                    p["journal"] = meta["journal"]   # 本地 JSON 期刊为空时回填 esummary 期刊
                # HTML 全英文要求：非拉丁 title/journal 优先用 PubMed（英文）记录
                # 替换；期刊无英文记录时降级为空（引用格式自动跳过缺失字段，
                # 不在页面渲染非拉丁文字）。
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
    """{pmid: {"authors": str, "journal": str}}；旧版纯字符串条目按 authors-only 兼容。"""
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
    except Exception as exc:  # noqa: BLE001 - 缓存写失败不影响构建
        print(f"[literature] pubmed_cache 写入失败: {exc}")


def _pubmed_meta(pmids: list[str]) -> dict[str, dict]:
    """PubMed esummary 批量取作者 + 期刊 + 题名 ->
    {pmid: {"authors": "Wang R, Wu G, Zhang J, et al.", "journal": "Front Plant Sci",
            "title": "..."}}。

    每 50 个 pmid 一批；任何失败只跳过该批（返回已取到的部分），构建不中断。
    title 供非拉丁（CJK）本地题录替换为英文题名（HTML 全英文要求）。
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
        except Exception as exc:  # noqa: BLE001 - 网络失败 -> 引用降级为无作者
            print(f"[literature] PubMed esummary 失败（{len(chunk)} 篇, {chunk[0]}…）: {exc}")
    return out


def load_phenotype_terms(ds: Path, mechanism_dir: str | None = None) -> list[str]:
    """Mechanism_Agent/run_manifest.json 的 phenotype_terms -> 研究表型描述列表。

    基因 LLM 解释需要把 Reported evidence 文献总结与 mechanism_inference
    锚定到「该基因与所研究表型」的关系上；缺失/解析失败时返回空表
    （提示词侧按未提供处理）。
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
    """数据集根目录下的基因展示名/符号映射表（可选）。

    解析 top20_gene_symbols.csv（列: gene_id,display_id,symbol,chromosome）→
    {gene_id: {display_id, symbol, chromosome}}；文件缺失返回 {}。
    display_id 供基因节点标签/搜索/表格使用；symbol 为额外展示符号。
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
    """Mechanism_Agent/03_final -> {available, edges, hubs, modules, stats}。

    排序感知网络两层呈现（与更新后的 plot_network_simple.R 同一约定）：
      - 证据边（evidence_types 含 clue/association/PPI 等）= 机制推断依据；
      - rank_boost 边 = 仅为维持 top RRA 基因中心性而程序化补的引导边，
        无任何证据支持，消费方不得作机制归因。
    directed_network.tsv 缺失（未跑 Mechanism 阶段）时 available=False。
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
                # rank_boost/RANK_BOOST 引导边：拓扑维持用，零证据（排序感知更新约定）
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
        "skipped_unranked": 0,   # graph_builder 按两端基因是否入 ranking 回填
    }


def load_dataset(ds_path: str | Path, mechanism_dir: str | None = None) -> dict:
    """加载数据集全部输入。

    mechanism_dir: 相对数据集根目录的机制结果目录名（可选）——覆盖默认的
    Mechanism_Agent，用于指向另一份机制输出（如 mechanism_new）。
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

    # 排序感知同步：RRA 排名 + Mechanism_Agent 有向网络（均可选）
    rra_by_gene, rra_n_total = load_rra_ranking(ds)
    # Mechanism_Agent 检索的逐基因文献（LLM 基因解释 grounding，可选）
    literature_by_gene = load_literature(ds, mechanism_dir=mechanism_dir)
    # 研究表型描述（基因 LLM 解释的表型锚定，可选）
    phenotype_terms = load_phenotype_terms(ds, mechanism_dir=mechanism_dir)
    # 用户提供的展示名/符号映射表（可选）: 覆盖 display_id、补 symbol/chromosome；
    # 只补充 stage2 内已有基因（不新增条目），故不影响 RRA 位次/可用性判定。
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

    # PPI 腿回填：gene_rank.json 由不含 PPI 腿的 GenePrioritizer 运行生成时
    # （params.fusion_weights 无 ppi_support），ranking 行不带任何 ppi_* 字段，
    # 直接读会全是 0。1_Gene_PPI/ppi_gene_features.json 是 PPI 阶段的权威
    # 逐基因产物，按 gene_id 回填缺失字段，保证展示与数据集实际数据一致。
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
        # 基因悬浮窗新增输入（构建期使用，不整表内嵌进 HTML）：
        #   ppi_pair_best      逐对最优 ESMAraPPI 分（机制网络伙伴标注分数）
        #   literature_by_gene 逐基因检索文献（Reported evidence / Literature 行）
        "ppi_pair_best": ppi_pair_best,
        "literature_by_gene": literature_by_gene,
        # 研究表型描述（基因 LLM 输入的表型锚定）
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
