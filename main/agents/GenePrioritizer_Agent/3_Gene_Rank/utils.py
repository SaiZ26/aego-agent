#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""v2f_io.py — shared data loading for the three re-scoring schemes.

Design rule: reuse the project's own loaders when they are importable, so the
numbers stay byte-identical to build_weighted_score.py. Fall back to equivalent
built-in readers otherwise (lets these scripts run outside the pipeline).

Layout (this tree)
------------------
    a-score/
    ├── input/                        gene_rank.json / directed_network_all.tsv /
    │                                 merged_M_N_vs_CK_final_DEG.csv    (flat)
    ├── main/                         build_weighted_score.py, build_gene_score_table.py
    │   └── test/<agent>/             these scheme scripts
    └── result/test/<agent>/          scheme outputs land here

Paths are resolved with _locate(): each signal is looked up first under the
original pipeline layout (geneprioritizer_agent/, old-plot/, flat at the root),
then under input/, walking up a few directory levels. So --data-root can be
a-score itself (the default) or the original project root, and both work.

Public API
----------
project_root(script_dir=None) -> Path
    The a-score folder found by walking up from the script location.
result_dir(script_dir=None) -> Path
    Mirror of the code location: main/test/<agent> -> result/test/<agent>.

load_signals(data_root=None, scores_csv=None, top_n=None) -> Signals
    Signals.gene_ids / display_ids / evidence / network / expression  (aligned)
    evidence   raw final_score from gene_rank.json          (NOT rescaled)
    network    raw degree from directed_network.tsv         (NOT rescaled)
    expression |logFC| from the DE table                    (NOT rescaled)
    Raw values on purpose: scheme A ranks them, scheme B replaces network
    entirely, scheme C rescales them itself. Each scheme owns its normalisation.

load_network(path) -> (nodes, edges)
    Tolerant TSV/CSV reader. Detects source/target columns by name
    (source/target, from/to, gene1/gene2, regulator/target, tf/target) and
    falls back to the first two columns. Header row auto-detected.
"""

from __future__ import annotations

import csv
import json
import sys
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Set, Tuple

# --------------------------------------------------------------------------
# optional reuse of the project's own loaders
# --------------------------------------------------------------------------
_PROJECT_LOADERS = None

_ZS11_DISPLAY = None


def _zs11_display_module():
    """Import main/test/zs11_display_id.py (one level above this <agent> dir)
    so display ids come from input/zs11_gene_info_addSymbol_Did.txt:
    BnaC09G0239100ZS -> BnaWRKY8.C09. Returns None if not importable."""
    global _ZS11_DISPLAY
    if _ZS11_DISPLAY is not None:
        return _ZS11_DISPLAY or None
    import sys
    pkg_dir = Path(__file__).resolve().parent.parent      # main/test
    if str(pkg_dir) not in sys.path:
        sys.path.insert(0, str(pkg_dir))
    try:
        import zs11_display_id
        _ZS11_DISPLAY = zs11_display_id
    except ImportError:
        _ZS11_DISPLAY = False
    return _ZS11_DISPLAY or None


def _try_project_loaders(script_dir: Path):
    """Import build_gene_score_table from next to us or from main/ (this test
    tree lives in main/test/<agent>/), so the numbers stay byte-identical to
    build_weighted_score.py; else fall back to the built-in readers."""
    global _PROJECT_LOADERS
    if _PROJECT_LOADERS is not None:
        return _PROJECT_LOADERS
    for cand in [Path(script_dir), *Path(script_dir).parents[:3]]:
        if not (cand / "build_gene_score_table.py").exists():
            continue
        try:
            sys.path.insert(0, str(cand))
            from build_gene_score_table import (  # type: ignore  # noqa
                load_logfc, load_mechanism_connectivity, load_rank_scores,
            )
        except Exception:
            continue
        _PROJECT_LOADERS = {
            "load_logfc": load_logfc,
            "load_mechanism_connectivity": load_mechanism_connectivity,
            "load_rank_scores": load_rank_scores,
        }
        break
    else:
        _PROJECT_LOADERS = {}
    return _PROJECT_LOADERS


def _clean(x) -> str:
    return ("" if x is None else str(x)).strip()


# --------------------------------------------------------------------------
# layout helpers
# --------------------------------------------------------------------------
def _script_dir(script_dir: Optional[Path]) -> Path:
    return Path(script_dir).resolve() if script_dir \
        else Path(__file__).resolve().parent


def project_root(script_dir: Optional[Path] = None) -> Path:
    """<a-score> — found by walking up from the script location."""
    d = _script_dir(script_dir)
    for anc in (d, *d.parents):
        if anc.name == "a-score" or (anc / "input" / "gene_rank.json").exists():
            return anc
    return d


def result_dir(script_dir: Optional[Path] = None) -> Path:
    """Output folder mirroring the code location: main/test/<agent> ->
    result/test/<agent>, so results sit under a-score/result for the agent
    that produced them."""
    d = _script_dir(script_dir)
    root = project_root(d)
    try:
        rel = d.relative_to(root)            # e.g. main/test/claude
        return root / "result" / Path(*rel.parts[1:])
    except ValueError:
        return d


def _locate(root: Path, rels: Sequence[str], max_up: int = 3) -> Optional[Path]:
    """First existing candidate under root, then up to max_up parent dirs.

    Covers both layouts: the original pipeline tree (geneprioritizer_agent/,
    old-plot/, flat csv at the root) and this test tree (flat under
    a-score/input/). gene_id_mapping.csv only exists at the project root, so
    the upward walk keeps display names working from a data_root of a-score.
    """
    cur = Path(root)
    for _ in range(max_up + 1):
        for rel in rels:
            p = cur / rel
            if p.exists():
                return p
        cur = cur.parent
    return None


# --------------------------------------------------------------------------
# built-in fallback readers
# --------------------------------------------------------------------------
def _fallback_rank_scores(path: Path, top_n: int) -> List[dict]:
    data = json.loads(Path(path).read_text(encoding="utf-8"))
    ranking = data.get("ranking", data) if isinstance(data, dict) else data
    out = []
    for e in ranking[:top_n]:
        gid = _clean(e.get("gene_id"))
        if gid:
            out.append({"gene_id": gid, "final_score": e.get("final_score")})
    return out


def _sniff_reader(path: Path):
    """Yield rows as lists, auto-detecting tab vs comma."""
    raw = Path(path).read_text(encoding="utf-8-sig", errors="replace")
    lines = [ln for ln in raw.splitlines() if ln.strip()]
    if not lines:
        return []
    delim = "\t" if lines[0].count("\t") >= lines[0].count(",") else ","
    return list(csv.reader(lines, delimiter=delim))


def _fallback_logfc(path: Path) -> Dict[str, float]:
    rows = _sniff_reader(path)
    if not rows:
        return {}
    header = [h.strip().lower() for h in rows[0]]
    gi = next((i for i, h in enumerate(header)
               if h in ("gene_id", "gene", "geneid", "id", "")), 0)
    li = next((i for i, h in enumerate(header)
               if "logfc" in h.replace("_", "").replace(" ", "")), None)
    if li is None:
        # BioTheme_Agent/1_Detect_extract expression-table fallback: without logFC, the canonical expression
        # column (abundance) substitutes for logFC values in the expression leg (ranked by |value| descending)
        li = next((i for i, h in enumerate(header) if h == "expression"), None)
    if li is None:
        return {}
    out: Dict[str, float] = {}
    for r in rows[1:]:
        if len(r) <= max(gi, li):
            continue
        g = _clean(r[gi])
        try:
            out[g] = float(r[li])
        except (TypeError, ValueError):
            continue
    return out


_SRC_NAMES = ("source", "from", "regulator", "tf", "gene1", "node1", "src")
_TGT_NAMES = ("target", "to", "gene2", "node2", "tgt", "dst")


def load_network(path: Path) -> Tuple[List[str], List[Tuple[str, str]]]:
    """Return (sorted node list, edge list). Tolerant to header/delimiter."""
    rows = _sniff_reader(path)
    if not rows:
        return [], []
    head = [h.strip().lower() for h in rows[0]]
    si = next((i for i, h in enumerate(head) if h in _SRC_NAMES), None)
    ti = next((i for i, h in enumerate(head) if h in _TGT_NAMES), None)
    if si is None or ti is None:
        si, ti = 0, 1
        body = rows  # no recognisable header -> treat every line as data
        # but if row0 looks non-numeric-ish header, drop it heuristically
        if len(rows) > 1 and any(h in _SRC_NAMES + _TGT_NAMES for h in head):
            body = rows[1:]
    else:
        body = rows[1:]
    edges, nodes = [], set()
    for r in body:
        if len(r) <= max(si, ti):
            continue
        a, b = _clean(r[si]), _clean(r[ti])
        if not a or not b or a == b:
            continue
        edges.append((a, b))
        nodes.add(a)
        nodes.add(b)
    return sorted(nodes), edges


def _fallback_degree(path: Path) -> Dict[str, int]:
    nodes, edges = load_network(path)
    deg: Dict[str, int] = {n: 0 for n in nodes}
    seen: Set[Tuple[str, str]] = set()
    for a, b in edges:
        key = (a, b) if a < b else (b, a)
        if key in seen:
            continue
        seen.add(key)
        deg[a] += 1
        deg[b] += 1
    return deg


# --------------------------------------------------------------------------
@dataclass
class Signals:
    gene_ids: List[str] = field(default_factory=list)
    display_ids: List[str] = field(default_factory=list)
    evidence: List[float] = field(default_factory=list)     # raw final_score
    network: List[float] = field(default_factory=list)      # raw degree
    expression: List[float] = field(default_factory=list)   # |logFC|
    # context needed by scheme B / C
    network_path: Optional[Path] = None
    degree_all: Dict[str, float] = field(default_factory=dict)
    logfc_all: Dict[str, float] = field(default_factory=dict)
    in_network: List[int] = field(default_factory=list)
    has_de: List[int] = field(default_factory=list)

    def __len__(self):
        return len(self.gene_ids)


def load_display_ids(path: Path) -> Dict[str, str]:
    m: Dict[str, str] = {}
    p = Path(path)
    if not p.exists():
        return m
    with p.open(encoding="utf-8-sig", newline="") as fh:
        for row in csv.DictReader(fh):
            g, d = _clean(row.get("gene_id")), _clean(row.get("display_id"))
            if g and g != "gene":
                m[g] = d
    return m


def load_signals(data_root: Optional[Path] = None,
                 scores_csv: Optional[Path] = None,
                 top_n: Optional[int] = None,
                 script_dir: Optional[Path] = None,
                 de_path: Optional[Path] = None,
                 net_path: Optional[Path] = None) -> Signals:
    """Load the raw signals. Give either data_root or scores_csv.

    gene_rank.json (evidence) is always required; the DE table (expression leg) and the
    network edge table (network leg) are optional -- when missing, the corresponding signal is
    zeroed and Signals.network_path is None, and the caller (gene_rank.stage2) decides whether
    to drop that leg instead of failing outright.
    Explicitly passed de_path/net_path take priority over auto-detection."""
    script_dir = Path(script_dir or Path(__file__).resolve().parent)

    if scores_csv:
        return _load_from_scores_csv(Path(scores_csv), top_n)

    if not data_root:
        raise ValueError("need data_root or scores_csv")
    root = Path(data_root).resolve()   # absolute, so the upward walk in
    # _locate can leave a relative cwd like "input" and still reach the
    # project root where gene_id_mapping.csv lives
    L = _try_project_loaders(script_dir)

    rank_path = _locate(root, ("geneprioritizer_agent/gene_rank.json",
                               "gene_rank.json", "input/gene_rank.json"))
    if rank_path is None:
        raise FileNotFoundError(
            f"gene_rank.json not found under {root} (searched 3 parent levels too)")
    de_path = Path(de_path) if de_path else _locate(root, (
        "merged_DE_results_final_DEG.csv",
        "input/merged_DE_results_final_DEG.csv",
        "merged_M_N_vs_CK_final_DEG.csv",
        "input/merged_M_N_vs_CK_final_DEG.csv"))
    net_path = Path(net_path) if net_path else _locate(root, (
        "old-plot/directed_network.tsv",
        "directed_network.tsv", "input/directed_network.tsv",
        "input/directed_network_all.tsv",
        "directed_network_all.tsv"))
    # An explicitly passed path that does not exist is treated as missing (callers normally
    # guarantee existence; this is a safety net)
    if de_path is not None and not de_path.is_file():
        de_path = None
    if net_path is not None and not net_path.is_file():
        net_path = None

    cap = top_n or 10 ** 9
    if "load_rank_scores" in L:
        ranked = L["load_rank_scores"](rank_path, cap)
    else:
        ranked = _fallback_rank_scores(rank_path, cap)

    if de_path is not None:
        if "load_logfc" in L:
            logfc = L["load_logfc"](de_path)
        else:
            logfc = _fallback_logfc(de_path)
    else:
        logfc = {}

    if net_path is not None:
        if "load_mechanism_connectivity" in L:
            conn = L["load_mechanism_connectivity"](net_path)
            degree = {g: float(v.get("connectivity", 0)) for g, v in conn.items()}
        else:
            degree = {g: float(v) for g, v in _fallback_degree(net_path).items()}
    else:
        degree = {}

    # display ids: generated from input/zs11_gene_info_addSymbol_Did.txt via
    # main/test/zs11_display_id.py (BnaC09G0239100ZS -> BnaWRKY8.C09; '' when
    # the gene has no symbol alias). Falls back to the legacy 20-gene
    # gene_id_mapping.csv only when that module or file is unavailable.
    disp: Dict[str, str] = {}
    mod = _zs11_display_module()
    if mod is not None:
        disp = mod.load_display_map(start=root)
    if not disp:
        disp_path = _locate(root, ("gene_id_mapping.csv",
                                   "input/gene_id_mapping.csv"))
        disp = load_display_ids(disp_path) if disp_path else {}

    s = Signals(network_path=net_path, degree_all=degree,
                logfc_all={k: float(v) for k, v in logfc.items()})
    for e in ranked:
        g = _clean(e.get("gene_id"))
        s.gene_ids.append(g)
        s.display_ids.append(disp.get(g, ""))
        s.evidence.append(float(e.get("final_score") or 0.0))
        s.network.append(float(degree.get(g, 0.0)))
        s.expression.append(abs(float(logfc[g])) if g in logfc else 0.0)
        s.in_network.append(int(g in degree))
        s.has_de.append(int(g in logfc))
    return s


def _load_from_scores_csv(path: Path, top_n: Optional[int]) -> Signals:
    """Read the already-normalised sub-scores from gene_weighted_score.csv.

    Note: these are the 0-1 rescaled columns, not raw values. Scheme A (ranks)
    and scheme C (monotone rescaling) are unaffected by that; scheme B needs
    --data-root because it must re-read the network itself.
    """
    s = Signals()
    with Path(path).open(encoding="utf-8-sig", newline="") as fh:
        rd = csv.DictReader(fh)
        cols = rd.fieldnames or []

        def pick(*c):
            for x in c:
                if x in cols:
                    return x
            raise SystemExit(f"column not found, tried {c}; have {cols}")

        cg = pick("gene_id", "gene")
        ce = pick("evidence_score01", "evidence")
        cn = pick("network_score01", "network")
        cx = pick("expression_score01", "expression")
        cd = "display_id" if "display_id" in cols else None
        for i, row in enumerate(rd):
            if top_n and i >= top_n:
                break
            s.gene_ids.append(_clean(row.get(cg)))
            s.display_ids.append(_clean(row.get(cd)) if cd else "")
            s.evidence.append(float(row.get(ce) or 0.0))
            s.network.append(float(row.get(cn) or 0.0))
            s.expression.append(float(row.get(cx) or 0.0))
            s.in_network.append(1)
            s.has_de.append(1)
    return s


def label(s: Signals, i: int) -> str:
    return s.display_ids[i] or s.gene_ids[i]


def write_csv(rows: Sequence[dict], columns: Sequence[str], out: Path) -> None:
    out = Path(out)
    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("w", encoding="utf-8", newline="\n") as fh:
        w = csv.DictWriter(fh, fieldnames=list(columns), lineterminator="\n",
                           extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
