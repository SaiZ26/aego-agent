# -*- coding: utf-8 -*-
"""html_renderer.py — inline ECharts + embed graph data into a self-contained HTML.

The output HTML opens offline via file:// (no external src/href). Graph data is
injected into a <script type="application/json"> island (esc_json escapes
< > & U+2028/2029 so no </script> break-out is possible); echarts.min.js is
inlined from a vendor/ cache, downloaded once with a 3-CDN fallback chain.
"""
from __future__ import annotations

import json
from pathlib import Path

import requests
from jinja2 import Environment, FileSystemLoader

import provenance as prov

AGENT_DIR = Path(__file__).resolve().parent
TEMPLATE_DIR = AGENT_DIR / "templates"
VENDOR_DIR = AGENT_DIR / "vendor"

ECHARTS_URLS = [
    "https://cdn.jsdelivr.net/npm/echarts@5.5.1/dist/echarts.min.js",
    "https://unpkg.com/echarts@5.5.1/dist/echarts.min.js",
    "https://registry.npmmirror.com/echarts/-/5.5.1/files/dist/echarts.min.js",
]
ECHARTS_MIN_BYTES = 100_000  # sanity floor for a real echarts build


def esc_json(obj) -> str:
    """JSON -> safe-to-embed string inside <script type="application/json">."""
    s = json.dumps(obj, ensure_ascii=False, separators=(",", ":"))
    return (
        s.replace("<", "\\u003c")
        .replace(">", "\\u003e")
        .replace("&", "\\u0026")
        .replace("\u2028", "\\u2028")
        .replace("\u2029", "\\u2029")
    )


def ensure_echarts(refresh: bool = False) -> str:
    """Return echarts.min.js source, caching it under vendor/."""
    VENDOR_DIR.mkdir(parents=True, exist_ok=True)
    fp = VENDOR_DIR / "echarts.min.js"
    if fp.exists() and not refresh and fp.stat().st_size > ECHARTS_MIN_BYTES:
        return fp.read_text(encoding="utf-8")

    errors = []
    for url in ECHARTS_URLS:
        try:
            r = requests.get(url, timeout=90)
            r.raise_for_status()
            js = r.text
            if len(js) > ECHARTS_MIN_BYTES and "echarts" in js[:5000].lower():
                fp.write_text(js, encoding="utf-8")
                return js
            errors.append(f"{url}: unexpected content ({len(js)} bytes)")
        except Exception as exc:  # noqa: BLE001 - report all chain failures
            errors.append(f"{url}: {exc}")
    if fp.exists():  # stale cache beats failure
        print(f"[warn] echarts download failed, using stale cache {fp}")
        return fp.read_text(encoding="utf-8")
    raise RuntimeError("cannot obtain echarts.min.js (never generating HTML that references a CDN):\n  " + "\n  ".join(errors))


def render_html(graph: dict, echarts_js: str, default_top: int, out_path: Path) -> Path:
    meta = graph["meta"]
    env = Environment(
        loader=FileSystemLoader(str(TEMPLATE_DIR)),
        autoescape=False,
        keep_trailing_newline=True,
    )
    tpl = env.get_template("trace_network.html.j2")
    html = tpl.render(
        DATA_JSON=esc_json(graph),
        ECHARTS_JS=echarts_js,
        DEFAULT_TOP=default_top,
        DATASET_NAME=Path(meta["dataset_path"]).name,
        DATASET_SPECIES=Path(meta["dataset_path"]).parent.name,
        SCORE_VERSION=meta.get("score_version", ""),
        COUNTS=meta.get("counts", {}),
        PPI_EDGES_TOTAL=meta.get("ppi_edges_total", 0),
        FORMULAS=meta.get("formulas", {}),
        # Plan A: audit constants (taint/thresholds are not hardcoded front-end, injected from the provenance module)
        AUDIT_DEFAULT=False,
        PROV_META=esc_json({
            "taint": prov.COMPONENT_TAINT,
            "flag_confidence": prov.FLAG_CONFIDENCE,
            "sig_alpha": prov.SIG_ALPHA,
            "unsupported_warn_ratio": prov.UNSUPPORTED_WARN_RATIO,
            "dependency_warn": prov.DEPENDENCY_WARN,
        }),
    )
    if "</script" in echarts_js.lower():
        raise RuntimeError("echarts.min.js contains '</script', cannot inline safely")
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(html, encoding="utf-8")
    return out_path
