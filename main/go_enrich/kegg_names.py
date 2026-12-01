#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
KEGG pathway id -> name resolver (rest.kegg.jp).

Resolves KEGG pathway ids such as ko03010 into human-readable names (e.g. Ribosome),
for local KEGG enrichment result display / medcpt semantic similarity / LLM filtering.

Mechanism (as specified by the user):
    GET https://rest.kegg.jp/get/ko03010+ko03013+...
Returns plain text, each entry separated by a lone /// line, where the NAME line is the pathway name:

    ENTRY       ko03010                     Pathway
    NAME        Ribosome
    ///
    ENTRY       ko03013                     Pathway
    NAME        Nucleocytoplasmic transport
    ///

Design:
  - Naming is authoritative from the local cache: persistent JSON cache species/gokegg/cache/kegg_pathway_names.json
    (species-agnostic, globally shared; prefill_plant_kegg_names.py pre-populates all plant pathway names).
  - Requests are issued only for cache misses; ≤10 ids per request (+ separated), sleep 1s between requests (KEGG polite rate limit <3 req/s).
  - Negative cache kegg_pathway_missing.json: ids not obtained from an HTTP 200 batch / single-id 404s are
    recorded as "confirmed missing" (e.g. the retired ko01130), not re-requested for 90 days, retried once after expiry.
  - Caches written back atomically (tempfile + os.replace).
  - Any network/parsing exception is swallowed: returns "what the cache already had + what this round fetched"; ids not obtained
    are absent from the returned dict, and the caller falls back to the id itself (never raising an exception that would break the enrichment pipeline).
"""
from __future__ import annotations

import json
import os
import time
import tempfile
from pathlib import Path
from typing import Iterable, Mapping

import requests

KEGG_GET_URL = "https://rest.kegg.jp/get/"
# kegg_names.py lives in <repo>/main/go_enrich/, with species/ under main/:
# parents[0]=go_enrich, parents[1]=main  ->  main/species/gokegg/cache/
# (previously using parents[2] landed in <repo>/species/, writing the cache elsewhere so runtime could not read it)
DEFAULT_CACHE = Path(__file__).resolve().parents[1] / "species" / "gokegg" / "cache" / "kegg_pathway_names.json"
# Negative cache: pathway ids confirmed absent from KEGG (e.g. the retired ko01130), avoiding repeated futile requests each run
MISSING_CACHE = DEFAULT_CACHE.with_name("kegg_pathway_missing.json")
MISSING_TTL_DAYS = 90    # negative-cache entries are retried once after this many days (KEGG may reintroduce the id)
BATCH_SIZE = 10          # KEGG get accepts at most 10 entries per request
REQUEST_INTERVAL = 1.0   # seconds; polite rate limit (KEGG suggests <3 req/s)
TIMEOUT = 15             # per-request timeout (rest.kegg.jp occasionally has SSL/connection hiccups; pairs with retries)
MAX_RETRIES = 3          # retry count per failed batch (exponential backoff 1s/2s/4s)


def _parse_entries(text: str) -> "dict[str, str]":
    """Parse the plain-text response of rest.kegg.jp/get, returning {ko_id: name}.
    The second token of the ENTRY line is the id; the rest of the NAME line is the name (only the first NAME line per entry is taken)."""
    out: dict[str, str] = {}
    cur_id = None
    for line in text.splitlines():
        if line.strip() == "///":
            cur_id = None
            continue
        if line.startswith("ENTRY"):
            parts = line.split()
            cur_id = parts[1] if len(parts) >= 2 else None
        elif line.startswith("NAME") and cur_id:
            name = line[len("NAME"):].strip()
            if name:
                out[cur_id] = name
            cur_id = None   # the entry ends after its first NAME line
    return out


def _fetch_batch(ids: "list[str]") -> "tuple[dict[str, str], bool]":
    """GET a batch of ids (≤BATCH_SIZE), returning ({id: name}, confirmed).

    confirmed=True means the result is authoritative: with 200, parsed names are trusted and
    **ids that failed to parse genuinely do not exist in KEGG** (e.g. the retired ko01130),
    so they can safely go into the negative cache; the same applies to single-id 404 batches
    (KEGG returns 404 for nonexistent entries). confirmed=False means a network/HTTP failure,
    where missing merely means "not fetched" and cannot invalidate the id.
    For mixed-batch 404s (a dead id dragging live ids along), each id is queried once singly:
    live ids get their names, dead ids get confirmed.
    rest.kegg.jp occasionally has SSL/connection hiccups, so retries use exponential backoff;
    on total failure returns ({}, False)."""
    url = KEGG_GET_URL + "+".join(ids)
    last_err = None
    for attempt in range(MAX_RETRIES):
        try:
            resp = requests.get(url, timeout=TIMEOUT)
            if resp.status_code == 200:
                return _parse_entries(resp.text), True
            if resp.status_code == 404:
                if len(ids) == 1:
                    return {}, True   # single-id 404 -> confirmed missing
                got: "dict[str, str]" = {}
                for one in ids:       # mixed-batch 404 -> query each id singly (one pass, no retries)
                    g, c = _fetch_batch([one])
                    if c:
                        got.update(g)
                    time.sleep(REQUEST_INTERVAL)
                return got, True
            last_err = f"HTTP {resp.status_code}"
        except Exception as e:
            last_err = f"{type(e).__name__}: {e}"
        if attempt < MAX_RETRIES - 1:
            time.sleep(2 ** attempt)   # 1s, 2s, 4s
    if last_err:
        print(f"⚠️  [KEGG] Batch {ids[:3]}{'...' if len(ids)>3 else ''} name fetch failed (retried {MAX_RETRIES} times): {last_err}")
    return {}, False


def _save_cache(cache_path: Path, mapping: Mapping[str, str]) -> None:
    cache_path.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp = tempfile.mkstemp(suffix=".tmp", prefix=cache_path.stem + "_", dir=str(cache_path.parent))
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as f:
            json.dump(dict(mapping), f, ensure_ascii=False, indent=2, sort_keys=True)
        os.replace(tmp, cache_path)
    except BaseException:
        if os.path.exists(tmp):
            try:
                os.remove(tmp)
            except OSError:
                pass
        raise


def _load_missing(missing_path: Path) -> "dict[str, str]":
    """Read the negative cache {id: record time ISO}; treated as empty when corrupted."""
    try:
        if missing_path.exists():
            with open(missing_path, encoding="utf-8") as f:
                return json.load(f) or {}
    except (OSError, json.JSONDecodeError):
        pass
    return {}


def _save_missing(missing_path: Path, missing: Mapping[str, str]) -> None:
    """Atomically write the negative cache; failures do not affect the main flow."""
    try:
        missing_path.parent.mkdir(parents=True, exist_ok=True)
        fd, tmp = tempfile.mkstemp(suffix=".tmp", prefix=missing_path.stem + "_",
                                   dir=str(missing_path.parent))
        with os.fdopen(fd, "w", encoding="utf-8") as f:
            json.dump(dict(missing), f, ensure_ascii=False, indent=2, sort_keys=True)
        os.replace(tmp, missing_path)
    except Exception:
        pass


def fetch_kegg_pathway_names(
    pathway_ids: Iterable[str],
    cache_path: "str | os.PathLike | None" = None,
    enabled: bool = True,
) -> "dict[str, str]":
    """Return {pathway_id: name}; naming is authoritative from the local cache, with the network only as a cache-miss fallback.

    - The local cache (kegg_pathway_names.json, species-agnostic, globally shared) takes priority;
      all plant pathway names are pre-populated (prefill_plant_kegg_names.py), so plant species
      normally run with zero requests.
    - Only ids that miss the cache and are not in the negative cache (kegg_pathway_missing.json,
      which records confirmed-missing ids, expiring after 90 days for one retry) trigger requests;
      results are written back to the cache. Ids not obtained from an HTTP 200 batch are treated as
      confirmed missing and recorded in the negative cache (a notice is printed on first recording).
    - enabled=False returns {} directly (the caller should fall back to the id).
    - Any exception is swallowed: returns "what the cache already had + what this round fetched";
      unfetched ids are absent from the returned dict, and the caller falls back to the id itself,
      never interrupting the enrichment pipeline.
    """
    if not enabled:
        return {}
    ids = sorted({str(x).strip() for x in pathway_ids if str(x).strip()})
    if not ids:
        return {}

    cache_path = Path(cache_path) if cache_path else DEFAULT_CACHE
    mapping: dict[str, str] = {}
    if cache_path.exists():
        try:
            with open(cache_path, encoding="utf-8") as f:
                mapping = json.load(f) or {}
        except (OSError, json.JSONDecodeError):
            mapping = {}

    missing_path = Path(cache_path).with_name("kegg_pathway_missing.json")
    known_missing = _load_missing(missing_path)
    now = time.time()
    ttl = MISSING_TTL_DAYS * 86400

    def _is_known_dead(pid: str) -> bool:
        ts = known_missing.get(pid)
        if ts is None:
            return False
        try:
            if now - float(ts) < ttl:
                return True
        except (TypeError, ValueError):
            return True
        return False   # negative cache expired -> retry once this round

    missing = [i for i in ids if i not in mapping and not _is_known_dead(i)]
    dead_confirmed: "list[str]" = []
    fetched_any = False
    if missing:
        for k in range(0, len(missing), BATCH_SIZE):
            batch = missing[k:k + BATCH_SIZE]
            try:
                got, confirmed = _fetch_batch(batch)
            except Exception:
                got, confirmed = {}, False
            if got:
                mapping.update(got)
                fetched_any = True
            if confirmed:
                # 200 batch without a parsed name / single-id 404 -> KEGG confirmed these ids do not exist
                dead_confirmed.extend(i for i in batch if i not in mapping)
            if k + BATCH_SIZE < len(missing):
                time.sleep(REQUEST_INTERVAL)
        if fetched_any:
            try:
                _save_cache(cache_path, mapping)
                print(f"🌐 [KEGG] Resolved pathway names: {sum(1 for i in missing if i in mapping)}/{len(missing)} newly fetched this round, "
                      f"cache total {len(mapping)} -> {cache_path.name}")
            except Exception:
                pass   # cache-write failure does not affect the return value
        if dead_confirmed:
            for i in dead_confirmed:
                if i not in known_missing:
                    print(f"ℹ️  [KEGG] {i} does not exist in KEGG (recorded in the negative cache, retried after {MISSING_TTL_DAYS} days)")
                known_missing[i] = str(now)
            _save_missing(missing_path, known_missing)

    return {i: mapping[i] for i in ids if i in mapping}
