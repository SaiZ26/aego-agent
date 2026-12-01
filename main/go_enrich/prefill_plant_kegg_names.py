#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
Pre-fetch pathway names for all KEGG plant (Viridiplantae) species and merge them into the local
shared cache species/gokegg/cache/kegg_pathway_names.json, so runtime naming (go_enrich.kegg_names)
achieves 100% local hits for plant pathways with no dependence on rest.kegg.jp.

Steps:
  1. GET /get/br:br08601 (KEGG Organisms BRITE) -> parse the organism codes in the "Plants" group
     (note: the /organisms endpoint returns 404 on the current network, hence the BRITE file)
  2. GET /list/<org>            -> collect each plant species' pathway number set (union)
  3. GET /list/ko               -> canonical names of all ko pathways (single request, names without species suffix)
  4. Plant pathway numbers ∩ ko name table -> merge and write back to the cache (existing entries kept, atomic replacement)

Only the list-type REST endpoints of rest.kegg.jp are read, with sleep-based rate limiting between
requests; failed species are skipped and reported in a summary warning.
Retired ko numbers (e.g. ko01130, no longer in /list/ko) cannot be named; runtime falls back to the id.
Usage: python prefill_plant_kegg_names.py
"""
import json
import os
import re
import sys
import tempfile
import time
from pathlib import Path

import requests

BASE = "https://rest.kegg.jp"
# Keep consistent with kegg_names.DEFAULT_CACHE: this file is in main/go_enrich/, species is under main/
CACHE = Path(__file__).resolve().parents[1] / "species" / "gokegg" / "cache" / "kegg_pathway_names.json"
STATE = CACHE.with_name(".kegg_plant_prefill_state.json")   # resume-from-checkpoint state
TIMEOUT = 30
SLEEP = 2.5   # seconds; conservative rate limit (in practice, high-frequency requests trigger rest.kegg.jp IP throttling)
MAX_RETRIES = 2
COOLDOWN = 120  # backoff wait after consecutive failures (seconds), to avoid worsening throttling

_ORG_NUM = re.compile(r"^[a-z]{2,4}(\d{5})$")
_ORG_LINE = re.compile(r"^[A-F]\s+([a-z][a-z]{1,3})\s\s+(\S.*)$")


def _get(url: str) -> "tuple[str | None, str]":
    """GET with retries, returning (text, status): status ∈ ok / no_db (HTTP 400, no pathway
    database, not retryable) / error (network/5xx, backed off)."""
    last = None
    for attempt in range(MAX_RETRIES):
        try:
            r = requests.get(url, timeout=TIMEOUT)
            if r.status_code == 200:
                return (r.text, "ok") if r.text.strip() else (None, "no_db")
            if r.status_code == 400:
                return None, "no_db"   # a new species present in BRITE but with no pathway DB in REST; deterministic response
            last = f"HTTP {r.status_code}"
        except Exception as e:
            last = f"{type(e).__name__}: {e}"
        if attempt < MAX_RETRIES - 1:
            time.sleep(5)
    print(f"  ⚠️ GET {url} failed: {last}; backing off {COOLDOWN}s", flush=True)
    time.sleep(COOLDOWN)
    return None, "error"


def plant_organisms() -> "list[str]":
    """Parse the organism codes in the Plants group from br08601 (KEGG Organisms)."""
    text, _ = _get(f"{BASE}/get/br:br08601")
    if not text:
        sys.exit("[KEGG] Cannot fetch the BRITE organisms file (/get/br:br08601)")
    orgs, in_plants = [], False
    for line in text.splitlines():
        if line.startswith("B "):
            in_plants = line.startswith("B  Plants")
            continue
        if not in_plants:
            continue
        m = _ORG_LINE.match(line)
        if m:
            orgs.append(m.group(1))
    return sorted(set(orgs))


def plant_pathway_numbers(orgs: "list[str]") -> "set[str]":
    """Union of the 5-digit pathway numbers across all plant species' pathways; resumable (STATE records completed species)."""
    done: "list[str]" = []
    no_db: "list[str]" = []   # species present in BRITE but without a pathway DB in REST (HTTP 400), skipped permanently
    nums: "set[str]" = set()
    if STATE.exists():
        try:
            st = json.loads(STATE.read_text(encoding="utf-8"))
            done, nums = st.get("done", []), set(st.get("nums", []))
            no_db = st.get("no_db", [])
            print(f"Resuming from checkpoint: {len(done)} species completed, {len(no_db)} without pathway DB, "
                  f"{len(nums)} pathway numbers accumulated", flush=True)
        except (OSError, json.JSONDecodeError):
            pass

    def _save_state() -> None:
        fd, tmp = tempfile.mkstemp(suffix=".tmp", prefix="kegg_state_", dir=str(STATE.parent))
        with os.fdopen(fd, "w", encoding="utf-8") as f:
            json.dump({"done": done, "no_db": no_db, "nums": sorted(nums)}, f)
        os.replace(tmp, STATE)

    todo = [o for o in orgs if o not in set(done) and o not in set(no_db)]
    ok, n_err = len(done), 0
    for i, org in enumerate(todo, 1):
        # Note: /list/<org> returns the gene list; pathways require /list/pathway/<org>
        # (ids look like ath01100; the regex strips the species prefix to take the 5-digit number)
        text, status = _get(f"{BASE}/list/pathway/{org}")
        if status == "ok":
            ok += 1
            done.append(org)
            for line in text.splitlines():
                pid = line.split("\t", 1)[0].strip()
                m = _ORG_NUM.match(pid)
                if m:
                    nums.add(m.group(1))
        elif status == "no_db":
            no_db.append(org)   # no pathway DB, no backoff, no retry
        else:
            n_err += 1
        if i % 5 == 0:
            print(f"  ... {ok + len(no_db)}/{len(orgs)} species "
                  f"(no pathway DB {len(no_db)}, failed {n_err}), {len(nums)} pathway numbers accumulated", flush=True)
            _save_state()
        time.sleep(SLEEP)
    _save_state()
    print(f"Plant species: {ok} succeeded, {len(no_db)} without pathway DB, {n_err} failed; "
          f"pathway number union {len(nums)}", flush=True)
    return nums


def ko_name_table() -> "dict[str, str]":
    """ko pathway reference name table -> {'00010': 'Glycolysis / ...'}.

    Note: use /list/pathway/ko (returns 503 **pathway** names of the ko01100 form),
    not /list/ko (which returns K00001-form **enzyme/KO** numbers, not pathways).
    """
    text, _ = _get(f"{BASE}/list/pathway/ko")
    if not text:
        sys.exit("[KEGG] Cannot fetch the ko pathway list (/list/pathway/ko)")
    names = {}
    for line in text.splitlines():
        parts = line.split("\t", 1)
        if len(parts) == 2 and parts[0].startswith("ko") and parts[0][2:].isdigit():
            names[parts[0][2:]] = parts[1].strip()
    return names


def merge_cache(plants: "dict[str, str]") -> None:
    """Merge into the existing cache (existing entries take priority), written back atomically."""
    old = {}
    if CACHE.exists():
        with open(CACHE, encoding="utf-8") as f:
            old = json.load(f) or {}
    merged = dict(plants)
    merged.update(old)          # existing entries are not overwritten
    added = sorted(set(merged) - set(old))
    CACHE.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp = tempfile.mkstemp(suffix=".tmp", prefix=CACHE.stem + "_", dir=str(CACHE.parent))
    with os.fdopen(fd, "w", encoding="utf-8") as f:
        json.dump(merged, f, ensure_ascii=False, indent=2, sort_keys=True)
    os.replace(tmp, CACHE)
    print(f"Cache added {len(added)} entries (existing {len(old)} -> total {len(merged)}) -> {CACHE}")


if __name__ == "__main__":
    orgs = plant_organisms()
    print(f"KEGG plant species: {len(orgs)} (sample: {', '.join(orgs[:8])}...)", flush=True)
    nums = plant_pathway_numbers(orgs)
    konames = ko_name_table()
    print(f"/list/ko has {len(konames)} canonical names in total", flush=True)
    plants = {f"ko{n}": konames[n] for n in sorted(nums) if n in konames}
    miss = sorted(nums - set(konames))
    if miss:
        print(f"⚠️ {len(miss)} plant pathway numbers are not in /list/ko (retired, skipped): "
              f"ko{miss[0]}{'...' if len(miss) > 1 else ''}", flush=True)
    merge_cache(plants)
    STATE.unlink(missing_ok=True)   # all done, clear checkpoint state
    print("Done.", flush=True)
