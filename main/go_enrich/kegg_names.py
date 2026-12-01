#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
KEGG pathway id -> name 解析器（rest.kegg.jp）。

把 ko03010 这样的 KEGG 通路 id 解析为人类可读的名字（如 Ribosome），供本地 KEGG
富集结果展示 / medcpt 语义相似度 / LLM 过滤使用。

机制（按用户指定）：
    GET https://rest.kegg.jp/get/ko03010+ko03013+...
返回纯文本，每个 entry 以独占一行的 /// 分隔，其中 NAME 行即通路名：

    ENTRY       ko03010                     Pathway
    NAME        Ribosome
    ///
    ENTRY       ko03013                     Pathway
    NAME        Nucleocytoplasmic transport
    ///

设计：
  - 命名以本地缓存为准：持久 JSON 缓存 species/gokegg/cache/kegg_pathway_names.json
    （物种无关、全局共享；prefill_plant_kegg_names.py 预灌了全部植物通路名）。
  - 只为缓存未命中的 id 发请求；每请求 ≤10 个 id（+ 分隔），请求间 sleep 1s（KEGG 礼貌限速 <3 req/s）。
  - 负缓存 kegg_pathway_missing.json：HTTP 200 批次里没拿到 / 单 id 404 的 id 记为
    「确认不存在」（如退役的 ko01130），90 天内不再请求，过期重试一次。
  - 原子写回缓存（tempfile + os.replace）。
  - 任何网络/解析异常都被吞掉：返回「缓存已有的 + 这轮拿到的」；拿不到的 id 不出现在
    返回字典里，调用方对其回退为 id 本身（绝不抛异常打断富集流水线）。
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
# kegg_names.py 位于 <repo>/main/go_enrich/，species/ 在 main/ 下：
# parents[0]=go_enrich, parents[1]=main  ->  main/species/gokegg/cache/
# （此前用 parents[2] 会错落在 <repo>/species/，造成缓存写到别处、运行时读不到）
DEFAULT_CACHE = Path(__file__).resolve().parents[1] / "species" / "gokegg" / "cache" / "kegg_pathway_names.json"
# 负缓存：确认在 KEGG 中不存在的通路 id（如退役的 ko01130），避免每次运行反复无效请求
MISSING_CACHE = DEFAULT_CACHE.with_name("kegg_pathway_missing.json")
MISSING_TTL_DAYS = 90    # 负缓存条目超过该天数后重试一次（KEGG 可能重新引入编号）
BATCH_SIZE = 10          # KEGG get 每请求最多 10 个 entry
REQUEST_INTERVAL = 1.0   # 秒；礼貌限速（KEGG 建议 <3 req/s）
TIMEOUT = 15             # 单请求超时（rest.kegg.jp 偶发 SSL/连接抖动，配合重试）
MAX_RETRIES = 3          # 单批次失败重试次数（指数退避 1s/2s/4s）


def _parse_entries(text: str) -> "dict[str, str]":
    """解析 rest.kegg.jp/get 的纯文本响应，返回 {ko_id: name}。
    ENTRY 行第二个 token 是 id；NAME 行余下内容是名字（一个 entry 只取首个 NAME 行）。"""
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
            cur_id = None   # 取首个 NAME 行后即结束本 entry
    return out


def _fetch_batch(ids: "list[str]") -> "tuple[dict[str, str], bool]":
    """对一批 id（≤BATCH_SIZE）发 GET，返回 ({id: name}, confirmed)。

    confirmed=True 表示结果权威：200 时解析出的名字可信，且**没解析到的 id 是
    KEGG 里真的不存在**（如已退役的 ko01130），可安全记入负缓存；404 的单 id
    批次同理（KEGG 对不存在的 entry 返回 404）。confirmed=False 表示网络/HTTP
    失败，缺失只是「没拿到」，不能判定 id 无效。
    混合批次 404（含死 id 连累活 id）时逐个单查一次：活 id 正常取名，死 id 确认。
    rest.kegg.jp 偶发 SSL/连接抖动，故带指数退避重试；全部失败返回 ({}, False)。"""
    url = KEGG_GET_URL + "+".join(ids)
    last_err = None
    for attempt in range(MAX_RETRIES):
        try:
            resp = requests.get(url, timeout=TIMEOUT)
            if resp.status_code == 200:
                return _parse_entries(resp.text), True
            if resp.status_code == 404:
                if len(ids) == 1:
                    return {}, True   # 单 id 404 -> 确认不存在
                got: "dict[str, str]" = {}
                for one in ids:       # 混合批次 404 -> 逐个单查（一次性，不重试）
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
        print(f"⚠️  [KEGG] 批次 {ids[:3]}{'...' if len(ids)>3 else ''} 取名失败（重试 {MAX_RETRIES} 次）：{last_err}")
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
    """读负缓存 {id: 记录时间ISO}；损坏时视为空。"""
    try:
        if missing_path.exists():
            with open(missing_path, encoding="utf-8") as f:
                return json.load(f) or {}
    except (OSError, json.JSONDecodeError):
        pass
    return {}


def _save_missing(missing_path: Path, missing: Mapping[str, str]) -> None:
    """原子写负缓存；失败不影响主流程。"""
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
    """返回 {pathway_id: name}；命名以本地缓存为准，网络只在缓存未命中时兜底。

    - 本地缓存（kegg_pathway_names.json，物种无关全局共享）优先，预灌了全部
      植物通路名（prefill_plant_kegg_names.py），植物物种正常情况下全程零请求。
    - 缓存未命中且不在负缓存（kegg_pathway_missing.json，记录确认不存在的 id，
      90 天过期重试）的，才发请求补全并写回缓存；HTTP 200 批次里没拿到的 id
      视为确认不存在，记入负缓存（首次记入时打印一条提示）。
    - enabled=False 直接返回 {}（调用方应回退为 id）。
    - 任何异常都被吞掉：返回「缓存已有的 + 本轮拿到的」；拿不到的 id 不在返回
      字典中，调用方对其回退为 id 本身，绝不打断富集流水线。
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
        return False   # 负缓存过期 -> 本轮重试一次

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
                # 200 批次未解析到 / 单 id 404 -> KEGG 确认没有这些 id
                dead_confirmed.extend(i for i in batch if i not in mapping)
            if k + BATCH_SIZE < len(missing):
                time.sleep(REQUEST_INTERVAL)
        if fetched_any:
            try:
                _save_cache(cache_path, mapping)
                print(f"🌐 [KEGG] 解析通路名：本轮新取 {sum(1 for i in missing if i in mapping)}/{len(missing)} 个，"
                      f"缓存累计 {len(mapping)} 个 -> {cache_path.name}")
            except Exception:
                pass   # 写缓存失败不影响返回
        if dead_confirmed:
            for i in dead_confirmed:
                if i not in known_missing:
                    print(f"ℹ️  [KEGG] {i} 在 KEGG 中不存在（已记入负缓存，{MISSING_TTL_DAYS} 天后重试）")
                known_missing[i] = str(now)
            _save_missing(missing_path, known_missing)

    return {i: mapping[i] for i in ids if i in mapping}
