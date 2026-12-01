#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
预取 KEGG 全部植物 (Viridiplantae) 物种的通路名称, 合并进本地共享缓存
species/gokegg/cache/kegg_pathway_names.json, 使运行时命名 (go_enrich.kegg_names)
对植物通路 100% 本地命中、不再依赖 rest.kegg.jp。

步骤:
  1. GET /get/br:br08601 (KEGG Organisms BRITE) -> 解析 "Plants" 分组的物种编码
     (注: /organisms 端点在当前网络 404, 故走 BRITE 文件)
  2. GET /list/<org>            -> 收集每个植物物种的通路编号集合 (并集)
  3. GET /list/ko               -> 全部 ko 通路的规范名称 (单请求, 名字无物种后缀)
  4. 植物通路编号 ∩ ko 名称表   -> 合并写回缓存 (保留既有条目, 原子替换)

只读 rest.kegg.jp 的 list 类接口, 请求间 sleep 限速; 失败的物种跳过并汇总警告。
已退役的 ko 编号 (如 ko01130, /list/ko 已不含) 无法取名, 运行时按 id 回退。
用法: python prefill_plant_kegg_names.py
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
# 与 kegg_names.DEFAULT_CACHE 保持一致：本文件在 main/go_enrich/，species 在 main/ 下
CACHE = Path(__file__).resolve().parents[1] / "species" / "gokegg" / "cache" / "kegg_pathway_names.json"
STATE = CACHE.with_name(".kegg_plant_prefill_state.json")   # 断点续跑状态
TIMEOUT = 30
SLEEP = 2.5   # 秒; 保守限速 (实测高频请求会触发 rest.kegg.jp 对 IP 限速)
MAX_RETRIES = 2
COOLDOWN = 120  # 连续失败后的退避等待 (秒), 避免加重限速

_ORG_NUM = re.compile(r"^[a-z]{2,4}(\d{5})$")
_ORG_LINE = re.compile(r"^[A-F]\s+([a-z][a-z]{1,3})\s\s+(\S.*)$")


def _get(url: str) -> "tuple[str | None, str]":
    """带重试的 GET, 返回 (文本, 状态): status ∈ ok / no_db (HTTP 400, 无通路库,
    不可重试) / error (网络/5xx, 已退避)。"""
    last = None
    for attempt in range(MAX_RETRIES):
        try:
            r = requests.get(url, timeout=TIMEOUT)
            if r.status_code == 200:
                return (r.text, "ok") if r.text.strip() else (None, "no_db")
            if r.status_code == 400:
                return None, "no_db"   # BRITE 有、REST 无通路库的新物种, 确定性响应
            last = f"HTTP {r.status_code}"
        except Exception as e:
            last = f"{type(e).__name__}: {e}"
        if attempt < MAX_RETRIES - 1:
            time.sleep(5)
    print(f"  ⚠️ GET {url} 失败: {last}; 退避 {COOLDOWN}s", flush=True)
    time.sleep(COOLDOWN)
    return None, "error"


def plant_organisms() -> "list[str]":
    """从 br08601 (KEGG Organisms) 解析 Plants 分组的物种编码。"""
    text, _ = _get(f"{BASE}/get/br:br08601")
    if not text:
        sys.exit("[KEGG] 无法获取 BRITE 物种文件 (/get/br:br08601)")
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
    """所有植物物种通路的 5 位编号并集; 断点续跑 (STATE 记录已完成的物种)。"""
    done: "list[str]" = []
    no_db: "list[str]" = []   # BRITE 有但 REST 无通路库的物种 (HTTP 400), 永久跳过
    nums: "set[str]" = set()
    if STATE.exists():
        try:
            st = json.loads(STATE.read_text(encoding="utf-8"))
            done, nums = st.get("done", []), set(st.get("nums", []))
            no_db = st.get("no_db", [])
            print(f"断点续跑: 已完成 {len(done)} 物种, 无通路库 {len(no_db)} 个, "
                  f"已累计 {len(nums)} 通路编号", flush=True)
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
        # 注意: /list/<org> 返回的是基因列表; 通路要用 /list/pathway/<org>
        # (id 形如 ath01100, 正则剥物种前缀取 5 位编号)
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
            no_db.append(org)   # 无通路库, 不退避不重试
        else:
            n_err += 1
        if i % 5 == 0:
            print(f"  ... {ok + len(no_db)}/{len(orgs)} 物种 "
                  f"(无通路库 {len(no_db)}, 失败 {n_err}), 累计通路编号 {len(nums)}", flush=True)
            _save_state()
        time.sleep(SLEEP)
    _save_state()
    print(f"植物物种: 成功 {ok}, 无通路库 {len(no_db)}, 失败 {n_err}; "
          f"通路编号并集 {len(nums)} 个", flush=True)
    return nums


def ko_name_table() -> "dict[str, str]":
    """ko 通路参考名表 -> {'00010': 'Glycolysis / ...'}。

    注意用 /list/pathway/ko（返回 503 条 ko01100 形式的**通路**名），
    而非 /list/ko（返回 K00001 形式的**酶/KO** 编号，不是通路）。
    """
    text, _ = _get(f"{BASE}/list/pathway/ko")
    if not text:
        sys.exit("[KEGG] 无法获取 ko 通路列表 (/list/pathway/ko)")
    names = {}
    for line in text.splitlines():
        parts = line.split("\t", 1)
        if len(parts) == 2 and parts[0].startswith("ko") and parts[0][2:].isdigit():
            names[parts[0][2:]] = parts[1].strip()
    return names


def merge_cache(plants: "dict[str, str]") -> None:
    """合并进现有缓存 (既有条目优先), 原子写回。"""
    old = {}
    if CACHE.exists():
        with open(CACHE, encoding="utf-8") as f:
            old = json.load(f) or {}
    merged = dict(plants)
    merged.update(old)          # 既有条目不覆盖
    added = sorted(set(merged) - set(old))
    CACHE.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp = tempfile.mkstemp(suffix=".tmp", prefix=CACHE.stem + "_", dir=str(CACHE.parent))
    with os.fdopen(fd, "w", encoding="utf-8") as f:
        json.dump(merged, f, ensure_ascii=False, indent=2, sort_keys=True)
    os.replace(tmp, CACHE)
    print(f"缓存新增 {len(added)} 条 (既有 {len(old)} 条 -> 共 {len(merged)} 条) -> {CACHE}")


if __name__ == "__main__":
    orgs = plant_organisms()
    print(f"KEGG 植物物种: {len(orgs)} 个 (样例: {', '.join(orgs[:8])}...)", flush=True)
    nums = plant_pathway_numbers(orgs)
    konames = ko_name_table()
    print(f"/list/ko 共 {len(konames)} 条规范名称", flush=True)
    plants = {f"ko{n}": konames[n] for n in sorted(nums) if n in konames}
    miss = sorted(nums - set(konames))
    if miss:
        print(f"⚠️ {len(miss)} 个植物通路编号不在 /list/ko 中 (已退役, 跳过): "
              f"ko{miss[0]}{'...' if len(miss) > 1 else ''}", flush=True)
    merge_cache(plants)
    STATE.unlink(missing_ok=True)   # 全部完成, 清断点状态
    print("完成。", flush=True)
