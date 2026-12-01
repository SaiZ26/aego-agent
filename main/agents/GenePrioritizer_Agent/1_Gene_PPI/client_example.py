#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Python 调用 PPI 推理 API 的示例。

本文件演示三类用法：
  1. 小批次同步打分        -> POST /ppi/sync        （直接返回结果）
  2. 大批量异步打分        -> POST /ppi/submit      （返回 job_id，再轮询结果）
  3. 支持的物种 / 参考基因组，以及如何在 species / version 参数中填写

只用到 Python 标准库（urllib + json），无需 pip install 任何包。
直接运行：
    python client_example.py
覆盖默认地址或密钥：
    PPI_API_URL=https://yanglab.hzau.edu.cn/test_ppi \\
    PPI_API_KEY=ppi_xxxxx \\
    python client_example.py

端点与密钥的解析（.api_keys 每行 "<base_url> <api_key>" 配对，兼容只写 key
的旧格式行）：
    默认端点 = $PPI_API_URL > .api_keys 首个配对行的 URL > 内置域名端点
    （除域名部署外另有一个内网 IP 直连部署, 数据更全 (含 taestiv/v1.1),
      两部署 key 不通用; 具体地址向服务方申请获取）
    key     = $PPI_API_KEY > 与当前端点 URL 配对的 key > .api_keys 首行 key

TLS 证书（yanglab.hzau.edu.cn 只发叶子证书、不下发中间证书，且其 CA
不在默认信任库，故默认严格校验会失败：CERTIFICATE_VERIFY_FAILED）：
    同目录存在 cnTrusRSAOVSSLCA2.pem / ppi_ca_bundle.pem 时对 https 端点
    自动补链（仍严格校验），无需配置；
    PPI_CA_BUNDLE=/path/to/cntrus-intermediate.pem   # 显式指定补链文件
    PPI_INSECURE=1                                   # 关闭校验，仅内网应急
"""

from __future__ import annotations

import json
import os
import ssl
import time
import urllib.error
import urllib.request

# --------------------------------------------------------------------------- #
# 1. 配置：服务地址 & API key
# --------------------------------------------------------------------------- #
FALLBACK_BASE_URL = "https://yanglab.hzau.edu.cn/test_ppi"


def _load_credentials() -> list[tuple[str | None, str]]:
    """解析本目录 .api_keys：每行 "<base_url> <api_key>"（兼容只写 key 的旧格式）。

    返回 [(绑定的 base_url 或 None, key), ...]，按文件行序；文件不存在返回 []。
    两个部署的 key 不通用，靠这里的配对关系自动选对 key。
    """
    key_file = os.path.join(os.path.dirname(os.path.abspath(__file__)), ".api_keys")
    entries: list[tuple[str | None, str]] = []
    if not os.path.exists(key_file):
        return entries
    with open(key_file) as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split()
            if len(parts) >= 2 and parts[0].startswith(("http://", "https://")):
                entries.append((parts[0].rstrip("/"), parts[1]))
            else:
                entries.append((None, parts[0]))
    return entries


_CREDENTIALS = _load_credentials()


def _default_base_url() -> str:
    """$PPI_API_URL > .api_keys 首个配对行的 URL > 内置域名端点。"""
    env = (os.environ.get("PPI_API_URL") or "").strip().rstrip("/")
    if env:
        return env
    for url, _key in _CREDENTIALS:
        if url:
            return url
    return FALLBACK_BASE_URL


BASE_URL = _default_base_url()


# 同目录下自动补链用的中间证书（yanglab.hzau.edu.cn 只发叶子证书）
_AUTO_CA_FILENAMES = ("cnTrusRSAOVSSLCA2.pem", "ppi_ca_bundle.pem")


def _build_ssl_context(base_url: str = BASE_URL) -> ssl.SSLContext | None:
    """构造 HTTPS 校验上下文；返回 None 表示沿用 urllib 默认行为。

    背景：yanglab.hzau.edu.cn 只发送叶子证书、不下发中间证书
    ``cnTrus RSA OV SSL CA 2``，且该 CA 不在系统/certifi 信任库中，因此默认
    严格校验会直接失败（CERTIFICATE_VERIFY_FAILED: unable to get local issuer
    certificate）。该中间证书交叉签名至公信的 Sectigo Public Server
    Authentication Root R46，故只需补这一张中间证书即可链到受信根。

    补链文件来源（优先级从高到低，均**保持严格校验**）：
      PPI_CA_BUNDLE  PEM 路径。额外载入其中的证书/CA；也可指向自签 CA 或
                     合并后的 bundle。
      同目录自动补链  https 端点且本目录存在 cnTrusRSAOVSSLCA2.pem /
                     ppi_ca_bundle.pem 时自动追加（无需任何配置）。

    环境变量：
      PPI_INSECURE   =1 时关闭证书与主机名校验。仅限内网可信环境显式 opt-in。
    """
    ca_bundle = (os.environ.get("PPI_CA_BUNDLE") or "").strip()
    insecure = (os.environ.get("PPI_INSECURE") or "").strip() == "1"
    if not ca_bundle and not insecure and not base_url.startswith("https://"):
        return None
    ctx = ssl.create_default_context()
    if ca_bundle:
        if not os.path.isfile(ca_bundle):
            raise RuntimeError(f"PPI_CA_BUNDLE 指向的文件不存在: {ca_bundle}")
        # 注意：create_default_context(cafile=...) 是**替换**默认信任库，仅给
        # 中间证书会因缺根而失败。这里保留系统/certifi 默认 CA，再把 bundle
        # 里的证书**追加**进去，形成真正的"补链"。
        ctx.load_verify_locations(cafile=ca_bundle)
    elif not insecure:
        # https 端点自动补链：追加同目录的中间证书 PEM
        here = os.path.dirname(os.path.abspath(__file__))
        for name in _AUTO_CA_FILENAMES:
            candidate = os.path.join(here, name)
            if os.path.isfile(candidate):
                ctx.load_verify_locations(cafile=candidate)
                break
    if insecure:
        # 明确 opt-in：仅在 PPI_CA_BUNDLE 未生效的应急场景使用
        ctx.check_hostname = False
        ctx.verify_mode = ssl.CERT_NONE
    return ctx


def _select_api_key(base_url: str) -> str:
    """按端点选 key：$PPI_API_KEY > 与 base_url 配对的 key > .api_keys 首个 key。

    两个部署的 key 不通用（IP 直连与域名各发各的），配对信息在 .api_keys
    每行 "<base_url> <api_key>" 里；旧格式行（只写 key）不绑定端点。
    """
    env_key = os.environ.get("PPI_API_KEY", "").strip()
    if env_key:
        return env_key
    url = (base_url or "").rstrip("/")
    for bound, key in _CREDENTIALS:
        if bound and bound.rstrip("/") == url:
            return key
    if _CREDENTIALS:
        return _CREDENTIALS[0][1]
    raise RuntimeError(
        "未找到 API key：请设置环境变量 PPI_API_KEY，"
        "或在 1_Gene_PPI/.api_keys 中放入 key（每行 '<base_url> <key>' 或单独 key）。"
    )


API_KEY = _select_api_key(BASE_URL)


# --------------------------------------------------------------------------- #
# 2. 支持的物种与参考基因组
# --------------------------------------------------------------------------- #
# 下表来自 /species 接口（2026-07 抓取）。species / version 这两个字段要
# 【原样】填进请求体；common_name 只是方便对照，genes_mapped 是已建立映射的
# 基因数，note 标注了已知的风险 / 注意事项。
# 以 /species 的实时返回为准（基因数与可用性会随注释更新而变化）。
SUPPORTED_SPECIES = [
    # species,     version,              common_name,           genes_mapped, note
    ("bnapus",  "Darmor.v4.1",       "甘蓝型油菜 Brassica napus",      101040, "mRNA-only; gene_id=mRNA.ID, protein_id=Alias"),
    ("bnapus",  "Darmor.v10",        "甘蓝型油菜 Brassica napus",      108190, "mRNA-only; gene_id=protein_id=mRNA.ID"),
    ("bnapus",  "ZS11.v0",           "甘蓝型油菜 Brassica napus",      100919, "风险：gff 用 scaffold id，fasta 用 chr id，覆盖率低"),
    ("cannum",  "Zunla-1_v2.0",      "辣椒 Capsicum annuum",            35336, ""),
    ("cannum",  "Chiltepin_v2.0",    "辣椒 Capsicum annuum",            34476, ""),
    ("cannum",  "Pepper_v1.55",      "辣椒 Capsicum annuum",            30242, "fasta header == gene_id（如 CA01g00010）"),
    ("cannum",  "Zunla-1_v3.0",      "辣椒 Capsicum annuum",            39068, ""),
    ("ghir",    "TM1_CRI",           "陆地棉 Gossypium hirsutum",       73624, ""),
    ("ghir",    "TM1_HAU",           "陆地棉 Gossypium hirsutum",       70199, ""),
    ("ghir",    "TM1_NBI",           "陆地棉 Gossypium hirsutum",       70478, ""),
    ("ghir",    "TM1_WHU",           "陆地棉 Gossypium hirsutum",       74350, ""),
    ("ghir",    "TM1_ZJU",           "陆地棉 Gossypium hirsutum",       72761, ""),
    ("ghir",    "TM1_UTX",           "陆地棉 Gossypium hirsutum",           0, "不可用：gff/fasta id 体系不兼容，覆盖率≈0"),
    ("gmax",    "Williams82.a1.v1",  "大豆 Glycine max",                54175, ""),
    ("gmax",    "Williams82.a2.v1",  "大豆 Glycine max",                56044, ""),
    ("gmax",    "Williams82.a4.v1",  "大豆 Glycine max",                52872, ""),
    ("osativa", "osa1_r7",           "水稻 Oryza sativa",               39049, ""),
    ("slyc",    "SL2.5",             "番茄 Solanum lycopersicum",       34725, ""),
    ("slyc",    "SL3.0",             "番茄 Solanum lycopersicum",       35768, ""),
    ("slyc",    "SL4.0",             "番茄 Solanum lycopersicum",       34075, ""),
    ("slyc",    "SL5.0",             "番茄 Solanum lycopersicum",       36648, ""),
    ("stuber",  "DM_v6.1",           "马铃薯 Solanum tuberosum",        32917, ""),
    ("stuber",  "PGSC_DM_v3.4",      "马铃薯 Solanum tuberosum",        39028, "gff 用 DMT(transcript) id，fasta 映射 DMT->DMP"),
    ("taestiv", "iwgsc_refseqv2.1",  "小麦 Triticum aestivum",         102338, ""),
    ("taestiv", "iwgsc_refseqv1.0",  "小麦 Triticum aestivum",         110789, "风险：zip 包，格式未验证"),
    ("zmays",   "B73-GRAMENE-4.0",   "玉米 Zea mays",                   39498, ""),
    ("zmays",   "B73-NAM-5.0",       "玉米 Zea mays",                   39756, ""),
]


def print_species_table() -> None:
    """打印 SUPPORTED_SPECIES 表，方便查阅 species / version 该怎么填。"""
    print("=" * 92)
    print("支持的物种 / 参考基因组（请求体里 species / version 原样填写）")
    print("=" * 92)
    print(f"{'species':<9}{'version':<22}{'common_name':<34}{'genes':>8}  note")
    print("-" * 92)
    for sp, ver, name, n, note in SUPPORTED_SPECIES:
        flag = "" if n else "  [不可用]"
        print(f"{sp:<9}{ver:<22}{name:<34}{n:>8}{flag}  {note}")
    print()


# --------------------------------------------------------------------------- #
# 3. 一个极简的客户端封装（标准库实现）
# --------------------------------------------------------------------------- #
class PPIClient:
    """PPI API 客户端：封装鉴权、同步打分、异步任务三类调用。"""

    def __init__(self, base_url: str | None = None, api_key: str | None = None,
                 timeout: float = 30.0, ssl_context: ssl.SSLContext | None = None):
        self.base = (base_url or BASE_URL).rstrip("/")
        # key 未显式给出时按端点配对自动选取（两个部署的 key 不通用）
        self.api_key = api_key if api_key is not None else _select_api_key(self.base)
        self.timeout = timeout
        # None = urllib 默认严格校验；https 端点自动补链，PPI_CA_BUNDLE / PPI_INSECURE 可覆盖
        self.ssl_context = ssl_context if ssl_context is not None else _build_ssl_context(self.base)

    # ---- 低层 HTTP ---- #
    def _request(self, method: str, path: str, body: dict | None = None) -> dict:
        url = self.base + path
        data = json.dumps(body).encode("utf-8") if body is not None else None
        req = urllib.request.Request(url, data=data, method=method)
        req.add_header("Authorization", f"Bearer {self.api_key}")
        if data is not None:
            req.add_header("Content-Type", "application/json")
        try:
            with urllib.request.urlopen(
                    req, timeout=self.timeout, context=self.ssl_context) as resp:
                return json.loads(resp.read().decode("utf-8"))
        except urllib.error.HTTPError as e:
            # 服务端错误体也是 JSON，把它解析出来方便定位
            try:
                err = json.loads(e.read().decode("utf-8"))
            except Exception:  # noqa: BLE001
                err = {"error": str(e)}
            raise RuntimeError(f"HTTP {e.code} {method} {path}: {err}") from None

    # ---- 通用接口 ---- #
    def health(self) -> dict:
        """GET /health —— 免鉴权，用于探活。"""
        with urllib.request.urlopen(
                self.base + "/health", timeout=self.timeout,
                context=self.ssl_context) as r:
            return json.loads(r.read().decode("utf-8"))

    def list_species(self) -> dict:
        """GET /species —— 实时拉取支持的 (species, version) 列表与基因数。"""
        return self._request("GET", "/species")

    # ---- 1) 小批次同步打分 ---- #
    def score_sync(self, species: str, version: str, genes_a: list[str],
                   genes_b: list[str] | None = None,
                   mode: str = "all_vs_all") -> dict:
        """POST /ppi/sync —— 直接返回打分结果。

        mode:
          - 'all_vs_all' : genes_a 内部两两组合，产出 C(n,2) 对。
                          【硬性限制】：去重后的蛋白数 > 30 会被服务端拒绝
                          （HTTP 400），此时请改用 score_async。
          - 'cross'      : genes_a × genes_b 的笛卡尔积（跳过同一基因）。
                          需要同时给 genes_b。
        """
        body = {"species": species, "version": version, "mode": mode,
                "genes_a": genes_a}
        if mode == "cross":
            if not genes_b:
                raise ValueError("mode='cross' 必须提供 genes_b")
            body["genes_b"] = genes_b
        return self._request("POST", "/ppi/sync", body)

    # ---- 2) 大批量异步打分 ---- #
    def submit(self, species: str, version: str, genes_a: list[str],
               genes_b: list[str] | None = None,
               mode: str = "all_vs_all") -> dict:
        """POST /ppi/submit —— 提交异步任务，返回 job_id 与轮询地址。"""
        body = {"species": species, "version": version, "mode": mode,
                "genes_a": genes_a}
        if mode == "cross":
            body["genes_b"] = genes_b or []
        return self._request("POST", "/ppi/submit", body)

    def status(self, job_id: str) -> dict:
        """GET /ppi/status/<job_id> —— 查询任务状态 queued/running/done/error。"""
        return self._request("GET", f"/ppi/status/{job_id}")

    def result(self, job_id: str, fmt: str = "json") -> dict | str:
        """GET /ppi/result/<job_id> —— 拉取结果。
        fmt='json'（默认）返回 dict；fmt='tsv' 返回 TSV 字符串
        （表头：gene1 gene2 protein1 protein2 score）。
        """
        path = f"/ppi/result/{job_id}"
        if fmt == "tsv":
            path += "?format=tsv"
        url = self.base + path
        req = urllib.request.Request(url)
        req.add_header("Authorization", f"Bearer {self.api_key}")
        with urllib.request.urlopen(
                req, timeout=self.timeout, context=self.ssl_context) as r:
            raw = r.read().decode("utf-8")
        return json.loads(raw) if fmt == "json" else raw

    def wait(self, job_id: str, poll_interval: float = 2.0,
             max_wait: float = 600.0) -> dict:
        """轮询直到任务结束（done / error），返回最终 status 与结果。"""
        waited = 0.0
        while waited < max_wait:
            st = self.status(job_id)
            print(f"    [{job_id}] status={st.get('status')}  "
                  f"n_pairs={st.get('n_pairs')}  ({waited:.0f}s)")
            if st.get("status") == "done":
                return st
            if st.get("status") == "error":
                raise RuntimeError(f"任务失败：{st.get('error')}")
            time.sleep(poll_interval)
            waited += poll_interval
        raise TimeoutError(f"等待 {job_id} 超时（>{max_wait}s）")


# --------------------------------------------------------------------------- #
# 4. 演示
# --------------------------------------------------------------------------- #
def demo_sync_all_vs_all(c: PPIClient) -> None:
    print("【小批次·同步】all_vs_all：bnapus / Darmor.v4.1，3 个基因两两预测")
    res = c.score_sync(
        species="bnapus", version="Darmor.v4.1",
        mode="all_vs_all",
        genes_a=["BnaA01g00010D", "BnaA01g00020D", "BnaA01g00030D"],
    )
    print(f"  输入 {res['n_input_a']} 基因 -> {res['n_unique_proteins']} 蛋白 -> "
          f"{res['n_pairs']} 对  (device={res['meta']['device']}, "
          f"{res['meta']['elapsed_s']}s)")
    for r in res["results"]:
        print(f"    {r['gene1']}  ×  {r['gene2']}   "
              f"({r['protein1']} / {r['protein2']})  score={r['score']}")
    if res["meta"]["missing_genes"]:
        print(f"  未映射到蛋白的基因（已跳过）：{res['meta']['missing_genes']}")
    print()


def demo_sync_cross(c: PPIClient) -> None:
    print("【小批次·同步】cross：一组基因 × 另一组基因")
    res = c.score_sync(
        species="bnapus", version="Darmor.v4.1",
        mode="cross",
        genes_a=["BnaA01g00010D", "BnaA01g00020D"],
        genes_b=["BnaA01g00030D"],
    )
    print(f"  A({res['n_input_a']}) × B({res['n_input_b']}) -> {res['n_pairs']} 对")
    for r in res["results"]:
        print(f"    {r['gene1']}  ×  {r['gene2']}   score={r['score']}")
    print()


def demo_async(c: PPIClient) -> None:
    print("【大批量·异步】submit -> status -> result")
    # 同步接口在 all_vs_all 下硬性上限是 30 个去重蛋白；超过必须走异步。
    # 这里用 8 个基因演示完整异步流程（即便数量不大也可用异步）。
    genes = [f"BnaA01g000{i}0D" for i in (1, 2, 3, 4, 5, 6, 7, 8)]
    job = c.submit(species="bnapus", version="Darmor.v4.1",
                   mode="all_vs_all", genes_a=genes)
    print(f"  已提交 job_id={job['job_id']}  "
          f"(轮询 {job['status_url']}，取结果 {job['result_url']})")

    final = c.wait(job["job_id"], poll_interval=2.0)
    print(f"  完成：n_pairs={final.get('n_pairs')}")

    res = c.result(job["job_id"], fmt="json")
    print(f"  结果共 {res['n_pairs']} 对，前 5 条：")
    for r in res["results"][:5]:
        print(f"    {r['gene1']}  ×  {r['gene2']}   score={r['score']}")
    if res["meta"]["missing_genes"]:
        print(f"  未映射到蛋白的基因（已跳过）：{res['meta']['missing_genes']}")

    # 也可拉 TSV 直接落盘：c.result(job['job_id'], fmt='tsv')
    tsv = c.result(job["job_id"], fmt="tsv")
    print(f"  TSV 首行：{tsv.splitlines()[0]!r}")
    print()


def main() -> None:
    c = PPIClient()
    print(f"服务地址：{c.base}")
    print(f"鉴权方式：Authorization: Bearer {c.api_key[:8]}…（已从配置读取）")
    print()

    # 探活 + 实时物种列表
    print("health ->", c.health())
    live = c.list_species()["species"]
    print(f"/species 实时返回 {len(live)} 个 (species, version) 组合")
    print()

    # 物种 / 参考基因组速查表
    print_species_table()

    # 三类用法
    demo_sync_all_vs_all(c)
    demo_sync_cross(c)
    demo_async(c)
    print("全部演示完成。")


if __name__ == "__main__":
    main()
