#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Example of calling the PPI inference API from Python.

This file demonstrates three usage patterns:
  1. Small-batch synchronous scoring -> POST /ppi/sync       (results returned directly)
  2. Large-batch asynchronous scoring  -> POST /ppi/submit   (returns a job_id, then poll for results)
  3. Supported species / reference genomes, and how to fill in the species / version parameters

Uses only the Python standard library (urllib + json); no pip install needed.
Run directly:
    python client_example.py
Override the default URL or key:
    PPI_API_URL=https://yanglab.hzau.edu.cn/test_ppi \\
    PPI_API_KEY=ppi_xxxxx \\
    python client_example.py

Endpoint and key resolution (.api_keys pairs each line as "<base_url> <api_key>";
legacy lines with only a key are accepted):
    Default endpoint = $PPI_API_URL > URL of the first paired line in .api_keys > built-in domain endpoint
    (besides the domain deployment there is also an intranet IP direct-connection deployment with
      fuller data (includes taestiv/v1.1); keys are not interchangeable between the two
      deployments; request the specific address from the service provider)
    key = $PPI_API_KEY > key paired with the current endpoint URL > first key in .api_keys

TLS certificate (yanglab.hzau.edu.cn only serves the leaf certificate without intermediates,
and its CA is not in the default trust store, so strict verification fails by default:
CERTIFICATE_VERIFY_FAILED):
    When cnTrusRSAOVSSLCA2.pem / ppi_ca_bundle.pem exist in the same directory, https endpoints
    are chain-completed automatically (still strictly verified); no configuration needed;
    PPI_CA_BUNDLE=/path/to/cntrus-intermediate.pem   # explicit chain-completion file
    PPI_INSECURE=1                                   # disable verification, intranet emergency only
"""

from __future__ import annotations

import json
import os
import ssl
import time
import urllib.error
import urllib.request

# --------------------------------------------------------------------------- #
# 1. Configuration: service URL & API key
# --------------------------------------------------------------------------- #
FALLBACK_BASE_URL = "https://yanglab.hzau.edu.cn/test_ppi"


def _load_credentials() -> list[tuple[str | None, str]]:
    """Parse the local .api_keys file: each line "<base_url> <api_key>" (legacy
    lines with only a key are accepted).

    Returns [(bound base_url or None, key), ...] in file order; returns [] when the
    file does not exist. The two deployments do not share keys; the pairing here
    selects the right key automatically.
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
    """$PPI_API_URL > URL of the first paired line in .api_keys > built-in domain endpoint."""
    env = (os.environ.get("PPI_API_URL") or "").strip().rstrip("/")
    if env:
        return env
    for url, _key in _CREDENTIALS:
        if url:
            return url
    return FALLBACK_BASE_URL


BASE_URL = _default_base_url()


# Intermediate certificate for automatic chain completion in the same directory
# (yanglab.hzau.edu.cn only serves the leaf certificate)
_AUTO_CA_FILENAMES = ("cnTrusRSAOVSSLCA2.pem", "ppi_ca_bundle.pem")


def _build_ssl_context(base_url: str = BASE_URL) -> ssl.SSLContext | None:
    """Build the HTTPS verification context; returning None means falling back to
    urllib's default behavior.

    Background: yanglab.hzau.edu.cn sends only the leaf certificate without the
    intermediate ``cnTrus RSA OV SSL CA 2``, and that CA is not in the system/
    certifi trust store, so strict verification fails outright (CERTIFICATE_VERIFY_FAILED:
    unable to get local issuer certificate). The intermediate cross-signs to the publicly
    trusted Sectigo Public Server Authentication Root R46, so adding this one intermediate
    certificate is enough to chain to a trusted root.

    Chain-completion sources (priority high to low; all **keep strict verification**):
      PPI_CA_BUNDLE  PEM path. Loads extra certificates/CAs from it; may also point to a
                     self-signed CA or a merged bundle.
      Same-directory auto-completion  For https endpoints, automatically appends
                     cnTrusRSAOVSSLCA2.pem / ppi_ca_bundle.pem when present in this
                     directory (no configuration needed).

    Environment variables:
      PPI_INSECURE   When =1, disables certificate and hostname verification.
                     Explicit opt-in for trusted intranet environments only.
    """
    ca_bundle = (os.environ.get("PPI_CA_BUNDLE") or "").strip()
    insecure = (os.environ.get("PPI_INSECURE") or "").strip() == "1"
    if not ca_bundle and not insecure and not base_url.startswith("https://"):
        return None
    ctx = ssl.create_default_context()
    if ca_bundle:
        if not os.path.isfile(ca_bundle):
            raise RuntimeError(f"PPI_CA_BUNDLE file does not exist: {ca_bundle}")
        # Note: create_default_context(cafile=...) **replaces** the default trust store; adding
        # only the intermediate certificate would fail for lack of a root. Keep the system/
        # certifi default CAs and **append** the certificates from the bundle, forming a true
        # chain completion.
        ctx.load_verify_locations(cafile=ca_bundle)
    elif not insecure:
        # https endpoints auto chain-completion: append the intermediate certificate PEM from this directory
        here = os.path.dirname(os.path.abspath(__file__))
        for name in _AUTO_CA_FILENAMES:
            candidate = os.path.join(here, name)
            if os.path.isfile(candidate):
                ctx.load_verify_locations(cafile=candidate)
                break
    if insecure:
        # Explicit opt-in: use only in emergency scenarios where PPI_CA_BUNDLE is not in effect
        ctx.check_hostname = False
        ctx.verify_mode = ssl.CERT_NONE
    return ctx


def _select_api_key(base_url: str) -> str:
    """Select the key by endpoint: $PPI_API_KEY > key paired with base_url > first key in .api_keys.

    The two deployments do not share keys (IP direct connection and domain issue keys
    separately); pairing info lives in each "<base_url> <api_key>" line of .api_keys;
    legacy lines (key only) are not bound to any endpoint.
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
        "No API key found: set the PPI_API_KEY environment variable, or put a key "
        "in 1_Gene_PPI/.api_keys (one '<base_url> <key>' pair per line, or a bare key)."
    )


API_KEY = _select_api_key(BASE_URL)


# --------------------------------------------------------------------------- #
# 2. Supported species and reference genomes
# --------------------------------------------------------------------------- #
# The table below comes from the /species endpoint (captured 2026-07). The species /
# version fields must be passed [verbatim] in the request body; common_name is only for
# reference, genes_mapped is the number of genes with an established mapping, and note
# flags known risks / caveats.
# Always defer to the live /species response (gene counts and availability change with
# annotation updates).
SUPPORTED_SPECIES = [
    # species,     version,              common_name,           genes_mapped, note
    ("bnapus",  "Darmor.v4.1",       "rapeseed Brassica napus",        101040, "mRNA-only; gene_id=mRNA.ID, protein_id=Alias"),
    ("bnapus",  "Darmor.v10",        "rapeseed Brassica napus",        108190, "mRNA-only; gene_id=protein_id=mRNA.ID"),
    ("bnapus",  "ZS11.v0",           "rapeseed Brassica napus",        100919, "risky: gff uses scaffold ids, fasta uses chr ids, low coverage"),
    ("cannum",  "Zunla-1_v2.0",      "pepper Capsicum annuum",          35336, ""),
    ("cannum",  "Chiltepin_v2.0",    "pepper Capsicum annuum",          34476, ""),
    ("cannum",  "Pepper_v1.55",      "pepper Capsicum annuum",          30242, "fasta header == gene_id (e.g. CA01g00010)"),
    ("cannum",  "Zunla-1_v3.0",      "pepper Capsicum annuum",          39068, ""),
    ("ghir",    "TM1_CRI",           "upland cotton Gossypium hirsutum", 73624, ""),
    ("ghir",    "TM1_HAU",           "upland cotton Gossypium hirsutum", 70199, ""),
    ("ghir",    "TM1_NBI",           "upland cotton Gossypium hirsutum", 70478, ""),
    ("ghir",    "TM1_WHU",           "upland cotton Gossypium hirsutum", 74350, ""),
    ("ghir",    "TM1_ZJU",           "upland cotton Gossypium hirsutum", 72761, ""),
    ("ghir",    "TM1_UTX",           "upland cotton Gossypium hirsutum",     0, "unusable: incompatible gff/fasta id systems, coverage ~= 0"),
    ("gmax",    "Williams82.a1.v1",  "soybean Glycine max",             54175, ""),
    ("gmax",    "Williams82.a2.v1",  "soybean Glycine max",             56044, ""),
    ("gmax",    "Williams82.a4.v1",  "soybean Glycine max",             52872, ""),
    ("osativa", "osa1_r7",           "rice Oryza sativa",               39049, ""),
    ("slyc",    "SL2.5",             "tomato Solanum lycopersicum",     34725, ""),
    ("slyc",    "SL3.0",             "tomato Solanum lycopersicum",     35768, ""),
    ("slyc",    "SL4.0",             "tomato Solanum lycopersicum",     34075, ""),
    ("slyc",    "SL5.0",             "tomato Solanum lycopersicum",     36648, ""),
    ("stuber",  "DM_v6.1",           "potato Solanum tuberosum",        32917, ""),
    ("stuber",  "PGSC_DM_v3.4",      "potato Solanum tuberosum",        39028, "gff uses DMT (transcript) ids, fasta maps DMT->DMP"),
    ("taestiv", "iwgsc_refseqv2.1",  "wheat Triticum aestivum",        102338, ""),
    ("taestiv", "iwgsc_refseqv1.0",  "wheat Triticum aestivum",        110789, "risky: zip archive, format unverified"),
    ("zmays",   "B73-GRAMENE-4.0",   "maize Zea mays",                  39498, ""),
    ("zmays",   "B73-NAM-5.0",       "maize Zea mays",                  39756, ""),
]


def print_species_table() -> None:
    """Print the SUPPORTED_SPECIES table as a quick reference for filling in species / version."""
    print("=" * 92)
    print("Supported species / reference genomes (pass species / version verbatim in the request body)")
    print("=" * 92)
    print(f"{'species':<9}{'version':<22}{'common_name':<34}{'genes':>8}  note")
    print("-" * 92)
    for sp, ver, name, n, note in SUPPORTED_SPECIES:
        flag = "" if n else "  [unavailable]"
        print(f"{sp:<9}{ver:<22}{name:<34}{n:>8}{flag}  {note}")
    print()


# --------------------------------------------------------------------------- #
# 3. A minimal client wrapper (standard-library implementation)
# --------------------------------------------------------------------------- #
class PPIClient:
    """PPI API client: wraps authentication, synchronous scoring, and async jobs."""

    def __init__(self, base_url: str | None = None, api_key: str | None = None,
                 timeout: float = 30.0, ssl_context: ssl.SSLContext | None = None):
        self.base = (base_url or BASE_URL).rstrip("/")
        # When no key is given, select it automatically by endpoint pairing (the two
        # deployments do not share keys)
        self.api_key = api_key if api_key is not None else _select_api_key(self.base)
        self.timeout = timeout
        # None = urllib default strict verification; https endpoints auto chain-completion,
        # overridden by PPI_CA_BUNDLE / PPI_INSECURE
        self.ssl_context = ssl_context if ssl_context is not None else _build_ssl_context(self.base)

    # ---- low-level HTTP ---- #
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
            # The server error body is also JSON; parse it out for easier diagnosis
            try:
                err = json.loads(e.read().decode("utf-8"))
            except Exception:  # noqa: BLE001
                err = {"error": str(e)}
            raise RuntimeError(f"HTTP {e.code} {method} {path}: {err}") from None

    # ---- common endpoints ---- #
    def health(self) -> dict:
        """GET /health -- no auth required, for liveness probing."""
        with urllib.request.urlopen(
                self.base + "/health", timeout=self.timeout,
                context=self.ssl_context) as r:
            return json.loads(r.read().decode("utf-8"))

    def list_species(self) -> dict:
        """GET /species -- fetch the live list of supported (species, version) combos and gene counts."""
        return self._request("GET", "/species")

    # ---- 1) small-batch synchronous scoring ---- #
    def score_sync(self, species: str, version: str, genes_a: list[str],
                   genes_b: list[str] | None = None,
                   mode: str = "all_vs_all") -> dict:
        """POST /ppi/sync -- returns scoring results directly.

        mode:
          - 'all_vs_all' : all pairwise combinations within genes_a, producing C(n,2) pairs.
                          [Hard limit]: more than 30 unique proteins after dedup is rejected
                          by the server (HTTP 400); use score_async instead.
          - 'cross'      : Cartesian product of genes_a x genes_b (same gene skipped).
                          genes_b is required.
        """
        body = {"species": species, "version": version, "mode": mode,
                "genes_a": genes_a}
        if mode == "cross":
            if not genes_b:
                raise ValueError("mode='cross' requires genes_b")
            body["genes_b"] = genes_b
        return self._request("POST", "/ppi/sync", body)

    # ---- 2) large-batch asynchronous scoring ---- #
    def submit(self, species: str, version: str, genes_a: list[str],
               genes_b: list[str] | None = None,
               mode: str = "all_vs_all") -> dict:
        """POST /ppi/submit -- submit an async job; returns a job_id and polling URL."""
        body = {"species": species, "version": version, "mode": mode,
                "genes_a": genes_a}
        if mode == "cross":
            body["genes_b"] = genes_b or []
        return self._request("POST", "/ppi/submit", body)

    def status(self, job_id: str) -> dict:
        """GET /ppi/status/<job_id> -- query job status queued/running/done/error."""
        return self._request("GET", f"/ppi/status/{job_id}")

    def result(self, job_id: str, fmt: str = "json") -> dict | str:
        """GET /ppi/result/<job_id> -- fetch results.
        fmt='json' (default) returns a dict; fmt='tsv' returns a TSV string
        (header: gene1 gene2 protein1 protein2 score).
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
        """Poll until the job finishes (done / error); returns the final status and result."""
        waited = 0.0
        while waited < max_wait:
            st = self.status(job_id)
            print(f"    [{job_id}] status={st.get('status')}  "
                  f"n_pairs={st.get('n_pairs')}  ({waited:.0f}s)")
            if st.get("status") == "done":
                return st
            if st.get("status") == "error":
                raise RuntimeError(f"Job failed: {st.get('error')}")
            time.sleep(poll_interval)
            waited += poll_interval
        raise TimeoutError(f"Timed out waiting for {job_id} (>{max_wait}s)")


# --------------------------------------------------------------------------- #
# 4. Demos
# --------------------------------------------------------------------------- #
def demo_sync_all_vs_all(c: PPIClient) -> None:
    print("[small batch, sync] all_vs_all: bnapus / Darmor.v4.1, 3 genes pairwise")
    res = c.score_sync(
        species="bnapus", version="Darmor.v4.1",
        mode="all_vs_all",
        genes_a=["BnaA01g00010D", "BnaA01g00020D", "BnaA01g00030D"],
    )
    print(f"  input {res['n_input_a']} genes -> {res['n_unique_proteins']} proteins -> "
          f"{res['n_pairs']} pairs  (device={res['meta']['device']}, "
          f"{res['meta']['elapsed_s']}s)")
    for r in res["results"]:
        print(f"    {r['gene1']}  ×  {r['gene2']}   "
              f"({r['protein1']} / {r['protein2']})  score={r['score']}")
    if res["meta"]["missing_genes"]:
        print(f"  genes not mapped to proteins (skipped): {res['meta']['missing_genes']}")
    print()


def demo_sync_cross(c: PPIClient) -> None:
    print("[small batch, sync] cross: one gene set x another gene set")
    res = c.score_sync(
        species="bnapus", version="Darmor.v4.1",
        mode="cross",
        genes_a=["BnaA01g00010D", "BnaA01g00020D"],
        genes_b=["BnaA01g00030D"],
    )
    print(f"  A({res['n_input_a']}) x B({res['n_input_b']}) -> {res['n_pairs']} pairs")
    for r in res["results"]:
        print(f"    {r['gene1']}  ×  {r['gene2']}   score={r['score']}")
    print()


def demo_async(c: PPIClient) -> None:
    print("[large batch, async] submit -> status -> result")
    # The sync interface has a hard cap of 30 unique proteins in all_vs_all mode;
    # anything larger must go through the async path.
    # Here 8 genes demonstrate the full async flow (async is fine even for small counts).
    genes = [f"BnaA01g000{i}0D" for i in (1, 2, 3, 4, 5, 6, 7, 8)]
    job = c.submit(species="bnapus", version="Darmor.v4.1",
                   mode="all_vs_all", genes_a=genes)
    print(f"  submitted job_id={job['job_id']}  "
          f"(poll {job['status_url']}, fetch results {job['result_url']})")

    final = c.wait(job["job_id"], poll_interval=2.0)
    print(f"  done: n_pairs={final.get('n_pairs')}")

    res = c.result(job["job_id"], fmt="json")
    print(f"  {res['n_pairs']} pairs in total, first 5:")
    for r in res["results"][:5]:
        print(f"    {r['gene1']}  ×  {r['gene2']}   score={r['score']}")
    if res["meta"]["missing_genes"]:
        print(f"  genes not mapped to proteins (skipped): {res['meta']['missing_genes']}")

    # Can also fetch TSV straight to disk: c.result(job['job_id'], fmt='tsv')
    tsv = c.result(job["job_id"], fmt="tsv")
    print(f"  TSV first line: {tsv.splitlines()[0]!r}")
    print()


def main() -> None:
    c = PPIClient()
    print(f"Service URL: {c.base}")
    print(f"Auth: Authorization: Bearer {c.api_key[:8]}… (read from configuration)")
    print()

    # Liveness probe + live species list
    print("health ->", c.health())
    live = c.list_species()["species"]
    print(f"/species live response: {len(live)} (species, version) combos")
    print()

    # Species / reference genome quick-reference table
    print_species_table()

    # Three usage patterns
    demo_sync_all_vs_all(c)
    demo_sync_cross(c)
    demo_async(c)
    print("All demos complete.")


if __name__ == "__main__":
    main()
