#!/usr/bin/env python3
"""Run plant PPI prediction for all mapped genes in one or all analysis Themes.

Examples:
  # Preview all Theme requests without calling the API.
  python main/agents/Gene_PPI_net/run_theme_ppi.py \
    --output-base res-out/N_vs_CK_filtered_genes --all-themes \
    --species bnapus --version ZS11.v0 --dry-run

  # Predict every mapped gene pair within every Theme, sequentially.
  python main/agents/Gene_PPI_net/run_theme_ppi.py \
    --output-base res-out/N_vs_CK_filtered_genes --all-themes \
    --species bnapus --version ZS11.v0

  # Predict one Theme only.
  python main/agents/Gene_PPI_net/run_theme_ppi.py \
    --output-base res-out/N_vs_CK_filtered_genes --theme-id 21 \
    --species bnapus --version ZS11.v0

The API currently enforces a 30-protein limit even for submitted async jobs.
This script therefore predicts every pair by splitting each Theme into blocks of
at most 30 genes: it calls all_vs_all within a block and cross between every two
blocks. This covers all within-Theme pairs without omitting cross-block edges.
In --all-themes mode, all Theme edge results are combined into one JSON and one
TSV. An edge occurring in multiple Themes is intentionally kept once per Theme
because its downstream network interpretation is Theme-specific.
"""

from __future__ import annotations

import argparse
import importlib.util
import hashlib
import json
import os
import sys
import time
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

SCRIPT_DIR = Path(__file__).resolve().parent
DEFAULT_BASE_URL = "https://yanglab.hzau.edu.cn/test_ppi"
KEYS_FILE = SCRIPT_DIR / ".api_keys"


def _paired_entries() -> list[tuple[str, str]]:
    """Parse '<base_url> <key>' paired lines from .api_keys (legacy lines with only a key are skipped)."""
    entries: list[tuple[str, str]] = []
    try:
        lines = KEYS_FILE.read_text(encoding="utf-8").splitlines()
    except OSError:
        return entries
    for line in lines:
        parts = line.strip().split()
        if len(parts) >= 2 and parts[0].startswith(("http://", "https://")):
            entries.append((parts[0].rstrip("/"), parts[1]))
    return entries


def _default_api_url() -> str:
    """$PPI_API_URL > URL of the first paired line in .api_keys > built-in domain endpoint.

    Same resolution rules as client_example.py's BASE_URL (two independent implementations;
    change one and update the other).
    """
    env = (os.environ.get("PPI_API_URL") or "").strip().rstrip("/")
    if env:
        return env
    for url, _key in _paired_entries():
        return url
    return DEFAULT_BASE_URL


def precheck_species_version(module: Any, args: argparse.Namespace) -> None:
    """Verify the endpoint supports (species, version) before requesting; when unsupported,
    list available versions and probe other deployments.

    Server-side data changes over time (e.g. taestiv/iwgsc_refseqv1.1 was once retired from
    the domain deployment and only exists on the IP direct-connection deployment), so this
    precheck compresses the long failure loop of "per-theme x retry backoff" into one clear
    error with actionable hints. If /species itself is unreachable, do not block (leave it to
    the normal retry flow).
    """
    probe = module.PPIClient(base_url=args.api_url, timeout=min(args.timeout, 30.0))
    try:
        listing = probe.list_species()
    except Exception as exc:  # noqa: BLE001
        print(f"[precheck] /species unreachable ({exc}); skipping precheck, entering normal retry flow", file=sys.stderr)
        return
    combos = {(s.get("species"), s.get("version")) for s in listing.get("species", [])}
    if (args.species, args.version) in combos:
        return
    available = sorted(v for sp, v in combos if sp == args.species)
    print(
        f"[precheck] current endpoint {probe.base} does not support {args.species}/{args.version}; "
        f"versions available for this species on this endpoint: {available or '(none)'}",
        file=sys.stderr,
    )
    for url, key in _paired_entries():
        if url.rstrip("/") == probe.base:
            continue
        try:
            other = module.PPIClient(base_url=url, api_key=key, timeout=15.0)
            hit = any(
                s.get("species") == args.species and s.get("version") == args.version
                for s in other.list_species().get("species", [])
            )
        except Exception:  # noqa: BLE001
            continue
        if hit:
            print(
                f"[precheck] hint: {args.species}/{args.version} is available on {url}; "
                f"set PPI_API_URL={url} or --api-url {url} and rerun",
                file=sys.stderr,
            )
    sys.exit(2)


def load_client_module() -> Any:
    """Load the existing client despite the ppi-api directory hyphen."""
    client_path = SCRIPT_DIR / "client_example.py"
    spec = importlib.util.spec_from_file_location("plant_ppi_client", client_path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Cannot load PPI client: {client_path}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def load_themes(mapping_path: Path) -> list[dict[str, Any]]:
    with mapping_path.open(encoding="utf-8") as handle:
        data = json.load(handle)
    themes = data.get("Theme_mapping", {}).get("theme_mappings", [])
    if not themes:
        raise ValueError(f"No Theme mappings found in: {mapping_path}")
    return themes


def unique_gene_ids(theme: dict[str, Any]) -> list[str]:
    """Preserve mapping order while removing empty or duplicated IDs."""
    genes: list[str] = []
    seen: set[str] = set()
    for row in theme.get("genes", []):
        gene_id = str(row.get("Gene ID", "")).strip()
        if gene_id and gene_id not in seen:
            genes.append(gene_id)
            seen.add(gene_id)
    return genes


def write_json(path: Path, value: Any) -> None:
    path.write_text(json.dumps(value, ensure_ascii=False, indent=2), encoding="utf-8")


def write_tsv(path: Path, rows: list[dict[str, Any]], fields: list[str]) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        handle.write("\t".join(fields) + "\n")
        for row in rows:
            handle.write("\t".join(str(row.get(field, "")) for field in fields) + "\n")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Predict all-vs-all PPI edges for mapped genes in one or all Themes."
    )
    parser.add_argument(
        "--output-base",
        required=True,
        help="Analysis output directory containing evidence_agent/theme_mappings_result.json.",
    )
    selection = parser.add_mutually_exclusive_group(required=True)
    selection.add_argument("--theme-id", help="Predict one Theme ID from theme_mappings_result.json.")
    selection.add_argument("--all-themes", action="store_true", help="Predict all mapped gene pairs within every Theme.")
    parser.add_argument("--species", required=True, help="PPI API species, e.g. bnapus.")
    parser.add_argument("--version", required=True, help="PPI API reference version, e.g. ZS11.v0.")
    # Same BASE_URL resolution as client_example.py: $PPI_API_URL > first paired line in .api_keys > built-in endpoint
    default_api_url = _default_api_url()
    parser.add_argument("--api-url", default=default_api_url,
                        help=f"PPI API base URL (default: $PPI_API_URL or {DEFAULT_BASE_URL}).")
    parser.add_argument("--timeout", type=float, default=180.0, help="HTTP timeout in seconds (default: 180).")
    parser.add_argument("--poll-interval", type=float, default=3.0, help="Async job polling interval in seconds (default: 3).")
    parser.add_argument("--max-wait", type=float, default=7200.0, help="Maximum async wait time per Theme in seconds (default: 7200).")
    parser.add_argument("--retries", type=int, default=3, help="Retries after the first failed request (default: 3).")
    parser.add_argument("--retry-delay", type=float, default=5.0, help="Initial retry delay in seconds; delays double after each failure (default: 5).")
    parser.add_argument("--no-resume", action="store_true", help="Ignore completed batch requests from an existing compatible checkpoint.")
    parser.add_argument(
        "--large-request-mode",
        choices=("async", "batched"),
        default="async",
        help="For Themes larger than 30 genes: one server-side async job or the legacy 30-gene client batches (default: async).",
    )
    parser.add_argument(
        "--block-size",
        type=int,
        default=30,
        help="Maximum genes per legacy batched request; only used with --large-request-mode batched (default: 30).",
    )
    parser.add_argument("--top-n", type=int, default=0, help="Only use the first N mapped genes in each selected Theme; 0 means all genes.")
    parser.add_argument("--dry-run", action="store_true", help="Print selected requests but do not call the API.")
    return parser.parse_args()


def request_metadata(theme: dict[str, Any], genes: list[str], mapping_path: Path, args: argparse.Namespace) -> dict[str, Any]:
    return {
        "theme_id": str(theme.get("theme_id")),
        "theme_name": theme.get("theme_name", ""),
        "mapping_file": str(mapping_path),
        "n_theme_mapped_genes": len(theme.get("genes", [])),
        "n_submitted_unique_genes": len(genes),
        "n_requested_pairs": len(genes) * (len(genes) - 1) // 2,
        "block_size": args.block_size,
        "species": args.species,
        "version": args.version,
        "mode": "all_vs_all",
        "api_url": args.api_url.rstrip("/"),
        "submitted_at_utc": datetime.now(timezone.utc).isoformat(),
    }


def split_blocks(genes: list[str], block_size: int) -> list[list[str]]:
    return [genes[index:index + block_size] for index in range(0, len(genes), block_size)]


def checkpoint_signature(metadata: dict[str, Any], genes: list[str]) -> str:
    """Only resume results created from the same Theme genes and PPI request settings."""
    payload = {
        "theme_id": metadata["theme_id"],
        "genes": genes,
        "species": metadata["species"],
        "version": metadata["version"],
        "api_url": metadata["api_url"],
        "block_size": metadata["block_size"],
    }
    return hashlib.sha256(json.dumps(payload, sort_keys=True).encode("utf-8")).hexdigest()


def load_checkpoint(path: Path, signature: str) -> dict[str, Any]:
    if not path.exists():
        return {"signature": signature, "completed": {}}
    try:
        checkpoint = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
        return {"signature": signature, "completed": {}}
    if checkpoint.get("signature") != signature:
        return {"signature": signature, "completed": {}}
    return checkpoint


def run_theme_batched(
    client: Any,
    theme: dict[str, Any],
    genes: list[str],
    metadata: dict[str, Any],
    result_dir: Path,
    args: argparse.Namespace,
) -> tuple[dict[str, Any], list[dict[str, Any]]]:
    """Predict all Theme pairs through <=30-gene all_vs_all and cross batches."""
    result_dir.mkdir(parents=True, exist_ok=True)
    write_json(result_dir / "request_metadata.json", metadata)
    blocks = split_blocks(genes, args.block_size)
    total_requests = len(blocks) * (len(blocks) + 1) // 2
    checkpoint_path = result_dir / "batch_checkpoint.json"
    signature = checkpoint_signature(metadata, genes)
    checkpoint = {"signature": signature, "completed": {}} if args.no_resume else load_checkpoint(checkpoint_path, signature)
    completed: dict[str, Any] = checkpoint.setdefault("completed", {})
    raw_responses: list[dict[str, Any]] = []
    raw_rows: list[dict[str, Any]] = []
    missing_genes: set[str] = set()
    request_errors: list[dict[str, Any]] = []
    request_number = 0
    resumed_requests = 0

    for left_index, left_block in enumerate(blocks):
        for right_index in range(left_index, len(blocks)):
            right_block = blocks[right_index]
            request_number += 1
            request_key = f"{left_index}:{right_index}"
            mode = "all_vs_all" if left_index == right_index else "cross"
            cached = completed.get(request_key)
            if cached:
                raw_responses.append(cached)
                raw_rows.extend(cached["response"].get("results", []))
                missing_genes.update(cached["response"].get("meta", {}).get("missing_genes", []))
                resumed_requests += 1
                print(f"    request {request_number}/{total_requests}: resumed ({cached['response'].get('n_pairs', 0)} pairs)")
                continue

            response = None
            last_error: Exception | None = None
            for attempt in range(args.retries + 1):
                try:
                    if mode == "all_vs_all":
                        response = client.score_sync(args.species, args.version, left_block, mode=mode)
                    else:
                        response = client.score_sync(
                            args.species, args.version, left_block, genes_b=right_block, mode=mode
                        )
                    break
                except Exception as exc:
                    last_error = exc
                    if attempt >= args.retries:
                        break
                    delay = args.retry_delay * (2 ** attempt)
                    print(f"    request {request_number}/{total_requests} failed (attempt {attempt + 1}/{args.retries + 1}): {exc}; retrying in {delay:g}s ...", file=sys.stderr)
                    time.sleep(delay)

            if response is None:
                error = {
                    "request_number": request_number,
                    "left_block": left_index,
                    "right_block": right_index,
                    "mode": mode,
                    "attempts": args.retries + 1,
                    "error_type": type(last_error).__name__ if last_error else "UnknownError",
                    "error": str(last_error),
                }
                request_errors.append(error)
                print(f"    request {request_number}/{total_requests} failed after {args.retries + 1} attempts: {last_error}", file=sys.stderr)
                continue

            record = {
                "request_number": request_number,
                "left_block": left_index,
                "right_block": right_index,
                "mode": mode,
                "response": response,
            }
            completed[request_key] = record
            # Persist every success so reruns only fill failed or unfinished blocks.
            write_json(checkpoint_path, checkpoint)
            raw_responses.append(record)
            raw_rows.extend(response.get("results", []))
            missing_genes.update(response.get("meta", {}).get("missing_genes", []))
            print(f"    request {request_number}/{total_requests}: {response.get('n_pairs', 0)} pairs")

    labelled_rows = [
        {
            "theme_id": metadata["theme_id"],
            "theme_name": metadata["theme_name"],
            "gene1": row.get("gene1", ""),
            "gene2": row.get("gene2", ""),
            "protein1": row.get("protein1", ""),
            "protein2": row.get("protein2", ""),
            "score": row.get("score", ""),
        }
        for row in raw_rows
    ]
    summary = {
        **metadata,
        "status": "partial_success" if request_errors else "success",
        "method": "sync_batched",
        "n_blocks": len(blocks),
        "n_api_requests": total_requests,
        "n_resumed_requests": resumed_requests,
        "n_failed_requests": len(request_errors),
        "n_returned_pairs": len(raw_rows),
        "missing_genes": sorted(missing_genes),
        "n_missing_genes": len(missing_genes),
        "result_file": "ppi_batched_responses.json",
        "checkpoint_file": "batch_checkpoint.json",
        "edge_table": "ppi_edges.tsv",
    }
    write_json(result_dir / "ppi_batched_responses.json", {"responses": raw_responses, "errors": request_errors})
    write_json(result_dir / "summary.json", summary)
    write_tsv(result_dir / "ppi_edges.tsv", labelled_rows, ["theme_id", "theme_name", "gene1", "gene2", "protein1", "protein2", "score"])
    print(f"  Theme {metadata['theme_id']} complete: {summary['n_returned_pairs']} pairs, {summary['n_failed_requests']} failed requests, {summary['n_missing_genes']} missing genes.")
    return summary, labelled_rows


def run_theme_async(
    client: Any,
    theme: dict[str, Any],
    genes: list[str],
    metadata: dict[str, Any],
    result_dir: Path,
    args: argparse.Namespace,
) -> tuple[dict[str, Any], list[dict[str, Any]]]:
    """Submit one full Theme as a single server-side asynchronous PPI job."""
    result_dir.mkdir(parents=True, exist_ok=True)
    write_json(result_dir / "request_metadata.json", metadata)
    try:
        print(f"  Theme {metadata['theme_id']}: submitting one async job for {len(genes)} genes ...")
        job = client.submit(args.species, args.version, genes, mode="all_vs_all")
        write_json(result_dir / "job.json", job)
        print(f"    job_id={job['job_id']}; polling ...")
        client.wait(job["job_id"], poll_interval=args.poll_interval, max_wait=args.max_wait)
        response = client.result(job["job_id"], fmt="json")
    except Exception as exc:
        summary = {
            **metadata,
            "status": "failed",
            "method": "async",
            "error_type": type(exc).__name__,
            "error": str(exc),
        }
        write_json(result_dir / "error.json", summary)
        print(f"  Theme {metadata['theme_id']} failed: {type(exc).__name__}: {exc}", file=sys.stderr)
        return summary, []

    api_meta = response.get("meta", {})
    raw_rows = response.get("results", [])
    labelled_rows = [
        {
            "theme_id": metadata["theme_id"],
            "theme_name": metadata["theme_name"],
            "gene1": row.get("gene1", ""),
            "gene2": row.get("gene2", ""),
            "protein1": row.get("protein1", ""),
            "protein2": row.get("protein2", ""),
            "score": row.get("score", ""),
        }
        for row in raw_rows
    ]
    summary = {
        **metadata,
        "status": "success",
        "method": "async",
        "job_id": job["job_id"],
        "n_returned_pairs": response.get("n_pairs", len(raw_rows)),
        "n_unique_proteins": response.get("n_unique_proteins"),
        "missing_genes": api_meta.get("missing_genes", []),
        "n_missing_genes": len(api_meta.get("missing_genes", [])),
        "api_meta": api_meta,
        "result_file": "ppi_response.json",
        "edge_table": "ppi_edges.tsv",
    }
    write_json(result_dir / "ppi_response.json", response)
    write_json(result_dir / "summary.json", summary)
    write_tsv(result_dir / "ppi_edges.tsv", labelled_rows, ["theme_id", "theme_name", "gene1", "gene2", "protein1", "protein2", "score"])
    print(f"  Theme {metadata['theme_id']} complete: {summary['n_returned_pairs']} pairs, {summary['n_missing_genes']} missing genes.")
    return summary, labelled_rows


def run_theme(
    client: Any,
    theme: dict[str, Any],
    genes: list[str],
    metadata: dict[str, Any],
    result_dir: Path,
    args: argparse.Namespace,
) -> tuple[dict[str, Any], list[dict[str, Any]]]:
    if len(genes) > args.block_size and args.large_request_mode == "async":
        return run_theme_async(client, theme, genes, metadata, result_dir, args)
    return run_theme_batched(client, theme, genes, metadata, result_dir, args)


def main() -> int:
    args = parse_args()
    if args.top_n and args.top_n < 2:
        raise ValueError("--top-n must be at least 2, or use 0 for all genes.")
    if not 2 <= args.block_size <= 30:
        raise ValueError("--block-size must be between 2 and 30 because the API limit is 30 proteins.")
    if args.retries < 0:
        raise ValueError("--retries must be zero or greater.")
    if args.retry_delay <= 0:
        raise ValueError("--retry-delay must be greater than zero.")

    output_base = Path(args.output_base).resolve()
    mapping_path = output_base / "evidence_agent" / "theme_mappings_result.json"
    if not mapping_path.exists():
        raise FileNotFoundError(f"Theme mapping file not found: {mapping_path}")

    all_themes = load_themes(mapping_path)
    if args.all_themes:
        selected_themes = all_themes
        aggregate_dir = output_base / "evidence_agent" / "ppi_api" / "all_themes"
    else:
        selected_themes = [theme for theme in all_themes if str(theme.get("theme_id")) == str(args.theme_id)]
        if not selected_themes:
            available = ", ".join(str(item.get("theme_id")) for item in all_themes)
            raise ValueError(f"Theme {args.theme_id!r} was not found. Available theme IDs: {available}")
        aggregate_dir = output_base / "evidence_agent" / "ppi_api" / f"theme_{args.theme_id}"

    prepared: list[tuple[dict[str, Any], list[str], dict[str, Any]]] = []
    for theme in selected_themes:
        genes = unique_gene_ids(theme)
        if args.top_n:
            genes = genes[:args.top_n]
        if len(genes) < 2:
            print(f"Skipping Theme {theme.get('theme_id')}: fewer than two usable mapped genes.", file=sys.stderr)
            continue
        prepared.append((theme, genes, request_metadata(theme, genes, mapping_path, args)))

    if not prepared:
        raise ValueError("No selected Themes have at least two usable mapped genes.")

    total_pairs = sum(item[2]["n_requested_pairs"] for item in prepared)
    print(f"Selected Themes: {len(prepared)}; requested within-Theme pairs: {total_pairs:,}")
    if args.large_request_mode == "async":
        print("API plan: one async server-side job for each Theme larger than 30 genes.")
        for _, genes, metadata in prepared:
            method = "async job" if len(genes) > args.block_size else "sync request"
            print(f"  Theme {metadata['theme_id']}: {len(genes)} genes -> {metadata['n_requested_pairs']:,} pairs, {method}")
    else:
        total_requests = sum(
            len(split_blocks(genes, args.block_size)) * (len(split_blocks(genes, args.block_size)) + 1) // 2
            for _, genes, _ in prepared
        )
        print(f"API plan: {total_requests:,} synchronous batch requests (block size {args.block_size}).")
        for _, genes, metadata in prepared:
            blocks = len(split_blocks(genes, args.block_size))
            requests = blocks * (blocks + 1) // 2
            print(f"  Theme {metadata['theme_id']}: {len(genes)} genes -> {metadata['n_requested_pairs']:,} pairs, {blocks} blocks, {requests} requests")

    if args.dry_run:
        print("Dry run complete: no API request was made.")
        return 0

    aggregate_dir.mkdir(parents=True, exist_ok=True)
    module = load_client_module()
    client = module.PPIClient(base_url=args.api_url, timeout=args.timeout)
    precheck_species_version(module, args)
    summaries: list[dict[str, Any]] = []
    aggregate_rows: list[dict[str, Any]] = []

    # Sequential submission deliberately protects the shared GPU service.
    # (concurrent version in run_theme_ppi-concurrent.bak; serial kept as the default)
    for index, (theme, genes, metadata) in enumerate(prepared, start=1):
        print(f"[{index}/{len(prepared)}] {metadata['theme_name']}")
        theme_dir = output_base / "evidence_agent" / "ppi_api" / f"theme_{metadata['theme_id']}"
        summary, rows = run_theme(client, theme, genes, metadata, theme_dir, args)
        summaries.append(summary)
        aggregate_rows.extend(rows)

    failed = [summary for summary in summaries if summary["status"] != "success"]
    aggregate_summary = {
        "schema_version": "theme-ppi-aggregate-v1",
        "status": "partial_success" if failed else "success",
        "selection": "all_themes" if args.all_themes else "single_theme",
        "n_selected_themes": len(prepared),
        "n_successful_themes": len(summaries) - len(failed),
        "n_failed_themes": len(failed),
        "n_requested_pairs": total_pairs,
        "n_returned_theme_edges": len(aggregate_rows),
        "species": args.species,
        "version": args.version,
        "created_at_utc": datetime.now(timezone.utc).isoformat(),
        "theme_summaries": summaries,
        "note": "Repeated gene pairs are retained once per Theme to preserve Theme-specific network evidence.",
    }
    write_json(aggregate_dir / "all_themes_summary.json", aggregate_summary)
    write_json(aggregate_dir / "all_themes_ppi_edges.json", {"edges": aggregate_rows})
    write_tsv(aggregate_dir / "all_themes_ppi_edges.tsv", aggregate_rows, ["theme_id", "theme_name", "gene1", "gene2", "protein1", "protein2", "score"])

    print("\nAggregate files:")
    print(f"  Summary: {aggregate_dir / 'all_themes_summary.json'}")
    print(f"  Edges:   {aggregate_dir / 'all_themes_ppi_edges.json'}")
    print(f"  TSV:     {aggregate_dir / 'all_themes_ppi_edges.tsv'}")
    return 2 if failed else 0


if __name__ == "__main__":
    raise SystemExit(main())
