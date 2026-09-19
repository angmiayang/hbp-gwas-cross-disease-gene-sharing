#!/usr/bin/env python3
"""Download LDproxy results for a validated HBP variant-query table.

The LDlink token is requested interactively and is never written to disk.
Valid raw responses are cached, so rerunning this script safely resumes.
"""

from __future__ import annotations

import argparse
import csv
import getpass
import gzip
import hashlib
import io
import os
import re
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from datetime import datetime, timezone
from pathlib import Path


OUTPUT_FIELDS = [
    "query_lead_rsid",
    "proxy_rsid",
    "coord",
    "alleles",
    "maf",
    "distance",
    "dprime",
    "r2",
    "correlated_alleles",
    "regulomedb",
    "forgedb",
    "function",
    "population",
    "genome_build",
    "window_bp",
    "retrieved_utc",
]
MISSING = {"", ".", "NA", "N/A", "None", "null"}


def arguments() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--project-root",
        type=Path,
        default=Path(__file__).resolve().parents[1],
        help="HBP_GWAS project directory",
    )
    parser.add_argument(
        "--leads-file",
        type=Path,
        default=Path("results/regulatory_variants/lead_variants.tsv"),
        help="Project-relative or absolute TSV containing lead_rsid and validation columns",
    )
    parser.add_argument(
        "--output-prefix",
        default="ldproxy",
        help="Safe filename prefix for combined outputs, QC, manifest, and log",
    )
    parser.add_argument(
        "--expected-count",
        type=int,
        help="Optional exact number of unique query variants expected in --leads-file",
    )
    parser.add_argument(
        "--smoke-test",
        action="store_true",
        help="Download or validate only the first lead SNP, then stop",
    )
    parser.add_argument("--delay", type=float, default=1.0, help="Seconds between sequential requests")
    parser.add_argument("--max-retries", type=int, default=4)
    parser.add_argument("--timeout", type=int, default=180, help="HTTP timeout in seconds")
    return parser.parse_args()


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def read_config(path: Path) -> dict[str, str]:
    rows = read_tsv(path)
    return {row["parameter"]: row["value"] for row in rows}


def canonical(name: str) -> str:
    return re.sub(r"[^a-z0-9]", "", name.lower())


def value(row: dict[str, str], *names: str) -> str:
    normalized = {canonical(key): val.strip() for key, val in row.items() if key is not None}
    for name in names:
        if canonical(name) in normalized:
            return normalized[canonical(name)]
    return "NA"


def parse_response(
    text: str,
    query_rsid: str,
    population: str,
    genome_build: str,
    window_bp: str,
    retrieved_utc: str,
) -> list[dict[str, str]]:
    lines = [line.rstrip("\r") for line in text.splitlines() if line.strip()]
    header_index = None
    for index, line in enumerate(lines):
        names = {canonical(item) for item in line.split("\t")}
        if "rsnumber" in names and "r2" in names:
            header_index = index
            break
    if header_index is None:
        preview = " ".join(lines[:3])[:300]
        raise ValueError(f"No LDproxy table header found: {preview}")

    parsed: list[dict[str, str]] = []
    reader = csv.DictReader(lines[header_index:], delimiter="\t")
    for source_row in reader:
        proxy_rsid = value(source_row, "RS_Number", "RS Number", "rsid")
        r2_text = value(source_row, "R2", "R^2")
        if not re.fullmatch(r"rs[0-9]+", proxy_rsid):
            continue
        try:
            float(r2_text)
        except ValueError:
            continue
        parsed.append({
            "query_lead_rsid": query_rsid,
            "proxy_rsid": proxy_rsid,
            "coord": value(source_row, "Coord", "Coordinate"),
            "alleles": value(source_row, "Alleles"),
            "maf": value(source_row, "MAF"),
            "distance": value(source_row, "Distance"),
            "dprime": value(source_row, "Dprime", "D_prime", "D'"),
            "r2": r2_text,
            "correlated_alleles": value(source_row, "Correlated_Alleles", "Correlated Alleles"),
            "regulomedb": value(source_row, "RegulomeDB"),
            "forgedb": value(source_row, "FORGEdb"),
            "function": value(source_row, "Function"),
            "population": population,
            "genome_build": genome_build,
            "window_bp": window_bp,
            "retrieved_utc": retrieved_utc,
        })
    if not parsed:
        raise ValueError("LDproxy table contained no valid variant rows")
    if query_rsid not in {row["proxy_rsid"] for row in parsed}:
        raise ValueError("Query SNP was absent from its LDproxy response")
    return parsed


def write_atomic(path: Path, content: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = Path(f"{path}.tmp")
    temporary.write_text(content)
    temporary.replace(path)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def main() -> int:
    args = arguments()
    root = args.project_root.resolve()
    config_path = root / "config/regulatory_variant_analysis.tsv"
    leads_path = args.leads_file if args.leads_file.is_absolute() else root / args.leads_file
    leads_path = leads_path.resolve()
    if not re.fullmatch(r"[A-Za-z0-9_.-]+", args.output_prefix):
        raise ValueError("--output-prefix may contain only letters, numbers, dot, underscore, and hyphen")
    raw_dir = root / "results/regulatory_variants/ldproxy_raw"
    log_path = root / f"logs/{args.output_prefix}_download.log"
    config = read_config(config_path)
    leads = read_tsv(leads_path)

    if not leads:
        raise ValueError(f"No query variants found in {leads_path}")
    if len({row["lead_rsid"] for row in leads}) != len(leads):
        raise ValueError(f"Duplicate lead_rsid values found in {leads_path}")
    if args.expected_count is not None and len(leads) != args.expected_count:
        raise ValueError(f"Expected {args.expected_count} unique leads in {leads_path}, found {len(leads)}")
    if any(row["reference_status"] != "exact_match" or row["genome_build"] != "GRCh37" for row in leads):
        raise ValueError("All query leads must exactly match the selected GRCh37 reference")

    endpoint = config["ldlink_endpoint"]
    population = config["population"]
    genome_build = config["genome_build"].lower()
    window_bp = config["ldproxy_window_bp"]
    r2_min = float(config["proxy_r2_min"])
    selected = leads[:1] if args.smoke_test else leads
    raw_dir.mkdir(parents=True, exist_ok=True)
    log_path.parent.mkdir(parents=True, exist_ok=True)

    def log(message: str) -> None:
        stamp = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
        line = f"{stamp}\t{message}"
        print(line, flush=True)
        with log_path.open("a") as handle:
            handle.write(line + "\n")

    def parse_cached(path: Path, rsid: str) -> list[dict[str, str]]:
        retrieved = datetime.fromtimestamp(path.stat().st_mtime, timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
        return parse_response(path.read_text(), rsid, population, genome_build, window_bp, retrieved)

    missing = []
    for lead in selected:
        raw_path = raw_dir / f"{lead['lead_rsid']}.tsv"
        try:
            parse_cached(raw_path, lead["lead_rsid"])
        except FileNotFoundError:
            missing.append(lead)
        except ValueError as exc:
            raise ValueError(f"Invalid cached response {raw_path}: {exc}") from exc

    token = ""
    if missing:
        token = os.environ.get("LDLINK_TOKEN", "").strip()
        if not token:
            token = getpass.getpass("Paste your LDlink API token, then press Enter: ").strip()
        if not token:
            raise ValueError("No LDlink API token was supplied")

    session_start = time.monotonic()
    log(f"START\tmode={'smoke' if args.smoke_test else 'full'}\tselected={len(selected)}\tcached={len(selected)-len(missing)}\trequests={len(missing)}")
    for index, lead in enumerate(selected, 1):
        rsid = lead["lead_rsid"]
        raw_path = raw_dir / f"{rsid}.tsv"
        if raw_path.exists():
            rows = parse_cached(raw_path, rsid)
            log(f"CACHED\t{index}/{len(selected)}\t{rsid}\trows={len(rows)}")
            continue

        parameters = {
            "var": rsid,
            "pop": population,
            "r2_d": "r2",
            "window": window_bp,
            "genome_build": genome_build,
            "token": token,
        }
        url = endpoint + "?" + urllib.parse.urlencode(parameters)
        request = urllib.request.Request(url, headers={"User-Agent": "HBP-GWAS-LDproxy/1.0"})
        error = None
        for attempt in range(1, args.max_retries + 1):
            try:
                with urllib.request.urlopen(request, timeout=args.timeout) as response:
                    content = response.read().decode("utf-8", errors="replace")
                retrieved = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
                rows = parse_response(content, rsid, population, genome_build, window_bp, retrieved)
                write_atomic(raw_path, content)
                log(f"DOWNLOADED\t{index}/{len(selected)}\t{rsid}\trows={len(rows)}\tattempt={attempt}")
                error = None
                break
            except (urllib.error.URLError, TimeoutError, ValueError) as exc:
                error = exc
                safe_error = str(exc).replace(token, "[REDACTED]") if token else str(exc)
                log(f"RETRY\t{index}/{len(selected)}\t{rsid}\tattempt={attempt}\terror={type(exc).__name__}:{safe_error[:180]}")
                if attempt < args.max_retries:
                    time.sleep(min(60, 5 * (2 ** (attempt - 1))))
        if error is not None:
            log(f"STOP\t{rsid}\tfailed_after={args.max_retries}")
            print("Rerun the same command to resume after resolving the error.", file=sys.stderr)
            return 1
        if index < len(selected):
            time.sleep(max(0.0, args.delay))

    if args.smoke_test:
        rows = parse_cached(raw_dir / f"{selected[0]['lead_rsid']}.tsv", selected[0]["lead_rsid"])
        retained = sum(float(row["r2"]) >= r2_min for row in rows)
        log(f"SMOKE_PASS\t{selected[0]['lead_rsid']}\tall_rows={len(rows)}\tr2_ge_{r2_min:.2f}={retained}")
        return 0

    all_output = root / f"results/regulatory_variants/{args.output_prefix}_all.tsv.gz"
    filtered_output = root / f"results/regulatory_variants/{args.output_prefix}_r2_ge_0.80.tsv.gz"
    qc_output = root / f"results/qc/{args.output_prefix}_query_qc.tsv"
    all_temporary = Path(f"{all_output}.tmp")
    filtered_temporary = Path(f"{filtered_output}.tmp")
    qc_rows: list[dict[str, object]] = []

    with all_temporary.open("wb") as all_binary, filtered_temporary.open("wb") as filtered_binary:
        with gzip.GzipFile(filename="", mode="wb", fileobj=all_binary, mtime=0) as all_gzip, \
                gzip.GzipFile(filename="", mode="wb", fileobj=filtered_binary, mtime=0) as filtered_gzip:
            with io.TextIOWrapper(all_gzip, encoding="utf-8", newline="") as all_text, \
                    io.TextIOWrapper(filtered_gzip, encoding="utf-8", newline="") as filtered_text:
                all_writer = csv.DictWriter(all_text, fieldnames=OUTPUT_FIELDS, delimiter="\t", lineterminator="\n")
                filtered_writer = csv.DictWriter(filtered_text, fieldnames=OUTPUT_FIELDS, delimiter="\t", lineterminator="\n")
                all_writer.writeheader()
                filtered_writer.writeheader()
                for lead in leads:
                    rsid = lead["lead_rsid"]
                    raw_path = raw_dir / f"{rsid}.tsv"
                    rows = parse_cached(raw_path, rsid)
                    retained = [row for row in rows if float(row["r2"]) >= r2_min]
                    all_writer.writerows(rows)
                    filtered_writer.writerows(retained)
                    qc_rows.append({
                        "query_lead_rsid": rsid,
                        "status": "PASS",
                        "rows_returned": len(rows),
                        "rows_r2_ge_0_80": len(retained),
                        "query_present": "Yes",
                        "regulomedb_nonmissing": sum(row["regulomedb"] not in MISSING for row in retained),
                        "forgedb_nonmissing": sum(row["forgedb"] not in MISSING for row in retained),
                        "raw_path": str(raw_path.relative_to(root)),
                    })

    all_temporary.replace(all_output)
    filtered_temporary.replace(filtered_output)
    qc_fields = list(qc_rows[0])
    qc_buffer = io.StringIO()
    qc_writer = csv.DictWriter(qc_buffer, fieldnames=qc_fields, delimiter="\t", lineterminator="\n")
    qc_writer.writeheader()
    qc_writer.writerows(qc_rows)
    write_atomic(qc_output, qc_buffer.getvalue())

    manifest_output = root / f"metadata/{args.output_prefix}_output_manifest.tsv"
    manifest_paths = [config_path, leads_path, Path(__file__).resolve(), all_output, filtered_output, qc_output]
    manifest_paths.extend(raw_dir / f"{row['lead_rsid']}.tsv" for row in leads)
    manifest_buffer = io.StringIO()
    manifest_writer = csv.DictWriter(
        manifest_buffer,
        fieldnames=["path", "bytes", "sha256"],
        delimiter="\t",
        lineterminator="\n",
    )
    manifest_writer.writeheader()
    for path in manifest_paths:
        manifest_writer.writerow({
            "path": str(path.relative_to(root)),
            "bytes": path.stat().st_size,
            "sha256": sha256(path),
        })
    write_atomic(manifest_output, manifest_buffer.getvalue())

    elapsed = time.monotonic() - session_start
    total_rows = sum(int(row["rows_returned"]) for row in qc_rows)
    retained_rows = sum(int(row["rows_r2_ge_0_80"]) for row in qc_rows)
    log(f"COMPLETE\tqueries={len(leads)}\tall_rows={total_rows}\tr2_ge_{r2_min:.2f}={retained_rows}\telapsed_seconds={elapsed:.1f}")
    print(f"Combined output: {all_output}")
    print(f"Primary r2 >= {r2_min:.2f} output: {filtered_output}")
    print(f"QC output: {qc_output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
