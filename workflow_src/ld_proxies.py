#!/usr/bin/env python3
"""Download CEU LDproxy results for the R1/R2 regulatory lead set."""

from __future__ import annotations

import argparse
import csv
import getpass
import gzip
import io
import json
import os
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

import download_ldproxy as base


ROOT = Path(__file__).resolve().parents[1]
INPUT = ROOT / "results/gene_integration_expanded/regulatory/regulatory_query_leads.tsv"
OUT = ROOT / "results/gene_integration_expanded/regulatory"
RAW = OUT / "ldproxy_raw_ceu"
QC = ROOT / "results/qc/gene_integration_expanded/expanded_ldproxy_query_qc.tsv"
LOG = ROOT / "logs/gene_integration_expanded/expanded_ldproxy_download.log"
MANIFEST = ROOT / "metadata/gene_integration_expanded_ldproxy_manifest.tsv"
CONFIG = ROOT / "config/gene_integration_expanded.tsv"
ENDPOINT = "https://ldlink.nih.gov/LDlinkRest/ldproxy"
POPULATION = "CEU"
GENOME = "grch37"
WINDOW = "500000"
R2_MIN = 0.80
TERMINAL_MONOALLELIC = "monoallelic_in_CEU"


def arguments() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--expected-count", type=int)
    parser.add_argument("--smoke-test", action="store_true")
    parser.add_argument("--delay", type=float, default=1.0)
    parser.add_argument("--max-retries", type=int, default=4)
    parser.add_argument("--timeout", type=int, default=180)
    return parser.parse_args()


def atomic_tsv(path: Path, rows: list[dict[str, object]]) -> None:
    buffer = io.StringIO()
    writer = csv.DictWriter(buffer, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    base.write_atomic(path, buffer.getvalue())


def terminal_path(rsid: str) -> Path:
    return RAW / f"{rsid}.terminal.json"


def terminal_reason(content: str) -> tuple[str, str] | None:
    """Return a prespecified non-retryable population exclusion, if present."""
    try:
        payload = json.loads(content)
    except json.JSONDecodeError:
        return None
    message = str(payload.get("error", "")).strip()
    if "variant is monoallelic in the chosen population" in message.lower():
        return TERMINAL_MONOALLELIC, message
    return None


def read_terminal(path: Path, rsid: str) -> dict[str, str]:
    payload = json.loads(path.read_text())
    required = {"query_lead_rsid", "population", "status", "api_message", "retrieved_utc"}
    if not required.issubset(payload):
        raise ValueError("terminal cache schema is incomplete")
    if payload["query_lead_rsid"] != rsid or payload["population"] != POPULATION:
        raise ValueError("terminal cache query/population mismatch")
    if payload["status"] != TERMINAL_MONOALLELIC:
        raise ValueError(f"unsupported terminal cache status: {payload['status']}")
    return payload


def write_terminal(path: Path, rsid: str, status: str, message: str, retrieved: str) -> None:
    payload = {
        "query_lead_rsid": rsid,
        "population": POPULATION,
        "genome_build": GENOME,
        "status": status,
        "api_message": message,
        "retrieved_utc": retrieved,
    }
    base.write_atomic(path, json.dumps(payload, sort_keys=True, indent=2) + "\n")


def main() -> int:
    args = arguments()
    leads = base.read_tsv(INPUT)
    required = {"lead_rsid", "reference_status", "genome_build", "query_tier"}
    if not leads or not required.issubset(leads[0]):
        raise SystemExit("STOP: unexpected expanded regulatory query schema")
    if len({row["lead_rsid"] for row in leads}) != len(leads):
        raise SystemExit("STOP: duplicate lead_rsid values in expanded query table")
    if args.expected_count is not None and len(leads) != args.expected_count:
        raise SystemExit(f"STOP: expected {args.expected_count} queries; found {len(leads)}")
    if any(row["reference_status"] != "exact_match" or row["genome_build"] != "GRCh37" for row in leads):
        raise SystemExit("STOP: all queries must exactly match the GRCh37 reference")
    config = {row["parameter"]: row["value"] for row in base.read_tsv(CONFIG)}
    expected = {
        "ldproxy_population": POPULATION,
        "ldproxy_r2_min": f"{R2_MIN:.2f}",
        "ldproxy_window_bp": WINDOW,
    }
    for key, value in expected.items():
        observed = config.get(key, "")
        if key == "ldproxy_r2_min":
            if float(observed) != float(value):
                raise SystemExit(f"STOP: config disagreement for {key}: {observed}")
        elif observed != value:
            raise SystemExit(f"STOP: config disagreement for {key}: {observed}")

    selected = leads[:1] if args.smoke_test else leads
    OUT.mkdir(parents=True, exist_ok=True)
    RAW.mkdir(parents=True, exist_ok=True)
    LOG.parent.mkdir(parents=True, exist_ok=True)

    def log(message: str) -> None:
        stamp = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
        line = f"{stamp}\t{message}"
        print(line, flush=True)
        with LOG.open("a") as handle:
            handle.write(line + "\n")

    def parse_cache(path: Path, rsid: str) -> list[dict[str, str]]:
        retrieved = datetime.fromtimestamp(path.stat().st_mtime, timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
        return base.parse_response(path.read_text(), rsid, POPULATION, GENOME, WINDOW, retrieved)

    missing: list[dict[str, str]] = []
    for lead in selected:
        path = RAW / f"{lead['lead_rsid']}.tsv"
        excluded_path = terminal_path(lead["lead_rsid"])
        if path.exists() and excluded_path.exists():
            raise SystemExit(f"STOP: conflicting success and terminal caches for {lead['lead_rsid']}")
        try:
            parse_cache(path, lead["lead_rsid"])
        except FileNotFoundError:
            try:
                read_terminal(excluded_path, lead["lead_rsid"])
            except FileNotFoundError:
                missing.append(lead)
            except (json.JSONDecodeError, ValueError) as exc:
                raise SystemExit(f"STOP: invalid terminal cache {excluded_path.relative_to(ROOT)}: {exc}") from exc
        except ValueError as exc:
            raise SystemExit(f"STOP: invalid isolated cache {path.relative_to(ROOT)}: {exc}") from exc

    token = ""
    if missing:
        token = os.environ.get("LDLINK_TOKEN", "").strip()
        if not token:
            token = getpass.getpass("Paste your LDlink API token, then press Enter: ").strip()
        if not token:
            raise SystemExit("STOP: no LDlink token supplied")

    started = time.monotonic()
    log(f"START\tpopulation={POPULATION}\tselected={len(selected)}\tcached={len(selected)-len(missing)}\trequests={len(missing)}")
    for index, lead in enumerate(selected, 1):
        rsid = lead["lead_rsid"]
        raw_path = RAW / f"{rsid}.tsv"
        excluded_path = terminal_path(rsid)
        if raw_path.exists():
            rows = parse_cache(raw_path, rsid)
            log(f"CACHED\t{index}/{len(selected)}\t{rsid}\trows={len(rows)}")
            continue
        if excluded_path.exists():
            excluded = read_terminal(excluded_path, rsid)
            log(f"EXCLUDED_CACHED\t{index}/{len(selected)}\t{rsid}\treason={excluded['status']}")
            continue
        query = urllib.parse.urlencode({
            "var": rsid, "pop": POPULATION, "r2_d": "r2", "window": WINDOW,
            "genome_build": GENOME, "token": token,
        })
        request = urllib.request.Request(f"{ENDPOINT}?{query}", headers={"User-Agent": "HBP-GWAS-expanded/1.0"})
        error: Exception | None = None
        for attempt in range(1, args.max_retries + 1):
            try:
                with urllib.request.urlopen(request, timeout=args.timeout) as response:
                    content = response.read().decode("utf-8", errors="replace")
                retrieved = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
                terminal = terminal_reason(content)
                if terminal is not None:
                    status, message = terminal
                    write_terminal(excluded_path, rsid, status, message, retrieved)
                    log(f"EXCLUDED\t{index}/{len(selected)}\t{rsid}\treason={status}")
                    error = None
                    break
                rows = base.parse_response(content, rsid, POPULATION, GENOME, WINDOW, retrieved)
                base.write_atomic(raw_path, content)
                log(f"DOWNLOADED\t{index}/{len(selected)}\t{rsid}\trows={len(rows)}\tattempt={attempt}")
                error = None
                break
            except (urllib.error.URLError, TimeoutError, ValueError) as exc:
                error = exc
                message = str(exc).replace(token, "[REDACTED]") if token else str(exc)
                log(f"RETRY\t{index}/{len(selected)}\t{rsid}\tattempt={attempt}\terror={type(exc).__name__}:{message[:160]}")
                if attempt < args.max_retries:
                    time.sleep(min(60, 5 * 2 ** (attempt - 1)))
        if error is not None:
            log(f"STOP\t{rsid}\tfailed_after={args.max_retries}")
            print("Rerun the identical command to resume.", file=sys.stderr)
            return 1
        if index < len(selected):
            time.sleep(max(0.0, args.delay))

    if args.smoke_test:
        smoke_rsid = selected[0]["lead_rsid"]
        if terminal_path(smoke_rsid).exists():
            excluded = read_terminal(terminal_path(smoke_rsid), smoke_rsid)
            log(f"SMOKE_EXCLUDED\t{smoke_rsid}\treason={excluded['status']}")
        else:
            rows = parse_cache(RAW / f"{smoke_rsid}.tsv", smoke_rsid)
            log(f"SMOKE_PASS\t{smoke_rsid}\trows={len(rows)}")
        return 0

    all_path = OUT / "ldproxy_expanded_ceu_all.tsv.gz"
    filtered_path = OUT / "ldproxy_expanded_ceu_r2_ge_0.80.tsv.gz"
    all_tmp = Path(f"{all_path}.tmp")
    filtered_tmp = Path(f"{filtered_path}.tmp")
    qc_rows: list[dict[str, object]] = []
    with all_tmp.open("wb") as all_binary, filtered_tmp.open("wb") as filtered_binary:
        with gzip.GzipFile(filename="", mode="wb", fileobj=all_binary, mtime=0) as all_gzip, \
                gzip.GzipFile(filename="", mode="wb", fileobj=filtered_binary, mtime=0) as filtered_gzip:
            with io.TextIOWrapper(all_gzip, newline="") as all_text, \
                    io.TextIOWrapper(filtered_gzip, newline="") as filtered_text:
                all_writer = csv.DictWriter(all_text, fieldnames=base.OUTPUT_FIELDS, delimiter="\t", lineterminator="\n")
                filtered_writer = csv.DictWriter(filtered_text, fieldnames=base.OUTPUT_FIELDS, delimiter="\t", lineterminator="\n")
                all_writer.writeheader()
                filtered_writer.writeheader()
                for lead in leads:
                    rsid = lead["lead_rsid"]
                    excluded_path = terminal_path(rsid)
                    if excluded_path.exists():
                        excluded = read_terminal(excluded_path, rsid)
                        qc_rows.append({
                            "query_lead_rsid": rsid,
                            "query_tier": lead["query_tier"],
                            "status": "EXCLUDED_MONOALLELIC_CEU",
                            "exclusion_reason": excluded["status"],
                            "rows_returned": 0,
                            "rows_r2_ge_0_80": 0,
                            "query_present": "No",
                            "regulomedb_nonmissing": 0,
                            "forgedb_nonmissing": 0,
                            "population": POPULATION,
                        })
                        continue
                    rows = parse_cache(RAW / f"{rsid}.tsv", rsid)
                    retained = [row for row in rows if float(row["r2"]) >= R2_MIN]
                    all_writer.writerows(rows)
                    filtered_writer.writerows(retained)
                    qc_rows.append({
                        "query_lead_rsid": rsid,
                        "query_tier": lead["query_tier"],
                        "status": "PASS",
                        "exclusion_reason": "NA",
                        "rows_returned": len(rows),
                        "rows_r2_ge_0_80": len(retained),
                        "query_present": "Yes" if rsid in {row["proxy_rsid"] for row in rows} else "No",
                        "regulomedb_nonmissing": sum(row["regulomedb"] not in base.MISSING for row in retained),
                        "forgedb_nonmissing": sum(row["forgedb"] not in base.MISSING for row in retained),
                        "population": POPULATION,
                    })
    all_tmp.replace(all_path)
    filtered_tmp.replace(filtered_path)
    atomic_tsv(QC, qc_rows)
    paths = [CONFIG, INPUT, Path(__file__).resolve(), all_path, filtered_path, QC]
    for row in leads:
        success_path = RAW / f"{row['lead_rsid']}.tsv"
        excluded_path = terminal_path(row["lead_rsid"])
        if success_path.exists() == excluded_path.exists():
            raise SystemExit(f"STOP: expected exactly one terminal/success cache for {row['lead_rsid']}")
        paths.append(success_path if success_path.exists() else excluded_path)
    manifest = [{
        "path": str(path.relative_to(ROOT)), "bytes": path.stat().st_size, "sha256": base.sha256(path)
    } for path in paths]
    atomic_tsv(MANIFEST, manifest)
    total = sum(int(row["rows_returned"]) for row in qc_rows)
    retained = sum(int(row["rows_r2_ge_0_80"]) for row in qc_rows)
    excluded = sum(row["status"] != "PASS" for row in qc_rows)
    log(
        f"COMPLETE\tqueries={len(leads)}\tsuccessful_queries={len(leads)-excluded}"
        f"\texcluded_queries={excluded}\tall_rows={total}\tr2_ge_0.80={retained}"
        f"\telapsed_seconds={time.monotonic()-started:.1f}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
