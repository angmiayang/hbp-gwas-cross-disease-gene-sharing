#!/usr/bin/env python3
"""Create canonical GRCh37 files for the frozen HBP analysis panel."""

import argparse
import csv
import gzip
import hashlib
import io
import json
import math
import os
import platform
import re
import sys
import time
from collections import Counter
from concurrent.futures import ProcessPoolExecutor, as_completed
from datetime import datetime, timezone
from pathlib import Path

import qc_gwas_files as qc


CORE_TRAITS = (
    "masld_proxy", "cirrhosis", "gallstones", "acute_pancreatitis", "pbc", "psc",
)
EXTENSION_TRAITS = ("hepatocellular_carcinoma",)
SELECTED_TRAITS = set(CORE_TRAITS + EXTENSION_TRAITS)
INFO_MINIMUM = {"gallstones": 0.8, "psc": 0.8}
FIXED_N = {
    "masld_proxy": 778614,
    "gallstones": 377000,
    "acute_pancreatitis": 855309,
    "pbc": 24510,
    "psc": 14890,
}
OUTPUT_COLUMNS = ("SNP", "CHR", "BP", "A1", "A2", "BETA", "SE", "P", "EAF", "INFO", "N")
RSID = re.compile(r"rs\d+")
ALLELE = re.compile(r"[ACGT]+")
P_ZERO_FLOOR = 1e-300


def utc_now():
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def atomic_tsv(path, rows, fieldnames):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + f".tmp.{os.getpid()}")
    with temporary.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    os.replace(temporary, path)


def atomic_json(path, payload):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + f".tmp.{os.getpid()}")
    temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    os.replace(temporary, path)


def parse_number(value):
    try:
        number = float(value)
    except (TypeError, ValueError):
        return None
    return number if math.isfinite(number) else None


def format_number(number):
    return f"{number:.12g}"


def is_palindromic(a1, a2):
    return len(a1) == len(a2) == 1 and {a1, a2} in ({"A", "T"}, {"C", "G"})


def sha256(path):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(8 * 1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def load_jobs(project_root):
    def read_table(relative_path):
        with (project_root / relative_path).open(encoding="utf-8", newline="") as handle:
            return list(csv.DictReader(handle, delimiter="\t"))

    datasets = {
        row["trait_id"]: row for row in read_table("metadata/dataset_manifest.tsv")
        if row["trait_id"] in SELECTED_TRAITS
        and row["candidate_rank"] == "primary"
        and row["selected_for_step3"].lower() == "true"
    }
    downloads = {row["trait_id"]: row for row in read_table("metadata/download_manifest.tsv")}
    access = {row["trait_id"]: row for row in read_table("metadata/file_access_manifest.tsv")}
    if set(datasets) != SELECTED_TRAITS:
        raise ValueError(f"Frozen selected-trait mismatch: {sorted(set(datasets) ^ SELECTED_TRAITS)}")

    jobs = []
    for trait in CORE_TRAITS + EXTENSION_TRAITS:
        dataset, download, file_access = datasets[trait], downloads[trait], access[trait]
        input_path = project_root / download["local_path"]
        if download["status"] != "complete_validated" or not input_path.is_file():
            raise ValueError(f"Input is not validated and readable: {trait} {input_path}")
        if input_path.stat().st_size != int(download["actual_size_bytes"]):
            raise ValueError(f"Input size changed: {trait}")
        observed_sha256 = sha256(input_path)
        if observed_sha256 != download["sha256"]:
            raise ValueError(f"Input SHA256 changed: {trait}")
        if file_access["original_build"] != "GRCh37":
            raise ValueError(f"Non-GRCh37 input requires a new approved design: {trait}")
        jobs.append({
            "trait_id": trait,
            "catalog_accession": dataset["catalog_accession"],
            "analysis_scope": "core" if trait in CORE_TRAITS else "malignant_extension",
            "input_path": str(input_path),
            "input_relative_path": download["local_path"],
            "input_sha256": observed_sha256,
            "delimiter": file_access["delimiter"],
            "total_n": int(dataset["total_n"]),
            "cases": dataset["cases"],
            "controls": dataset["controls"],
        })
    return jobs


def open_rows(job):
    handle = qc.open_text(job["input_path"])
    header, comments = qc.read_header(handle, job["delimiter"])
    mapping = qc.FIELD_MAPS[job["trait_id"]]
    indices = {name: position for position, name in enumerate(header)}
    missing = [source for source in mapping.values() if source not in indices]
    if missing:
        handle.close()
        raise ValueError(f"Missing source columns for {job['trait_id']}: {missing}")
    index = {field: indices[source] for field, source in mapping.items()}
    return handle, header, comments, index


def duplicate_rsids(job, limit=None):
    seen, duplicates = set(), set()
    handle, header, _, index = open_rows(job)
    try:
        for row_number, line in enumerate(handle, 1):
            if limit and row_number > limit:
                break
            values = line.rstrip("\r\n").split() if job["delimiter"] == "whitespace" else line.rstrip("\r\n").split("\t")
            if len(values) != len(header):
                continue
            snp = values[index["variant_id"]].strip()
            if not RSID.fullmatch(snp):
                continue
            if snp in seen:
                duplicates.add(snp)
            else:
                seen.add(snp)
    finally:
        handle.close()
    return duplicates


def transform(job, values, index, duplicate_ids):
    trait = job["trait_id"]
    snp = values[index["variant_id"]].strip()
    if not RSID.fullmatch(snp):
        return None, "invalid_or_non_rsid", False
    if snp in duplicate_ids:
        return None, "duplicate_rsid", False

    chromosome = qc.chromosome_number(values[index["chromosome"]])
    if chromosome is None or chromosome > 22:
        return None, "nonautosomal_or_invalid_chromosome", False
    position_number = parse_number(values[index["position"]])
    if position_number is None or not position_number.is_integer():
        return None, "invalid_position", False
    position = int(position_number)
    if position <= 0 or position > qc.AUTOSOME_LENGTHS_GRCH37[chromosome]:
        return None, "invalid_position", False

    a1 = values[index["effect_allele"]].strip().upper()
    a2 = values[index["other_allele"]].strip().upper()
    if not ALLELE.fullmatch(a1) or not ALLELE.fullmatch(a2):
        return None, "invalid_allele", False
    if a1 == a2:
        return None, "identical_alleles", False
    if trait == "pbc" and is_palindromic(a1, a2):
        return None, "palindromic_without_eaf", False

    effect = parse_number(values[index["effect"]])
    if effect is None:
        return None, "invalid_effect", False
    if qc.EFFECT_KIND.get(trait) == "odds_ratio":
        if effect <= 0:
            return None, "invalid_effect", False
        beta = math.log(effect)
    else:
        beta = effect

    if trait == "gallstones":
        standard_error = "NA"
    else:
        se_number = parse_number(values[index["standard_error"]])
        if se_number is None or se_number <= 0:
            return None, "invalid_standard_error", False
        standard_error = format_number(se_number)

    p_value = parse_number(values[index["p_value"]])
    if p_value is None or p_value < 0 or p_value > 1:
        return None, "invalid_p_value", False
    p_floored = False
    if p_value == 0:
        if trait != "gallstones":
            return None, "zero_p_without_frozen_rule", False
        p_value = P_ZERO_FLOOR
        p_floored = True

    eaf = "NA"
    if "eaf" in index:
        eaf_number = parse_number(values[index["eaf"]])
        if eaf_number is None or not 0 < eaf_number < 1:
            return None, "invalid_eaf", p_floored
        eaf = format_number(eaf_number)

    info = "NA"
    if "info" in index:
        info_number = parse_number(values[index["info"]])
        if info_number is None or not 0 <= info_number <= 1.05:
            return None, "invalid_info", p_floored
        if trait in INFO_MINIMUM and info_number < INFO_MINIMUM[trait]:
            return None, "info_below_0.8", p_floored
        info = format_number(info_number)

    if trait in {"cirrhosis", "hepatocellular_carcinoma"}:
        n_number = parse_number(values[index["sample_size"]])
        if n_number is None or n_number <= 0 or not n_number.is_integer():
            return None, "invalid_sample_size", p_floored
        sample_size = int(n_number)
    elif trait == "gallstones":
        n_number = parse_number(values[index["sample_size"]])
        if n_number is None or int(n_number) != FIXED_N[trait]:
            return None, "unexpected_gallstone_sample_size", p_floored
        sample_size = FIXED_N[trait]
    else:
        sample_size = FIXED_N[trait]

    return (
        (snp, str(chromosome), str(position), a1, a2, format_number(beta), standard_error,
         format_number(p_value), eaf, info, str(sample_size)),
        None,
        p_floored,
    )


def dry_run(job, limit):
    duplicates = duplicate_rsids(job, limit=limit)
    handle, header, comments, index = open_rows(job)
    counts, previews = Counter(), []
    try:
        for row_number, line in enumerate(handle, 1):
            if row_number > limit:
                break
            counts["input_rows"] += 1
            values = line.rstrip("\r\n").split() if job["delimiter"] == "whitespace" else line.rstrip("\r\n").split("\t")
            if len(values) != len(header):
                counts["malformed_rows"] += 1
                continue
            record, reason, floored = transform(job, values, index, duplicates)
            if reason:
                counts[reason] += 1
                continue
            counts["retained_rows"] += 1
            counts["p_zero_floored"] += floored
            if len(previews) < 3:
                previews.append(dict(zip(OUTPUT_COLUMNS, record)))
    finally:
        handle.close()
    return {
        "trait_id": job["trait_id"], "catalog_accession": job["catalog_accession"],
        "limit": limit, "comment_lines": len(comments), "duplicate_rsid_ids": len(duplicates),
        "counts": dict(counts), "preview": previews,
    }


def harmonise(job, project_root, overwrite=False):
    started = time.time()
    trait = job["trait_id"]
    output_relative = f"data_processed/harmonised/{trait}.grch37.canonical.tsv.gz"
    output_path = Path(project_root) / output_relative
    if output_path.exists() and not overwrite:
        raise FileExistsError(f"Refusing to overwrite {output_path}")
    output_path.parent.mkdir(parents=True, exist_ok=True)
    temporary = output_path.with_name(output_path.name + f".tmp.{os.getpid()}")
    duplicates = duplicate_rsids(job)
    counts, n_min, n_max = Counter(), None, None
    handle, header, comments, index = open_rows(job)
    try:
        with temporary.open("wb") as raw_output:
            with gzip.GzipFile(filename="", mode="wb", fileobj=raw_output, compresslevel=6, mtime=0) as compressed:
                with io.TextIOWrapper(compressed, encoding="utf-8", newline="") as output:
                    output.write("\t".join(OUTPUT_COLUMNS) + "\n")
                    for line in handle:
                        counts["input_rows"] += 1
                        values = line.rstrip("\r\n").split() if job["delimiter"] == "whitespace" else line.rstrip("\r\n").split("\t")
                        if len(values) != len(header):
                            counts["malformed_rows"] += 1
                            continue
                        record, reason, floored = transform(job, values, index, duplicates)
                        if reason:
                            counts[reason] += 1
                            continue
                        output.write("\t".join(record) + "\n")
                        counts["retained_rows"] += 1
                        counts["p_zero_floored"] += floored
                        sample_size = int(record[-1])
                        n_min = sample_size if n_min is None else min(n_min, sample_size)
                        n_max = sample_size if n_max is None else max(n_max, sample_size)
        os.replace(temporary, output_path)
    except Exception:
        if temporary.exists():
            temporary.unlink()
        raise
    finally:
        handle.close()

    excluded = counts["input_rows"] - counts["retained_rows"]
    retained_rate = counts["retained_rows"] / max(counts["input_rows"], 1)
    status = "GO_TO_REFERENCE_MATCHING" if counts["retained_rows"] >= 200000 and retained_rate >= 0.5 else "STOP"
    result = {
        "trait_id": trait,
        "catalog_accession": job["catalog_accession"],
        "analysis_scope": job["analysis_scope"],
        "input_path": job["input_relative_path"],
        "input_sha256": job["input_sha256"],
        "output_path": output_relative,
        "output_sha256": sha256(output_path),
        "output_size_bytes": output_path.stat().st_size,
        "input_rows": counts["input_rows"],
        "retained_rows": counts["retained_rows"],
        "excluded_rows": excluded,
        "retained_rate": retained_rate,
        "duplicate_rsid_ids": len(duplicates),
        "p_zero_floored": counts["p_zero_floored"],
        "n_min": n_min,
        "n_max": n_max,
        "comment_lines": len(comments),
        "status": status,
        "elapsed_seconds": time.time() - started,
    }
    for reason in (
        "malformed_rows", "invalid_or_non_rsid", "duplicate_rsid",
        "nonautosomal_or_invalid_chromosome", "invalid_position", "invalid_allele",
        "identical_alleles", "palindromic_without_eaf", "invalid_effect",
        "invalid_standard_error", "invalid_p_value", "zero_p_without_frozen_rule",
        "invalid_eaf", "invalid_info", "info_below_0.8", "invalid_sample_size",
        "unexpected_gallstone_sample_size",
    ):
        result[reason] = counts[reason]
    return result


def self_test():
    assert is_palindromic("A", "T") and not is_palindromic("A", "G")
    assert qc.chromosome_number("chr22") == 22
    assert abs(math.log(2.0) - 0.6931471805599453) < 1e-15
    assert format_number(P_ZERO_FLOOR) == "1e-300"


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--project-root", type=Path, default=Path(__file__).resolve().parents[1])
    parser.add_argument("--dry-run", action="store_true")
    parser.add_argument("--limit", type=int, default=10000)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--overwrite", action="store_true")
    args = parser.parse_args()
    self_test()
    project_root = args.project_root.resolve()
    jobs = load_jobs(project_root)

    if args.dry_run:
        print(json.dumps([dry_run(job, args.limit) for job in jobs], indent=2))
        return

    started = utc_now()
    results, errors = [], []
    worker_count = max(1, min(args.workers, 2))

    def capture(trait, operation):
        try:
            result = operation()
            results.append(result)
            print(f"{utc_now()}\tCOMPLETE\t{trait}\t{result['retained_rows']}\t{result['status']}", flush=True)
        except Exception as error:
            errors.append({"trait_id": trait, "error": f"{type(error).__name__}: {error}"})
            print(f"{utc_now()}\tFAIL\t{trait}\t{errors[-1]['error']}", file=sys.stderr, flush=True)

    if worker_count == 1:
        for job in jobs:
            capture(job["trait_id"], lambda job=job: harmonise(job, str(project_root), args.overwrite))
    else:
        with ProcessPoolExecutor(max_workers=worker_count) as executor:
            futures = {
                executor.submit(harmonise, job, str(project_root), args.overwrite): job["trait_id"]
                for job in jobs
            }
            for future in as_completed(futures):
                trait = futures[future]
                capture(trait, future.result)

    order = {trait: number for number, trait in enumerate(CORE_TRAITS + EXTENSION_TRAITS)}
    results.sort(key=lambda row: order[row["trait_id"]])
    qc_fields = list(results[0]) if results else ["trait_id"]
    atomic_tsv(project_root / "results/qc/harmonisation_qc.tsv", results, qc_fields)
    manifest_fields = (
        "trait_id", "catalog_accession", "analysis_scope", "input_path", "input_sha256",
        "output_path", "output_sha256", "output_size_bytes", "input_rows", "retained_rows",
        "status",
    )
    atomic_tsv(
        project_root / "metadata/harmonised_manifest.tsv",
        ({key: row[key] for key in manifest_fields} for row in results),
        manifest_fields,
    )
    completed = utc_now()
    run_metadata = {
        "started_utc": started,
        "completed_utc": completed,
        "command": " ".join(sys.argv),
        "python": sys.version,
        "platform": platform.platform(),
        "workers": worker_count,
        "compression_threads_per_worker": 1,
        "random_seed": None,
        "reference_build": "GRCh37",
        "output_columns": OUTPUT_COLUMNS,
        "thresholds": {
            "gallstones_info_minimum": 0.8,
            "psc_info_minimum": 0.8,
            "gallstones_p_zero_floor": P_ZERO_FLOOR,
            "minimum_retained_rows": 200000,
            "minimum_retained_rate": 0.5,
        },
        "errors": errors,
    }
    atomic_json(project_root / "results/qc/harmonisation_run_metadata.json", run_metadata)
    log_path = project_root / "logs/harmonisation_2026-08-12.log"
    log_lines = [
        f"{completed}\t{row['status']}\t{row['trait_id']}\tinput={row['input_rows']}\tretained={row['retained_rows']}\tsha256={row['output_sha256']}"
        for row in results
    ] + [f"{completed}\tFAIL\t{row['trait_id']}\t{row['error']}" for row in errors]
    log_path.write_text("\n".join(log_lines) + "\n", encoding="utf-8")
    if errors or any(row["status"] == "STOP" for row in results) or len(results) != len(jobs):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
