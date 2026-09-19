#!/usr/bin/env python3
"""Streaming QC for the eight frozen HBP GWAS Catalog summary-statistic files."""

import argparse
import csv
import gzip
import json
import math
import os
import platform
import re
import statistics
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from datetime import datetime, timezone
from statistics import NormalDist


MISSING = {"", ".", "NA", "N/A", "NaN", "nan", "null", "NULL"}
AUTOSOME_LENGTHS_GRCH37 = {
    1: 249250621, 2: 243199373, 3: 198022430, 4: 191154276,
    5: 180915260, 6: 171115067, 7: 159138663, 8: 146364022,
    9: 141213431, 10: 135534747, 11: 135006516, 12: 133851895,
    13: 115169878, 14: 107349540, 15: 102531392, 16: 90354753,
    17: 81195210, 18: 78077248, 19: 59128983, 20: 63025520,
    21: 48129895, 22: 51304566,
}
CHROMOSOME_LENGTHS_GRCH37 = dict(AUTOSOME_LENGTHS_GRCH37)
CHROMOSOME_LENGTHS_GRCH37.update({23: 155270560, 24: 59373566, 25: 16571})
STANDARD_NORMAL = NormalDist()
CANONICAL_FIELDS = (
    "variant_id", "chromosome", "position", "effect_allele", "other_allele",
    "effect", "standard_error", "p_value", "eaf", "info", "sample_size",
)
FIELD_MAPS = {
    "masld_proxy": {
        "variant_id": "variant_id", "chromosome": "chromosome",
        "position": "base_pair_location", "effect_allele": "effect_allele",
        "other_allele": "other_allele", "effect": "beta",
        "standard_error": "standard_error", "p_value": "p_value",
        "eaf": "effect_allele_frequency",
    },
    "cirrhosis": {
        "variant_id": "rsid", "chromosome": "chromosome",
        "position": "base_pair_location", "effect_allele": "effect_allele",
        "other_allele": "other_allele", "effect": "beta",
        "standard_error": "standard_error", "p_value": "p_value",
        "eaf": "effect_allele_frequency", "sample_size": "samplesize",
    },
    "gallstones": {
        "variant_id": "variant_id", "chromosome": "chromosome",
        "position": "base_pair_location", "effect_allele": "effect_allele",
        "other_allele": "other_allele", "effect": "odds_ratio",
        "standard_error": "standard_error", "p_value": "p_value",
        "eaf": "effect_allele_frequency", "info": "info", "sample_size": "n",
    },
    "acute_pancreatitis": {
        "variant_id": "variant_id", "chromosome": "chromosome",
        "position": "base_pair_location", "effect_allele": "effect_allele",
        "other_allele": "other_allele", "effect": "beta",
        "standard_error": "standard_error", "p_value": "p_value",
        "eaf": "effect_allele_frequency",
    },
    "chronic_pancreatitis": {
        "variant_id": "variant_id", "chromosome": "chromosome",
        "position": "base_pair_location", "effect_allele": "effect_allele",
        "other_allele": "other_allele", "effect": "beta",
        "standard_error": "standard_error", "p_value": "p_value",
        "eaf": "effect_allele_frequency",
    },
    "pbc": {
        "variant_id": "variant_id", "chromosome": "chromosome",
        "position": "base_pair_location", "effect_allele": "effect_allele",
        "other_allele": "other_allele", "effect": "beta",
        "standard_error": "standard_error", "p_value": "p_value",
    },
    "psc": {
        "variant_id": "SNP", "chromosome": "chr", "position": "pos",
        "effect_allele": "allele_1", "other_allele": "allele_0",
        "effect": "or", "standard_error": "se", "p_value": "p",
        "eaf": "freq_1", "info": "mmm_var_info_nonmissing",
    },
    "hepatocellular_carcinoma": {
        "variant_id": "variant_id", "chromosome": "chromosome",
        "position": "base_pair_location", "effect_allele": "effect_allele",
        "other_allele": "other_allele", "effect": "beta",
        "standard_error": "standard_error", "p_value": "p_value",
        "eaf": "effect_allele_frequency", "sample_size": "n",
    },
}
EFFECT_KIND = {"gallstones": "odds_ratio", "psc": "odds_ratio"}


def utc_now():
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def open_text(path):
    if path.endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace", newline="")
    return open(path, "rt", encoding="utf-8", errors="replace", newline="")


def is_missing(value):
    return value.strip() in MISSING


def as_float(value):
    try:
        result = float(value.strip())
    except (TypeError, ValueError):
        return None
    return result if math.isfinite(result) else None


def chromosome_number(value):
    text = value.strip().upper().removeprefix("CHR")
    aliases = {"X": 23, "Y": 24, "M": 25, "MT": 25}
    if text in aliases:
        return aliases[text]
    try:
        number = int(text)
    except ValueError:
        return None
    return number if 1 <= number <= 25 else None


def quantile(values, probability):
    if not values:
        return "NA"
    ordered = sorted(values)
    position = probability * (len(ordered) - 1)
    lower = int(math.floor(position))
    upper = int(math.ceil(position))
    if lower == upper:
        return format_number(ordered[lower])
    value = ordered[lower] + (ordered[upper] - ordered[lower]) * (position - lower)
    return format_number(value)


def format_number(value):
    if value is None:
        return "NA"
    if isinstance(value, int):
        return str(value)
    return f"{value:.10g}"


def sampled_row(row_number, seed):
    # Deterministic approximately 0.4% row sample; capped per numeric field below.
    mixed = (row_number * 1103515245 + seed) & 0xFFFFFFFF
    return mixed % 1000003 < 4000


def new_profile(source_column):
    return {
        "source_column": source_column or "NA", "present": bool(source_column),
        "nonmissing": 0, "missing": 0, "invalid": 0, "minimum": None,
        "maximum": None, "sample": [], "sample_values": set(),
    }


def update_numeric(profile, value, valid, take_sample):
    if is_missing(value):
        profile["missing"] += 1
        return None
    number = as_float(value)
    if number is None or not valid(number):
        profile["invalid"] += 1
        return None
    profile["nonmissing"] += 1
    profile["minimum"] = number if profile["minimum"] is None else min(profile["minimum"], number)
    profile["maximum"] = number if profile["maximum"] is None else max(profile["maximum"], number)
    if take_sample and len(profile["sample"]) < 100000:
        profile["sample"].append(number)
        if len(profile["sample_values"]) < 10001:
            profile["sample_values"].add(number)
    return number


def update_text(profile, value, valid, take_sample=False):
    text = value.strip()
    if text in MISSING:
        profile["missing"] += 1
        return None
    if not valid(text):
        profile["invalid"] += 1
        return None
    profile["nonmissing"] += 1
    if take_sample and len(profile["sample_values"]) < 10001:
        profile["sample_values"].add(text)
    return text


def read_header(handle, delimiter):
    comments = []
    for line in handle:
        stripped = line.rstrip("\r\n")
        if not stripped:
            continue
        if delimiter == "whitespace" and stripped.startswith("##"):
            comments.append(stripped)
            continue
        if delimiter == "whitespace":
            return stripped.lstrip("#").split(), comments
        return stripped.split("\t"), comments
    raise ValueError("No header line found")


def metadata_rows(project_root):
    with open(os.path.join(project_root, "metadata", "download_manifest.tsv"), newline="") as handle:
        downloads = list(csv.DictReader(handle, delimiter="\t"))
    with open(os.path.join(project_root, "metadata", "file_access_manifest.tsv"), newline="") as handle:
        access = {(r["trait_id"], r["catalog_accession"]): r for r in csv.DictReader(handle, delimiter="\t")}
    with open(os.path.join(project_root, "metadata", "dataset_manifest.tsv"), newline="") as handle:
        datasets = list(csv.DictReader(handle, delimiter="\t"))
    selected = {
        (r["trait_id"], r["catalog_accession"]): r for r in datasets
        if r.get("selected_for_step3", "").lower() == "true"
    }
    jobs = []
    for row in downloads:
        key = (row["trait_id"], row["catalog_accession"])
        if key not in access or key not in selected:
            raise ValueError(f"Missing frozen metadata for {key}")
        arow = access[key]
        drow = selected[key]
        path = os.path.join(project_root, row["local_path"])
        jobs.append({
            "project_root": project_root, "trait_id": row["trait_id"],
            "accession": row["catalog_accession"], "path": path,
            "relative_path": row["local_path"], "delimiter": arow["delimiter"],
            "expected_rows": int(arow["variant_count_reported"]),
            "original_build": arow["original_build"], "original_format": arow["original_format"],
            "sample_size_source": arow["sample_size_source"], "ancestry": drow["ancestry"],
            "catalog_total_n": drow["total_n"], "cases": drow["cases"],
            "controls": drow["controls"], "seed": 20260812,
        })
    return jobs


def audit_one(job):
    started = time.time()
    trait = job["trait_id"]
    mapping = FIELD_MAPS[trait]
    profiles = {field: new_profile(mapping.get(field)) for field in CANONICAL_FIELDS}
    metrics = {
        "trait_id": trait, "catalog_accession": job["accession"],
        "local_path": job["relative_path"], "file_size_bytes": os.path.getsize(job["path"]),
        "compression": "gzip" if job["path"].endswith(".gz") else "plain",
        "delimiter": job["delimiter"], "original_build": job["original_build"],
        "ancestry": job["ancestry"], "catalog_total_n": job["catalog_total_n"],
        "cases": job["cases"], "controls": job["controls"],
        "expected_rows": job["expected_rows"], "observed_rows": 0,
        "empty_lines": 0, "malformed_rows": 0, "comment_lines": 0,
        "header_column_count": 0, "coordinate_order_decreases": 0,
        "adjacent_repeated_variant_ids": 0, "adjacent_duplicate_variant_keys": 0,
        "adjacent_duplicate_positions": 0,
        "same_allele_rows": 0, "palindromic_snp_rows": 0, "indel_rows": 0,
        "nonautosomal_rows": 0, "position_out_of_grch37_range": 0, "p_zero_rows": 0,
        "genome_wide_significant_rows": 0, "z_p_sample_n": 0,
        "z_p_gross_discordant_sample_n": 0, "lambda_gc_sample_n": 0,
        "z_p_info_ge_0_8_sample_n": 0, "z_p_info_ge_0_8_gross_discordant_sample_n": 0,
        "lambda_gc_estimate": "NA", "lambda_gc_from_p_sample_n": 0,
        "lambda_gc_from_p_estimate": "NA", "error": "NA",
    }
    chi_square_sample = []
    p_chi_square_sample = []
    previous_variant = None
    previous_identifier = None
    previous_position = None
    previous_coordinate = None

    with open_text(job["path"]) as handle:
        header, comments = read_header(handle, job["delimiter"])
        metrics["comment_lines"] = len(comments)
        metrics["header_column_count"] = len(header)
        metrics["header"] = ";".join(header)
        indices = {name: idx for idx, name in enumerate(header)}
        missing_columns = [source for source in mapping.values() if source not in indices]
        metrics["missing_mapped_columns"] = ";".join(missing_columns) if missing_columns else "NA"
        if missing_columns:
            raise ValueError("Missing mapped columns: " + ",".join(missing_columns))
        index = {field: indices[source] for field, source in mapping.items()}

        for row_number, line in enumerate(handle, 1):
            stripped = line.rstrip("\r\n")
            if not stripped:
                metrics["empty_lines"] += 1
                continue
            values = stripped.split() if job["delimiter"] == "whitespace" else stripped.split("\t")
            metrics["observed_rows"] += 1
            if len(values) != len(header):
                metrics["malformed_rows"] += 1
                continue
            take_sample = sampled_row(row_number, job["seed"])

            chrom_text = values[index["chromosome"]]
            chrom = chromosome_number(chrom_text)
            update_text(profiles["chromosome"], chrom_text, lambda x: chromosome_number(x) is not None)
            if chrom is not None and chrom > 22:
                metrics["nonautosomal_rows"] += 1
            pos = update_numeric(profiles["position"], values[index["position"]], lambda x: x > 0 and x.is_integer(), take_sample)
            pos_int = int(pos) if pos is not None else None
            if chrom is not None and pos_int is not None and pos_int > CHROMOSOME_LENGTHS_GRCH37[chrom]:
                metrics["position_out_of_grch37_range"] += 1

            ea = update_text(profiles["effect_allele"], values[index["effect_allele"]], lambda x: re.fullmatch(r"[ACGT]+", x.upper()) is not None)
            oa = update_text(profiles["other_allele"], values[index["other_allele"]], lambda x: re.fullmatch(r"[ACGT]+", x.upper()) is not None)
            if ea is not None and oa is not None:
                ea, oa = ea.upper(), oa.upper()
                metrics["same_allele_rows"] += int(ea == oa)
                metrics["indel_rows"] += int(len(ea) != 1 or len(oa) != 1)
                metrics["palindromic_snp_rows"] += int(len(ea) == len(oa) == 1 and {ea, oa} in ({"A", "T"}, {"C", "G"}))

            variant = update_text(profiles["variant_id"], values[index["variant_id"]], lambda x: re.fullmatch(r"rs\d+", x) is not None)
            effect_kind = EFFECT_KIND.get(trait, "beta")
            effect = update_numeric(profiles["effect"], values[index["effect"]], (lambda x: x > 0) if effect_kind == "odds_ratio" else (lambda x: True), take_sample)
            se = update_numeric(profiles["standard_error"], values[index["standard_error"]], lambda x: x > 0, take_sample)
            pvalue = update_numeric(profiles["p_value"], values[index["p_value"]], lambda x: 0 <= x <= 1, take_sample)
            if pvalue is not None:
                metrics["p_zero_rows"] += int(pvalue == 0)
                metrics["genome_wide_significant_rows"] += int(pvalue < 5e-8)
            if "eaf" in index:
                update_numeric(profiles["eaf"], values[index["eaf"]], lambda x: 0 <= x <= 1, take_sample)
            info = None
            if "info" in index:
                info = update_numeric(profiles["info"], values[index["info"]], lambda x: 0 <= x <= 1.05, take_sample)
            if "sample_size" in index:
                update_numeric(profiles["sample_size"], values[index["sample_size"]], lambda x: x > 0 and x.is_integer(), take_sample)

            coordinate = (chrom, pos_int) if chrom is not None and pos_int is not None else None
            position_key = coordinate
            variant_key = f"{chrom}:{pos_int}:{ea}:{oa}" if coordinate and ea and oa else variant
            if variant is not None and variant == previous_identifier:
                metrics["adjacent_repeated_variant_ids"] += 1
            if variant_key is not None and variant_key == previous_variant:
                metrics["adjacent_duplicate_variant_keys"] += 1
            if position_key is not None and position_key == previous_position:
                metrics["adjacent_duplicate_positions"] += 1
            if coordinate is not None and previous_coordinate is not None and coordinate < previous_coordinate:
                metrics["coordinate_order_decreases"] += 1
            previous_variant = variant_key
            previous_identifier = variant
            previous_position = position_key
            previous_coordinate = coordinate

            if take_sample and effect is not None and se is not None and len(chi_square_sample) < 100000:
                signed_effect = math.log(effect) if effect_kind == "odds_ratio" else effect
                zscore = signed_effect / se
                chi2 = zscore * zscore
                chi_square_sample.append(chi2)
                if pvalue is not None and pvalue > 0:
                    p_from_z = max(math.erfc(abs(zscore) / math.sqrt(2.0)), 1e-323)
                    metrics["z_p_sample_n"] += 1
                    if abs(math.log10(pvalue) - math.log10(p_from_z)) > 0.5:
                        metrics["z_p_gross_discordant_sample_n"] += 1
                    if info is not None and info >= 0.8:
                        metrics["z_p_info_ge_0_8_sample_n"] += 1
                        if abs(math.log10(pvalue) - math.log10(p_from_z)) > 0.5:
                            metrics["z_p_info_ge_0_8_gross_discordant_sample_n"] += 1
            if take_sample and pvalue is not None and 0 < pvalue < 1 and len(p_chi_square_sample) < 100000:
                p_zscore = STANDARD_NORMAL.inv_cdf(1.0 - max(pvalue / 2.0, 1e-16))
                p_chi_square_sample.append(p_zscore * p_zscore)

    metrics["row_count_delta"] = metrics["observed_rows"] - metrics["expected_rows"]
    if chi_square_sample:
        metrics["lambda_gc_sample_n"] = len(chi_square_sample)
        metrics["lambda_gc_estimate"] = format_number(statistics.median(chi_square_sample) / 0.4549364231)
    if p_chi_square_sample:
        metrics["lambda_gc_from_p_sample_n"] = len(p_chi_square_sample)
        metrics["lambda_gc_from_p_estimate"] = format_number(statistics.median(p_chi_square_sample) / 0.4549364231)
    metrics["elapsed_seconds"] = format_number(time.time() - started)
    metrics["profiles"] = profiles
    metrics["build_evidence"] = "CONFIRMED_HEADER_B37" if trait == "psc" else "CONFIRMED_CATALOG_GRCH37"
    critical_missing = sum(profiles[f]["missing"] for f in ("chromosome", "position", "effect_allele", "other_allele", "effect", "standard_error", "p_value"))
    critical_invalid = sum(profiles[f]["invalid"] for f in ("chromosome", "position", "effect_allele", "other_allele", "effect", "standard_error", "p_value"))
    metrics["critical_missing_values"] = critical_missing
    metrics["critical_invalid_values"] = critical_invalid
    metrics["catalog_count_status"] = "MATCH" if metrics["row_count_delta"] == 0 else "METADATA_DISCREPANCY"
    structural_fail = metrics["malformed_rows"] > 0 or bool(metrics["missing_mapped_columns"] != "NA")
    metrics["structural_status"] = "FAIL" if structural_fail else "PASS"
    critical_rate = (critical_missing + critical_invalid) / max(metrics["observed_rows"] * 7, 1)
    metrics["critical_value_issue_rate"] = format_number(critical_rate)
    metrics["scientific_qc_status"] = "STOP" if structural_fail or critical_rate > 0.10 else ("CONDITIONAL" if critical_rate > 0.01 else "PASS")
    return metrics


def safe_audit(job):
    try:
        return audit_one(job)
    except Exception as error:
        return {
            "trait_id": job["trait_id"], "catalog_accession": job["accession"],
            "local_path": job["relative_path"], "error": f"{type(error).__name__}: {error}",
            "structural_status": "FAIL", "scientific_qc_status": "STOP", "profiles": {},
        }


def profile_rows(result):
    rows = []
    total = result.get("observed_rows", 0)
    for field in CANONICAL_FIELDS:
        profile = result.get("profiles", {}).get(field, new_profile(None))
        sample = profile.get("sample", [])
        distinct = profile.get("sample_values", set())
        missing = profile.get("missing", 0) if profile.get("present") else total
        rows.append({
            "trait_id": result["trait_id"], "catalog_accession": result["catalog_accession"],
            "canonical_field": field, "source_column": profile.get("source_column", "NA"),
            "present": str(profile.get("present", False)).lower(), "rows": total,
            "nonmissing": profile.get("nonmissing", 0), "missing": missing,
            "missing_rate": format_number(missing / max(total, 1)),
            "invalid": profile.get("invalid", 0), "invalid_rate": format_number(profile.get("invalid", 0) / max(total, 1)),
            "min": format_number(profile.get("minimum")), "q01_sample": quantile(sample, 0.01),
            "median_sample": quantile(sample, 0.5), "q99_sample": quantile(sample, 0.99),
            "max": format_number(profile.get("maximum")), "numeric_sample_n": len(sample),
            "distinct_in_sample": ">10000" if len(distinct) > 10000 else len(distinct),
        })
    return rows


def eligibility_rows(result):
    trait = result["trait_id"]
    base_fail = result.get("structural_status") != "PASS" or result.get("scientific_qc_status") == "STOP"
    rows = []
    for method in ("LDSC", "MAGMA", "TWAS"):
        decision, scope, reasons, remediation = "GO", "primary", [], []
        if base_fail:
            decision, scope = "STOP", "none"
            reasons.append("File-level structural or critical-value QC failed")
            remediation.append("Resolve the file-level QC failure before downstream analysis")
        elif trait == "chronic_pancreatitis":
            decision, scope = "STOP", "primary"
            reasons.append("Released summary statistics combine European and East Asian ancestry")
            remediation.append("Use an ancestry-specific GWAS or a separately justified ancestry-matched exploratory strategy")
        elif trait == "gallstones":
            decision = "CONDITIONAL" if method == "TWAS" else "GO"
            reasons.append("Provenance audit identifies the file as the 377000-person UK Biobank discovery GWAS")
            reasons.append("Published UKB lead odds ratios and P-values are reproduced; raw standard errors are not fully concordant")
            if method == "TWAS":
                remediation.append("Use MetaXcan's P-plus-OR route or a validated derived signed-Z column; do not use raw standard errors")
                remediation.append("Validate the P=0 numeric floor and model-SNP recovery before TWAS")
            elif method == "LDSC":
                remediation.append("Use P with OR direction, N-cas=28627 and N-con=348373; filter INFO >= 0.8 and HapMap3/MAF")
                remediation.append("Replace exported P=0 values with the frozen numeric floor during harmonisation")
            else:
                remediation.append("Use P with N=377000; filter INFO >= 0.8 and replace exported P=0 values with the frozen numeric floor")
        elif trait == "pbc":
            decision = "CONDITIONAL"
            reasons.append("EAF and INFO are absent")
            remediation.append("Remove unresolved strand-ambiguous SNPs; document that INFO filtering cannot be repeated")
        elif trait == "psc":
            decision = "CONDITIONAL"
            reasons.append("Custom whitespace/comment parsing and nonstandard INFO field are required")
            remediation.append("Apply the PSC-specific parser and prespecified INFO threshold")
        elif trait == "hepatocellular_carcinoma":
            decision, scope = "CONDITIONAL", "malignant_extension"
            reasons.append("HCC is a conditional malignant extension with per-variant sample size")
            remediation.append("Retain only if its method-specific QC gate passes; repeat analyses without HCC")

        if not base_fail and result.get("position_out_of_grch37_range", 0) > 0:
            decision = "STOP"
            reasons.append("Coordinates exceed GRCh37 chromosome bounds")
            remediation.append("Resolve genome-build or coordinate errors")
        variant_profile = result.get("profiles", {}).get("variant_id", {})
        identifier_issue_rate = (variant_profile.get("missing", 0) + variant_profile.get("invalid", 0)) / max(result.get("observed_rows", 1), 1)
        if not base_fail and identifier_issue_rate > 0.10:
            if decision == "GO":
                decision = "CONDITIONAL"
            reasons.append("More than 10% of variant identifiers are missing or invalid")
            remediation.append("Recover rsIDs from GRCh37 coordinates and alleles using the frozen reference panel")
        if method == "TWAS" and trait in {"pbc", "psc"} and decision != "STOP":
            reasons.append("Allele/model compatibility must pass the later TWAS checkpoint")
        if method == "LDSC" and decision != "STOP":
            reasons.append("Final eligibility still requires h2 Z >= 4 and >=200,000 matched HapMap3 SNPs")
        rows.append({
            "trait_id": trait, "catalog_accession": result["catalog_accession"],
            "method": method, "decision": decision, "scope": scope,
            "reasons": "; ".join(dict.fromkeys(reasons)) if reasons else "File-level QC passed",
            "required_remediation_or_next_gate": "; ".join(dict.fromkeys(remediation)) if remediation else "Proceed to harmonisation checkpoint",
        })
    return rows


def write_tsv(path, rows, fieldnames):
    temporary = path + ".part"
    with open(temporary, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t", extrasaction="ignore", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    os.replace(temporary, path)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("project_root", nargs="?", default=os.path.abspath(os.path.join(os.path.dirname(__file__), "..")))
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--self-test", action="store_true")
    args = parser.parse_args()
    if args.self_test:
        assert chromosome_number("chr22") == 22
        assert chromosome_number("X") == 23
        assert as_float("1e-8") == 1e-8
        assert as_float("NA") is None
        print("self_test=pass")
        return 0

    root = os.path.abspath(args.project_root)
    jobs = metadata_rows(root)
    for job in jobs:
        if not os.path.isfile(job["path"]):
            raise FileNotFoundError(job["path"])
    output_dir = os.path.join(root, "results", "qc")
    log_dir = os.path.join(root, "logs")
    os.makedirs(output_dir, exist_ok=True)
    os.makedirs(log_dir, exist_ok=True)
    started = utc_now()
    print(f"{started}\tQC_START\tfiles={len(jobs)}\tworkers={args.workers}", flush=True)
    results = []
    if args.workers == 1:
        for job in jobs:
            result = safe_audit(job)
            results.append(result)
            print(f"{utc_now()}\tQC_FILE_COMPLETE\t{result['trait_id']}\t{result.get('observed_rows', 0)}\t{result.get('structural_status')}\t{result.get('error')}", flush=True)
    else:
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            futures = {pool.submit(safe_audit, job): job for job in jobs}
            for future in as_completed(futures):
                result = future.result()
                results.append(result)
                print(f"{utc_now()}\tQC_FILE_COMPLETE\t{result['trait_id']}\t{result.get('observed_rows', 0)}\t{result.get('structural_status')}\t{result.get('error')}", flush=True)
    order = {job["trait_id"]: i for i, job in enumerate(jobs)}
    results.sort(key=lambda x: order[x["trait_id"]])

    file_fields = [
        "trait_id", "catalog_accession", "local_path", "file_size_bytes", "compression", "delimiter",
        "header_column_count", "comment_lines", "expected_rows", "observed_rows", "row_count_delta",
        "catalog_count_status", "empty_lines", "malformed_rows", "missing_mapped_columns", "original_build", "build_evidence",
        "ancestry", "catalog_total_n", "cases", "controls", "critical_missing_values",
        "critical_invalid_values", "critical_value_issue_rate", "nonautosomal_rows", "position_out_of_grch37_range",
        "same_allele_rows", "palindromic_snp_rows", "indel_rows", "p_zero_rows",
        "genome_wide_significant_rows", "coordinate_order_decreases", "adjacent_repeated_variant_ids", "adjacent_duplicate_variant_keys",
        "adjacent_duplicate_positions", "lambda_gc_sample_n", "lambda_gc_estimate",
        "lambda_gc_from_p_sample_n", "lambda_gc_from_p_estimate", "z_p_sample_n",
        "z_p_gross_discordant_sample_n", "z_p_info_ge_0_8_sample_n",
        "z_p_info_ge_0_8_gross_discordant_sample_n", "structural_status", "scientific_qc_status", "elapsed_seconds",
        "error", "header",
    ]
    write_tsv(os.path.join(output_dir, "gwas_file_qc.tsv"), results, file_fields)
    profiles = [row for result in results for row in profile_rows(result)]
    profile_fields = list(profiles[0].keys()) if profiles else []
    write_tsv(os.path.join(output_dir, "gwas_column_profiles.tsv"), profiles, profile_fields)
    eligibility = [row for result in results for row in eligibility_rows(result)]
    eligibility_fields = list(eligibility[0].keys()) if eligibility else []
    write_tsv(os.path.join(output_dir, "method_eligibility.tsv"), eligibility, eligibility_fields)
    run_metadata = {
        "started_at_utc": started, "completed_at_utc": utc_now(), "project_root": root,
        "python": sys.version.replace("\n", " "), "platform": platform.platform(),
        "workers": args.workers, "omp_num_threads": os.environ.get("OMP_NUM_THREADS", "unset"),
        "mkl_num_threads": os.environ.get("MKL_NUM_THREADS", "unset"),
        "openblas_num_threads": os.environ.get("OPENBLAS_NUM_THREADS", "unset"),
        "numexpr_num_threads": os.environ.get("NUMEXPR_NUM_THREADS", "unset"),
        "seed": 20260812, "input_files": len(jobs),
    }
    with open(os.path.join(output_dir, "qc_run_metadata.json.part"), "w") as handle:
        json.dump(run_metadata, handle, indent=2, sort_keys=True)
        handle.write("\n")
    os.replace(os.path.join(output_dir, "qc_run_metadata.json.part"), os.path.join(output_dir, "qc_run_metadata.json"))
    failures = sum(result.get("structural_status") != "PASS" for result in results)
    print(f"{utc_now()}\tQC_COMPLETE\tstructural_failures={failures}\toutput={output_dir}", flush=True)
    return 1 if failures else 0


if __name__ == "__main__":
    raise SystemExit(main())
