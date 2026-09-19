#!/usr/bin/env python3
"""Parse LDSC genetic-correlation logs and create validated result matrices."""

from __future__ import annotations

import csv
import hashlib
import json
import math
import os
import re
import tempfile
from datetime import datetime, timezone
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
RG_DIR = ROOT / "results" / "ldsc" / "rg"
QC_DIR = ROOT / "results" / "qc"
TRAITS = ["cirrhosis", "gallstones", "acute_pancreatitis", "pbc", "psc"]
BATCHES = [
    "cirrhosis_vs_remaining",
    "gallstones_vs_remaining",
    "acute_pancreatitis_vs_remaining",
    "pbc_vs_psc",
]
EXPECTED_PAIRS = {frozenset((TRAITS[i], TRAITS[j])) for i in range(5) for j in range(i + 1, 5)}


def trait_from_path(value: str) -> str:
    name = Path(value).name
    suffix = ".sumstats.gz"
    if not name.endswith(suffix):
        raise ValueError(f"Unexpected LDSC path: {value}")
    return name[: -len(suffix)]


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def write_tsv_atomic(path: Path, rows: list[dict], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(
        "w", newline="", dir=path.parent, delete=False, prefix=f".{path.name}."
    ) as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
        temporary = Path(handle.name)
    os.replace(temporary, path)


def write_json_atomic(path: Path, payload: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(
        "w", dir=path.parent, delete=False, prefix=f".{path.name}."
    ) as handle:
        json.dump(payload, handle, indent=2, sort_keys=True)
        handle.write("\n")
        temporary = Path(handle.name)
    os.replace(temporary, path)


def bh_adjust(p_values: list[float]) -> list[float]:
    count = len(p_values)
    order = sorted(range(count), key=p_values.__getitem__)
    adjusted = [1.0] * count
    running = 1.0
    for rank_index in range(count - 1, -1, -1):
        original_index = order[rank_index]
        rank = rank_index + 1
        running = min(running, p_values[original_index] * count / rank)
        adjusted[original_index] = min(1.0, running)
    return adjusted


def parse_log(batch: str) -> tuple[list[dict], dict]:
    path = RG_DIR / f"{batch}.log"
    if not path.is_file() or path.stat().st_size == 0:
        raise FileNotFoundError(f"Missing or empty log: {path}")
    text = path.read_text()
    if "Analysis finished" not in text:
        raise ValueError(f"Incomplete LDSC run: {path}")
    errors = len(re.findall(r"ERROR computing rg|Traceback", text, re.IGNORECASE))
    warnings = len(re.findall(r"\bWARNING\b", text, re.IGNORECASE))
    valid_counts = [int(value) for value in re.findall(r"(\d+) SNPs with valid alleles\.", text)]
    marker = "Summary of Genetic Correlation Results"
    if marker not in text:
        raise ValueError(f"Missing summary table: {path}")
    summary = text.split(marker, 1)[1]
    lines = summary.splitlines()
    header_index = next(i for i, line in enumerate(lines) if line.split()[:4] == ["p1", "p2", "rg", "se"])
    rows = []
    for line in lines[header_index + 1 :]:
        fields = line.split()
        if not fields or fields[0] == "Analysis":
            break
        if len(fields) != 12:
            raise ValueError(f"Unexpected summary row in {path}: {line}")
        p1, p2 = trait_from_path(fields[0]), trait_from_path(fields[1])
        values = [float(value) for value in fields[2:]]
        rows.append(
            {
                "trait_1": p1,
                "trait_2": p2,
                "rg": values[0],
                "rg_se": values[1],
                "rg_z": values[2],
                "p_raw": values[3],
                "h2_trait_2": values[4],
                "h2_trait_2_se": values[5],
                "h2_trait_2_intercept": values[6],
                "h2_trait_2_intercept_se": values[7],
                "gcov_intercept": values[8],
                "gcov_intercept_se": values[9],
                "batch": batch,
            }
        )
    if len(rows) != len(valid_counts):
        raise ValueError(f"Pair/count mismatch in {path}: {len(rows)} rows vs {len(valid_counts)} counts")
    for row, matched in zip(rows, valid_counts):
        row["matched_regression_snps"] = matched
    manifest = {
        "batch": batch,
        "log_path": str(path.relative_to(ROOT)),
        "log_bytes": path.stat().st_size,
        "log_sha256": sha256(path),
        "pair_count": len(rows),
        "warning_count": warnings,
        "error_count": errors,
        "analysis_finished": "PASS",
    }
    return rows, manifest


def update_method_eligibility() -> None:
    path = QC_DIR / "method_eligibility.tsv"
    with path.open(newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    for row in rows:
        if row["method"] == "LDSC" and row["trait_id"] in TRAITS and row["decision"] == "GO":
            row["required_remediation_or_next_gate"] = (
                "Primary pairwise LDSC genetic correlation completed; use pair-specific QC before interpretation"
            )
    write_tsv_atomic(path, rows, list(rows[0]))


def main() -> None:
    parsed, manifests = [], []
    for batch in BATCHES:
        rows, manifest = parse_log(batch)
        parsed.extend(rows)
        manifests.append(manifest)

    found_pairs = [frozenset((row["trait_1"], row["trait_2"])) for row in parsed]
    if len(parsed) != 10 or len(set(found_pairs)) != 10 or set(found_pairs) != EXPECTED_PAIRS:
        raise ValueError("LDSC output does not contain exactly the ten expected unique pairs")

    q_values = bh_adjust([row["p_raw"] for row in parsed])
    for row, q_value in zip(parsed, q_values):
        row["ci_95_lower"] = row["rg"] - 1.96 * row["rg_se"]
        row["ci_95_upper"] = row["rg"] + 1.96 * row["rg_se"]
        row["p_bonferroni"] = min(1.0, row["p_raw"] * 10)
        row["q_bh"] = q_value
        row["gcov_intercept_z"] = row["gcov_intercept"] / row["gcov_intercept_se"]
        fatal = []
        if row["matched_regression_snps"] < 200_000:
            fatal.append("matched_snps_below_200k")
        if not all(math.isfinite(row[key]) for key in ("rg", "rg_se", "p_raw")) or row["rg_se"] <= 0:
            fatal.append("nonfinite_or_nonpositive_se")
        if row["ci_95_upper"] < -1 or row["ci_95_lower"] > 1:
            fatal.append("ci_does_not_intersect_feasible_range")

        flags = []
        if abs(row["rg"]) > 1:
            flags.append("point_estimate_outside_feasible_range")
        if (row["ci_95_upper"] - row["ci_95_lower"]) > 1:
            flags.append("wide_ci_over_1")
        if "pbc" in (row["trait_1"], row["trait_2"]):
            flags.append("pbc_possible_gc_correction")
        if "psc" in (row["trait_1"], row["trait_2"]):
            flags.append("psc_h2_z_near_threshold")
        if abs(row["gcov_intercept_z"]) >= 2:
            flags.append("nonzero_gcov_intercept_possible_overlap_or_correlated_bias")
        row["quality_status"] = "EXCLUDE" if fatal else "USABLE"
        row["fatal_reasons"] = ";".join(fatal) if fatal else "none"
        row["diagnostic_flags"] = ";".join(flags) if flags else "none"
        row["bonferroni_significant"] = str(row["p_bonferroni"] < 0.05).lower()
        row["fdr_significant"] = str(row["q_bh"] < 0.05).lower()
        if row["p_bonferroni"] < 0.05:
            row["result_class"] = "significant_positive" if row["rg"] > 0 else "significant_negative"
        else:
            row["result_class"] = "not_significant"

    order = {trait: i for i, trait in enumerate(TRAITS)}
    parsed.sort(key=lambda row: (order[row["trait_1"]], order[row["trait_2"]]))
    output_fields = [
        "trait_1", "trait_2", "rg", "rg_se", "rg_z", "p_raw", "ci_95_lower", "ci_95_upper",
        "p_bonferroni", "q_bh", "bonferroni_significant", "fdr_significant", "result_class",
        "matched_regression_snps", "gcov_intercept", "gcov_intercept_se", "gcov_intercept_z",
        "h2_trait_2", "h2_trait_2_se", "h2_trait_2_intercept", "h2_trait_2_intercept_se",
        "quality_status", "fatal_reasons", "diagnostic_flags", "batch",
    ]
    formatted = []
    for row in parsed:
        formatted.append({key: f"{row[key]:.8g}" if isinstance(row[key], float) else row[key] for key in output_fields})
    write_tsv_atomic(RG_DIR / "genetic_correlation_results.tsv", formatted, output_fields)
    write_tsv_atomic(QC_DIR / "ldsc_rg_pair_qc.tsv", formatted, output_fields)
    write_tsv_atomic(ROOT / "metadata" / "ldsc_rg_log_manifest.tsv", manifests, list(manifests[0]))

    matrices = {
        "rg_matrix.tsv": ("rg", "1"),
        "p_raw_matrix.tsv": ("p_raw", "NA"),
        "p_bonferroni_matrix.tsv": ("p_bonferroni", "NA"),
        "q_bh_matrix.tsv": ("q_bh", "NA"),
    }
    pair_lookup = {frozenset((row["trait_1"], row["trait_2"])): row for row in parsed}
    for filename, (field, diagonal) in matrices.items():
        rows = []
        for trait_1 in TRAITS:
            matrix_row = {"trait_id": trait_1}
            for trait_2 in TRAITS:
                if trait_1 == trait_2:
                    matrix_row[trait_2] = diagonal
                else:
                    matrix_row[trait_2] = f"{pair_lookup[frozenset((trait_1, trait_2))][field]:.8g}"
            rows.append(matrix_row)
        write_tsv_atomic(RG_DIR / filename, rows, ["trait_id", *TRAITS])

    significant = [
        [row["trait_1"], row["trait_2"]]
        for row in parsed
        if row["p_bonferroni"] < 0.05 and row["quality_status"] == "USABLE"
    ]
    metadata = {
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "primary_traits": TRAITS,
        "expected_pair_count": 10,
        "observed_unique_pair_count": len(parsed),
        "usable_pair_count": sum(row["quality_status"] == "USABLE" for row in parsed),
        "excluded_pair_count": sum(row["quality_status"] == "EXCLUDE" for row in parsed),
        "bonferroni_family_size": 10,
        "bonferroni_raw_alpha": 0.005,
        "bonferroni_significant_pair_count": len(significant),
        "bonferroni_significant_pairs": significant,
        "bh_fdr_threshold": 0.05,
        "bh_significant_pair_count": sum(row["q_bh"] < 0.05 for row in parsed),
        "intercepts": "unconstrained",
        "random_seed": "not_applicable",
        "thread_budget": 1,
        "genetic_correlation_is_not_causation": True,
        "clustering_eligible": all(row["quality_status"] == "USABLE" for row in parsed),
    }
    write_json_atomic(QC_DIR / "ldsc_rg_run_metadata.json", metadata)
    update_method_eligibility()

    # Results this step is responsible for. The clustering order, the heatmaps and the
    # software manifest came from the plotting stage, which is not part of this release,
    # so they are no longer required here.
    output_paths = [
        RG_DIR / "genetic_correlation_results.tsv",
        RG_DIR / "rg_matrix.tsv",
        RG_DIR / "p_raw_matrix.tsv",
        RG_DIR / "p_bonferroni_matrix.tsv",
        RG_DIR / "q_bh_matrix.tsv",
        QC_DIR / "ldsc_rg_pair_qc.tsv",
        QC_DIR / "ldsc_rg_run_metadata.json",
    ]
    missing = [str(path) for path in output_paths if not path.is_file() or path.stat().st_size == 0]
    if missing:
        raise FileNotFoundError(f"Cannot build output manifest; missing files: {missing}")
    output_manifest = [
        {
            "path": str(path.relative_to(ROOT)),
            "bytes": path.stat().st_size,
            "sha256": sha256(path),
        }
        for path in output_paths
    ]
    write_tsv_atomic(
        ROOT / "metadata" / "ldsc_rg_output_manifest.tsv",
        output_manifest,
        ["path", "bytes", "sha256"],
    )


if __name__ == "__main__":
    main()
