#!/usr/bin/env python3
"""Run GTEx v8 MAGMA tissue gene-property analysis with a TWAS overlay."""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import math
import os
import platform
import re
import subprocess
import sys
import tempfile
import time
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path


CORE_TRAITS = (
    "masld_proxy",
    "cirrhosis",
    "gallstones",
    "acute_pancreatitis",
    "pbc",
    "psc",
)
HCC_TRAIT = "hepatocellular_carcinoma"
TRAIT_ORDER = CORE_TRAITS + (HCC_TRAIT,)
DISPLAY_NAMES = {
    "masld_proxy": "MASLD proxy",
    "cirrhosis": "Cirrhosis",
    "gallstones": "Gallstones",
    "acute_pancreatitis": "Acute pancreatitis",
    "pbc": "PBC",
    "psc": "PSC",
    HCC_TRAIT: "HCC extension",
}
SCENARIOS = ("mhc_inclusive", "non_mhc")
EXPECTED_GTEX_GENES = 56200
EXPECTED_TISSUES = 54
MIN_MAPPING_RATE = 0.95
EXPRESSION_MIN_TPM = 1.0
TPM_WINSOR_CAP = 50.0
FDR_THRESHOLD = 0.05
GTEX_URL = (
    "https://storage.googleapis.com/adult-gtex/bulk-gex/v8/rna-seq/"
    "GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_median_tpm.gct.gz"
)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--project-root", type=Path, default=Path("."))
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=Path("results/tissue_enrichment/gtex_v8_magma_twas"),
    )
    return parser.parse_args()


def utc_now() -> str:
    return datetime.now(timezone.utc).isoformat()


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def read_tsv(path: Path) -> list[dict[str, str]]:
    if not path.is_file():
        raise ValueError(f"Missing input: {path}")
    with path.open(newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    if not rows:
        raise ValueError(f"No rows in input: {path}")
    return rows


def write_tsv(path: Path, rows: list[dict], columns: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=columns, delimiter="\t", extrasaction="ignore"
        )
        writer.writeheader()
        writer.writerows(rows)


def fmt(value: object) -> str:
    if value is None:
        return "NA"
    if isinstance(value, bool):
        return "Yes" if value else "No"
    if isinstance(value, float):
        if math.isnan(value):
            return "NA"
        if math.isinf(value):
            return "Inf" if value > 0 else "-Inf"
        return f"{value:.12g}"
    return str(value)


def bh_adjust(values: list[float]) -> list[float]:
    order = sorted(range(len(values)), key=values.__getitem__)
    adjusted = [1.0] * len(values)
    running = 1.0
    total = len(values)
    for rank_index in range(total - 1, -1, -1):
        index = order[rank_index]
        rank = rank_index + 1
        running = min(running, values[index] * total / rank)
        adjusted[index] = min(1.0, running)
    return adjusted


def clean_tissue_name(raw: str) -> str:
    value = raw.replace(" - ", "_")
    value = value.replace("(", "").replace(")", "")
    value = re.sub(r"[ /]+", "_", value)
    value = re.sub(r"_+", "_", value)
    return value.strip("_")


def self_test() -> None:
    assert bh_adjust([0.01, 0.04, 0.03]) == [0.03, 0.04, 0.04]
    assert clean_tissue_name("Adipose - Visceral (Omentum)") == "Adipose_Visceral_Omentum"
    assert math.isclose(math.log2(min(100.0, TPM_WINSOR_CAP) + 1), math.log2(51))


def inspect_gtex(path: Path) -> tuple[list[str], list[str], Counter[str]]:
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        version = handle.readline().strip()
        dimensions = handle.readline().strip().split("\t")
        header = handle.readline().rstrip("\n").split("\t")
        if version != "#1.2" or dimensions != [str(EXPECTED_GTEX_GENES), str(EXPECTED_TISSUES)]:
            raise ValueError(f"Unexpected GTEx GCT header: {version}, {dimensions}")
        if header[:2] != ["Name", "Description"] or len(header) - 2 != EXPECTED_TISSUES:
            raise ValueError("Unexpected GTEx GCT columns")
        tissue_raw = header[2:]
        tissue_clean = [clean_tissue_name(value) for value in tissue_raw]
        if len(set(tissue_clean)) != EXPECTED_TISSUES:
            raise ValueError("GTEx tissue names are not unique after normalization")
        counts: Counter[str] = Counter()
        rows = 0
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) != len(header):
                raise ValueError(f"Malformed GTEx row {rows + 1}")
            counts[fields[1].strip().upper()] += 1
            rows += 1
    if rows != EXPECTED_GTEX_GENES:
        raise ValueError(f"Unexpected GTEx row count: {rows}")
    return tissue_raw, tissue_clean, counts


def load_gtex_expression(
    path: Path, symbol_counts: Counter[str], wanted_symbols: set[str]
) -> tuple[list[str], dict[str, list[float]], set[str]]:
    expression: dict[str, list[float]] = {}
    eligible: set[str] = set()
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        handle.readline()
        handle.readline()
        header = handle.readline().rstrip("\n").split("\t")
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            symbol = fields[1].strip().upper()
            if symbol not in wanted_symbols or symbol_counts[symbol] != 1:
                continue
            values = [float(value) for value in fields[2:]]
            if any(not math.isfinite(value) or value < 0 for value in values):
                raise ValueError(f"Invalid GTEx expression value for {symbol}")
            expression[symbol] = values
            if max(values) > EXPRESSION_MIN_TPM:
                eligible.add(symbol)
    return header[2:], expression, eligible


def parse_magma_output(path: Path) -> list[dict[str, str]]:
    header: list[str] | None = None
    rows: list[dict[str, str]] = []
    with path.open(encoding="utf-8") as handle:
        for line in handle:
            fields = line.strip().split()
            if not fields:
                continue
            if fields[0] == "VARIABLE":
                header = fields
                continue
            if header is None or len(fields) < len(header):
                continue
            row = dict(zip(header, fields[: len(header)]))
            if row.get("TYPE") == "COVAR":
                rows.append(row)
    if len(rows) != EXPECTED_TISSUES:
        raise ValueError(f"Expected {EXPECTED_TISSUES} MAGMA tissue rows in {path}, found {len(rows)}")
    return rows


def main() -> int:
    self_test()
    args = parse_args()
    started = time.monotonic()
    started_utc = utc_now()
    root = args.project_root.resolve()
    output_dir = args.output_dir if args.output_dir.is_absolute() else root / args.output_dir
    if output_dir.exists():
        raise ValueError("Refusing to overwrite existing tissue-enrichment outputs")

    paths = {
        "gtex": root / "data_raw/reference/gtex_v8/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_median_tpm.gct.gz",
        "magma_summary": root / "results/magma/summary/all_gene_results_primary.tsv",
        "twas_all": root / "results/twas_integrated/summary/globally_significant_gene_tissue.tsv",
        "twas_tissue": root / "results/twas_integrated/summary/tissue_summary.tsv",
        "magma": root / "software/magma/v1.10/magma",
    }
    for path in paths.values():
        if not path.is_file():
            raise ValueError(f"Missing input: {path}")
    gene_raw = {
        trait: root / f"results/magma/gene/primary_10kb/{trait}.genes.raw"
        for trait in TRAIT_ORDER
    }
    for path in gene_raw.values():
        if not path.is_file():
            raise ValueError(f"Missing MAGMA gene result: {path}")

    magma_rows = read_tsv(paths["magma_summary"])
    by_trait: dict[str, dict[str, dict[str, str]]] = defaultdict(dict)
    id_to_symbol: dict[str, str] = {}
    id_to_mhc: dict[str, str] = {}
    for row in magma_rows:
        trait = row["trait_id"]
        if trait not in TRAIT_ORDER:
            continue
        gene_id = row["gene_id"]
        symbol = row["gene_symbol"].strip().upper()
        if gene_id in id_to_symbol and id_to_symbol[gene_id] != symbol:
            raise ValueError(f"Conflicting symbols for Entrez ID {gene_id}")
        id_to_symbol[gene_id] = symbol
        id_to_mhc[gene_id] = row["MHC"]
        by_trait[trait][gene_id] = row
    if set(by_trait) != set(TRAIT_ORDER):
        raise ValueError(f"Missing MAGMA traits: {set(TRAIT_ORDER) - set(by_trait)}")
    symbol_to_id: dict[str, str] = {}
    for gene_id, symbol in id_to_symbol.items():
        if symbol in symbol_to_id and symbol_to_id[symbol] != gene_id:
            raise ValueError(f"MAGMA symbol maps to multiple IDs: {symbol}")
        symbol_to_id[symbol] = gene_id

    tissue_raw, tissue_clean, gtex_symbol_counts = inspect_gtex(paths["gtex"])
    _, expression, eligible_symbols = load_gtex_expression(
        paths["gtex"], gtex_symbol_counts, set(symbol_to_id)
    )
    tissue_ids = [f"T{index:02d}" for index in range(1, EXPECTED_TISSUES + 1)]

    mapping_metrics: dict[str, dict[str, float | int]] = {}
    for trait in TRAIT_ORDER:
        genes = by_trait[trait]
        mapped = {
            gene_id
            for gene_id in genes
            if gtex_symbol_counts[id_to_symbol[gene_id]] == 1
        }
        eligible = {gene_id for gene_id in mapped if id_to_symbol[gene_id] in eligible_symbols}
        mapping_metrics[trait] = {
            "magma_genes": len(genes),
            "exact_unique_gtex_symbol_matches": len(mapped),
            "identifier_mapping_rate": len(mapped) / len(genes),
            "expression_eligible_genes": len(eligible),
            "expression_eligibility_rate": len(eligible) / len(genes),
        }
        if mapping_metrics[trait]["identifier_mapping_rate"] < MIN_MAPPING_RATE:
            raise ValueError(f"Identifier mapping gate failed: {trait} {mapping_metrics[trait]}")

    output_dir.parent.mkdir(parents=True, exist_ok=True)
    work_dir = Path(tempfile.mkdtemp(prefix=".gtex_v8_magma_twas_", dir=output_dir.parent))
    inputs_dir = work_dir / "inputs"
    magma_dir = work_dir / "magma"
    inputs_dir.mkdir()
    magma_dir.mkdir()

    tissue_metadata_rows = [
        {
            "tissue_id": tissue_id,
            "gtex_tissue_name": raw,
            "canonical_tissue_name": clean,
            "tissue_order": index,
        }
        for index, (tissue_id, raw, clean) in enumerate(
            zip(tissue_ids, tissue_raw, tissue_clean), start=1
        )
    ]
    write_tsv(
        inputs_dir / "gtex_v8_tissue_metadata.tsv",
        tissue_metadata_rows,
        list(tissue_metadata_rows[0]),
    )

    mapping_rows: list[dict[str, str]] = []
    covariate_rows: list[dict[str, str]] = []
    for gene_id in sorted(id_to_symbol, key=int):
        symbol = id_to_symbol[gene_id]
        count = gtex_symbol_counts[symbol]
        if count == 1:
            status = "exact_unique_symbol"
        elif count > 1:
            status = "ambiguous_duplicate_symbol"
        else:
            status = "absent_from_gtex"
        expression_eligible = status == "exact_unique_symbol" and symbol in eligible_symbols
        mapping_rows.append(
            {
                "gene_id_entrez": gene_id,
                "gene_symbol": symbol,
                "gtex_symbol_row_count": count,
                "mapping_status": status,
                "expression_eligible_tpm_gt_1_in_any_tissue": fmt(expression_eligible),
                "mhc": id_to_mhc[gene_id],
            }
        )
        if not expression_eligible:
            continue
        transformed = [math.log2(min(value, TPM_WINSOR_CAP) + 1.0) for value in expression[symbol]]
        row = {"GENE": gene_id}
        row.update({tissue_id: fmt(value) for tissue_id, value in zip(tissue_ids, transformed)})
        row["Average"] = fmt(sum(transformed) / len(transformed))
        covariate_rows.append(row)
    covariate_path = inputs_dir / "gtex_v8_median_tpm_magma_gene_covariates.tsv"
    write_tsv(covariate_path, covariate_rows, ["GENE"] + tissue_ids + ["Average"])
    write_tsv(
        inputs_dir / "gene_identifier_mapping_qc.tsv",
        mapping_rows,
        list(mapping_rows[0]),
    )
    mhc_exclude_path = inputs_dir / "mhc_gene_ids.txt"
    mhc_exclude_path.write_text(
        "\n".join(sorted((gene_id for gene_id, value in id_to_mhc.items() if value == "Yes"), key=int))
        + "\n",
        encoding="utf-8",
    )

    raw_results: list[dict] = []
    commands: list[list[str]] = []
    for scenario in SCENARIOS:
        scenario_dir = magma_dir / scenario
        scenario_dir.mkdir()
        for trait in TRAIT_ORDER:
            prefix = scenario_dir / trait
            command = [
                str(paths["magma"]),
                "--gene-results",
                str(gene_raw[trait]),
                "--gene-covar",
                str(covariate_path),
                "--model",
                "direction-covar=greater",
                "condition-hide=Average",
            ]
            if scenario == "non_mhc":
                command.extend(["--settings", f"gene-exclude={mhc_exclude_path}"])
            command.extend(["--out", str(prefix)])
            commands.append(command)
            completed = subprocess.run(
                command,
                cwd=root,
                env={**os.environ, "OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1"},
                capture_output=True,
                text=True,
            )
            (prefix.with_suffix(".stdout.log")).write_text(completed.stdout, encoding="utf-8")
            (prefix.with_suffix(".stderr.log")).write_text(completed.stderr, encoding="utf-8")
            if completed.returncode != 0:
                raise RuntimeError(
                    f"MAGMA failed for {scenario}/{trait}; work directory retained at {work_dir}"
                )
            parsed = parse_magma_output(prefix.with_suffix(".gsa.out"))
            by_tissue_id = {row["VARIABLE"]: row for row in parsed}
            if set(by_tissue_id) != set(tissue_ids):
                raise ValueError(f"Unexpected MAGMA tissue IDs for {scenario}/{trait}")
            for metadata in tissue_metadata_rows:
                row = by_tissue_id[metadata["tissue_id"]]
                raw_results.append(
                    {
                        "scenario": scenario,
                        "trait_id": trait,
                        "trait_label": DISPLAY_NAMES[trait],
                        "analysis_scope": "core" if trait in CORE_TRAITS else "malignant_extension",
                        **metadata,
                        "ngenes": int(row["NGENES"]),
                        "beta": float(row["BETA"]),
                        "beta_std": float(row["BETA_STD"]),
                        "se": float(row["SE"]),
                        "p_value": float(row["P"]),
                    }
                )

    for scenario in SCENARIOS:
        core_indices = [
            index
            for index, row in enumerate(raw_results)
            if row["scenario"] == scenario and row["trait_id"] in CORE_TRAITS
        ]
        core_q = bh_adjust([raw_results[index]["p_value"] for index in core_indices])
        for index, q_value in zip(core_indices, core_q):
            raw_results[index]["q_core_bh_324"] = q_value
            raw_results[index]["bonferroni_core_324"] = (
                raw_results[index]["p_value"] < FDR_THRESHOLD / (len(CORE_TRAITS) * EXPECTED_TISSUES)
            )
        extension_indices = [
            index
            for index, row in enumerate(raw_results)
            if row["scenario"] == scenario and row["trait_id"] == HCC_TRAIT
        ]
        extension_q = bh_adjust([raw_results[index]["p_value"] for index in extension_indices])
        for index, q_value in zip(extension_indices, extension_q):
            raw_results[index]["q_extension_bh_54"] = q_value
            raw_results[index]["bonferroni_extension_54"] = (
                raw_results[index]["p_value"] < FDR_THRESHOLD / EXPECTED_TISSUES
            )
    for scenario in SCENARIOS:
        for trait in TRAIT_ORDER:
            indices = [
                index
                for index, row in enumerate(raw_results)
                if row["scenario"] == scenario and row["trait_id"] == trait
            ]
            q_values = bh_adjust([raw_results[index]["p_value"] for index in indices])
            for index, q_value in zip(indices, q_values):
                raw_results[index]["q_trait_bh_54"] = q_value
                if trait in CORE_TRAITS:
                    raw_results[index]["primary_q_value"] = raw_results[index]["q_core_bh_324"]
                    raw_results[index]["primary_fdr_significant"] = (
                        raw_results[index]["q_core_bh_324"] < FDR_THRESHOLD
                    )
                    raw_results[index]["stringent_bonferroni_significant"] = raw_results[index][
                        "bonferroni_core_324"
                    ]
                else:
                    raw_results[index]["primary_q_value"] = raw_results[index]["q_extension_bh_54"]
                    raw_results[index]["primary_fdr_significant"] = (
                        raw_results[index]["q_extension_bh_54"] < FDR_THRESHOLD
                    )
                    raw_results[index]["stringent_bonferroni_significant"] = raw_results[index][
                        "bonferroni_extension_54"
                    ]

    magma_by_key = {
        (row["scenario"], row["trait_id"], row["tissue_id"]): row for row in raw_results
    }
    twas_summary_rows = read_tsv(paths["twas_tissue"])
    twas_significant_rows = read_tsv(paths["twas_all"])
    twas_summary = {
        (row["trait_id"], row["tissue"]): row for row in twas_summary_rows
    }
    twas_hits: dict[tuple[str, str], list[dict[str, str]]] = defaultdict(list)
    for row in twas_significant_rows:
        if row["trait_id"] in TRAIT_ORDER and row["global_bonferroni_significant"] == "True":
            twas_hits[(row["trait_id"], row["tissue"])].append(row)

    integrated_rows: list[dict] = []
    twas_rows: list[dict] = []
    for trait in TRAIT_ORDER:
        for metadata in tissue_metadata_rows:
            tissue = metadata["canonical_tissue_name"]
            summary = twas_summary.get((trait, tissue))
            hits = twas_hits.get((trait, tissue), [])
            if trait == "pbc":
                twas_status = "no_valid_twas_dataset"
                tests = None
                association_hits = None
                unique_genes = None
                rate = None
                gene_names = "NA"
            elif summary is None:
                twas_status = "no_prediction_models"
                tests = 0
                association_hits = 0
                unique_genes = 0
                rate = None
                gene_names = "NA"
            else:
                twas_status = "tested"
                tests = int(summary["tests"])
                association_hits = len(hits)
                genes = sorted({row["gene_name"] for row in hits})
                unique_genes = len(genes)
                rate = association_hits / tests * 10000 if tests else None
                gene_names = ";".join(genes) or "NA"
            twas_row = {
                "trait_id": trait,
                "trait_label": DISPLAY_NAMES[trait],
                "analysis_scope": "core" if trait in CORE_TRAITS else "malignant_extension",
                **metadata,
                "twas_coverage_status": twas_status,
                "tested_gene_tissue_models": tests,
                "global_bonferroni_association_hits": association_hits,
                "global_bonferroni_unique_genes": unique_genes,
                "association_hits_per_10000_models": rate,
                "global_bonferroni_gene_names": gene_names,
            }
            twas_rows.append(twas_row)
            inclusive = magma_by_key[("mhc_inclusive", trait, metadata["tissue_id"])]
            non_mhc = magma_by_key[("non_mhc", trait, metadata["tissue_id"])]
            if inclusive["primary_fdr_significant"] and non_mhc["primary_fdr_significant"]:
                mhc_class = "MHC_robust"
            elif inclusive["primary_fdr_significant"]:
                mhc_class = "MHC_sensitive"
            elif non_mhc["primary_fdr_significant"]:
                mhc_class = "non_MHC_specific"
            else:
                mhc_class = "not_significant"
            if twas_status != "tested":
                concordance = "not_assessable"
            elif inclusive["primary_fdr_significant"] and unique_genes and unique_genes > 0:
                concordance = "MAGMA_TWAS_concordant"
            elif inclusive["primary_fdr_significant"]:
                concordance = "MAGMA_only"
            elif unique_genes and unique_genes > 0:
                concordance = "TWAS_only"
            else:
                concordance = "neither"
            integrated_rows.append(
                {
                    "trait_id": trait,
                    "trait_label": DISPLAY_NAMES[trait],
                    "analysis_scope": "core" if trait in CORE_TRAITS else "malignant_extension",
                    **metadata,
                    "inclusive_ngenes": inclusive["ngenes"],
                    "inclusive_beta": inclusive["beta"],
                    "inclusive_beta_std": inclusive["beta_std"],
                    "inclusive_p_value": inclusive["p_value"],
                    "inclusive_primary_q_value": inclusive["primary_q_value"],
                    "inclusive_primary_fdr_significant": inclusive["primary_fdr_significant"],
                    "inclusive_stringent_bonferroni_significant": inclusive[
                        "stringent_bonferroni_significant"
                    ],
                    "non_mhc_ngenes": non_mhc["ngenes"],
                    "non_mhc_beta": non_mhc["beta"],
                    "non_mhc_beta_std": non_mhc["beta_std"],
                    "non_mhc_p_value": non_mhc["p_value"],
                    "non_mhc_primary_q_value": non_mhc["primary_q_value"],
                    "non_mhc_primary_fdr_significant": non_mhc["primary_fdr_significant"],
                    "non_mhc_stringent_bonferroni_significant": non_mhc[
                        "stringent_bonferroni_significant"
                    ],
                    "mhc_sensitivity_class": mhc_class,
                    **{
                        key: value
                        for key, value in twas_row.items()
                        if key
                        not in {
                            "trait_id", "trait_label", "analysis_scope", "tissue_id",
                            "gtex_tissue_name", "canonical_tissue_name", "tissue_order",
                        }
                    },
                    "cross_method_concordance": concordance,
                }
            )

    shared_rows: list[dict] = []
    for metadata in tissue_metadata_rows:
        subset = [
            row
            for row in integrated_rows
            if row["tissue_id"] == metadata["tissue_id"] and row["trait_id"] in CORE_TRAITS
        ]
        inclusive_traits = [row["trait_id"] for row in subset if row["inclusive_primary_fdr_significant"]]
        non_mhc_traits = [row["trait_id"] for row in subset if row["non_mhc_primary_fdr_significant"]]
        twas_traits = [
            row["trait_id"]
            for row in subset
            if isinstance(row["global_bonferroni_unique_genes"], int)
            and row["global_bonferroni_unique_genes"] > 0
        ]
        concordant_traits = [
            row["trait_id"] for row in subset if row["cross_method_concordance"] == "MAGMA_TWAS_concordant"
        ]
        shared_rows.append(
            {
                **metadata,
                "magma_inclusive_significant_core_trait_count": len(inclusive_traits),
                "magma_inclusive_significant_core_traits": ";".join(inclusive_traits) or "NA",
                "magma_non_mhc_significant_core_trait_count": len(non_mhc_traits),
                "magma_non_mhc_significant_core_traits": ";".join(non_mhc_traits) or "NA",
                "shared_magma_tissue_inclusive_ge_2_traits": fmt(len(inclusive_traits) >= 2),
                "shared_magma_tissue_non_mhc_ge_2_traits": fmt(len(non_mhc_traits) >= 2),
                "twas_supported_core_trait_count": len(twas_traits),
                "twas_supported_core_traits": ";".join(twas_traits) or "NA",
                "magma_twas_concordant_core_trait_count": len(concordant_traits),
                "magma_twas_concordant_core_traits": ";".join(concordant_traits) or "NA",
            }
        )

    result_columns = [
        "scenario", "trait_id", "trait_label", "analysis_scope", "tissue_id",
        "gtex_tissue_name", "canonical_tissue_name", "tissue_order", "ngenes",
        "beta", "beta_std", "se", "p_value", "q_trait_bh_54", "q_core_bh_324",
        "q_extension_bh_54", "primary_q_value", "primary_fdr_significant",
        "bonferroni_core_324", "bonferroni_extension_54",
        "stringent_bonferroni_significant",
    ]
    result_output = [{column: fmt(row.get(column)) for column in result_columns} for row in raw_results]
    integrated_output = [{key: fmt(value) for key, value in row.items()} for row in integrated_rows]
    twas_output = [{key: fmt(value) for key, value in row.items()} for row in twas_rows]
    write_tsv(work_dir / "magma_tissue_results.tsv", result_output, result_columns)
    write_tsv(
        work_dir / "integrated_magma_twas_tissue_summary.tsv",
        integrated_output,
        list(integrated_output[0]),
    )
    write_tsv(work_dir / "twas_tissue_overlay.tsv", twas_output, list(twas_output[0]))
    write_tsv(work_dir / "shared_tissues_summary.tsv", shared_rows, list(shared_rows[0]))

    qc_rows = [
        {"check": "self_tests", "trait_id": "all", "scenario": "all", "value": "PASS"},
        {"check": "gtex_gene_rows", "trait_id": "all", "scenario": "all", "value": EXPECTED_GTEX_GENES},
        {"check": "gtex_tissues", "trait_id": "all", "scenario": "all", "value": EXPECTED_TISSUES},
        {"check": "gtex_unique_symbols", "trait_id": "all", "scenario": "all", "value": sum(value == 1 for value in gtex_symbol_counts.values())},
        {"check": "magma_covariate_genes", "trait_id": "all", "scenario": "all", "value": len(covariate_rows)},
    ]
    for trait, metrics in mapping_metrics.items():
        for key, value in metrics.items():
            qc_rows.append({"check": key, "trait_id": trait, "scenario": "all", "value": fmt(value)})
    for scenario in SCENARIOS:
        for trait in TRAIT_ORDER:
            subset = [row for row in raw_results if row["scenario"] == scenario and row["trait_id"] == trait]
            qc_rows.extend(
                [
                    {"check": "tested_tissues", "trait_id": trait, "scenario": scenario, "value": len(subset)},
                    {"check": "primary_fdr_significant_tissues", "trait_id": trait, "scenario": scenario, "value": sum(row["primary_fdr_significant"] for row in subset)},
                    {"check": "stringent_bonferroni_significant_tissues", "trait_id": trait, "scenario": scenario, "value": sum(row["stringent_bonferroni_significant"] for row in subset)},
                ]
            )
    write_tsv(work_dir / "qc_summary.tsv", qc_rows, ["check", "trait_id", "scenario", "value"])

    manifest = {
        "analysis": "HBP GTEx v8 MAGMA tissue gene-property analysis with TWAS overlay",
        "status": "complete",
        "primary_traits": list(CORE_TRAITS),
        "malignant_extension": HCC_TRAIT,
        "method": {
            "magma_model": "One-sided positive gene-property regression, each tissue conditioned on across-tissue Average",
            "expression": "GTEx v8 official median TPM; log2(min(TPM,50)+1); genes retained if median TPM >1 in at least one tissue",
            "fuma_adaptation_note": "Median-TPM adaptation of the documented FUMA winsorization/log-transformation/average-conditioning convention; not FUMA sample-level averaging",
            "magma_internal_covariates": "Default MAGMA corrections and default covariate outlier truncation",
            "primary_multiplicity": "Benjamini-Hochberg FDR across 324 core trait-tissue tests separately for each MHC scenario",
            "stringent_sensitivity": "Bonferroni 0.05/324 for core traits; 0.05/54 for HCC",
            "twas_overlay": "Existing globally Bonferroni-significant S-PrediXcan gene-tissue associations; descriptive only",
            "shared_tissue_definition": "Primary-FDR-significant MAGMA tissue in at least two core diseases",
        },
        "mapping_metrics": mapping_metrics,
        "references": {
            "gtex_url": GTEX_URL,
            "gtex_access_date": datetime.now().date().isoformat(),
            "gtex_sha256": sha256(paths["gtex"]),
            "magma_manual": "software/magma/v1.10/manual_v1.10.pdf",
            "fuma_method_url": "https://fuma.ctglab.nl/tutorial#magma",
        },
        "software": {
            "python": platform.python_version(),
            "magma": "v1.10 (custom)",
        },
        "resources": {
            "job_threads": 1,
            "OMP_NUM_THREADS": os.environ.get("OMP_NUM_THREADS", "unset"),
            "OPENBLAS_NUM_THREADS": os.environ.get("OPENBLAS_NUM_THREADS", "unset"),
            "GPU": "not_used",
        },
        "commands": [" ".join(command) for command in commands],
        "inputs": [
            {"path": str(path.relative_to(root)), "bytes": path.stat().st_size, "sha256": sha256(path)}
            for path in list(paths.values()) + list(gene_raw.values())
        ],
        "scripts": [
            {
                "path": str(Path(__file__).resolve().relative_to(root)),
                "sha256": sha256(Path(__file__).resolve()),
            },
        ],
        "started_utc": started_utc,
        "completed_utc": utc_now(),
        "elapsed_seconds": time.monotonic() - started,
        "limitations": [
            "Tissue gene-property association does not prove that a tissue is causal or the site of disease initiation",
            "GTEx tissues are correlated and bulk-tissue expression does not identify causal cell types",
            "MAGMA tissue analysis and GTEx-based S-PrediXcan are not statistically independent evidence layers",
            "PBC has no valid TWAS result and is coded as not assessable in the TWAS overlay",
            "TWAS signal rates are descriptive and depend on tissue-specific prediction-model coverage",
            "Loss of significance after MHC exclusion is sensitivity evidence, not proof of biological absence",
        ],
    }
    (work_dir / "run_manifest.json").write_text(
        json.dumps(manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )

    work_dir.rename(output_dir)
    output_files = sorted(
        [path for path in output_dir.rglob("*") if path.is_file()],
        key=str,
    )
    output_manifest_rows = []
    for path in output_files:
        row_count: int | str = "NA"
        if path.suffix in {".tsv", ".out"}:
            with path.open(encoding="utf-8", errors="replace") as handle:
                row_count = max(0, sum(1 for _ in handle) - 1)
        output_manifest_rows.append(
            {
                "file": str(path.relative_to(root)),
                "rows_excluding_header": row_count,
                "bytes": path.stat().st_size,
                "sha256": sha256(path),
            }
        )
    write_tsv(
        output_dir / "output_manifest.tsv",
        output_manifest_rows,
        ["file", "rows_excluding_header", "bytes", "sha256"],
    )

    significant = [row for row in integrated_rows if row["inclusive_primary_fdr_significant"]]
    shared = [row for row in shared_rows if row["shared_magma_tissue_inclusive_ge_2_traits"] == "Yes"]
    print(
        f"COMPLETE\tmagma_tests={len(raw_results)}\tinclusive_significant={len(significant)}"
        f"\tshared_tissues={len(shared)}\telapsed_seconds={time.monotonic() - started:.1f}"
    )
    print(f"RESULTS\t{output_dir / 'integrated_magma_twas_tissue_summary.tsv'}")
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except Exception as error:
        print(f"ERROR\t{type(error).__name__}: {error}", file=sys.stderr)
        raise
