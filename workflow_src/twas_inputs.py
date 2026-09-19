#!/usr/bin/env python3
"""Create allele-aligned, signed-Z GWAS inputs for calibrated S-PrediXcan."""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import io
import math
import os
import sqlite3
import statistics
import tempfile
from collections import Counter, defaultdict
from pathlib import Path

from scipy.stats import norm


ROOT = Path(__file__).resolve().parents[1]
TRAITS = ROOT / "config" / "locus_traits.tsv"
REF_FREQ = ROOT / "data_processed" / "twas" / "reference" / "1000G_EUR_GRCh37.frq"
EXPECTED_HEADER = ["SNP", "CHR", "BP", "A1", "A2", "BETA", "SE", "P", "EAF", "INFO", "N"]
BASES = frozenset("ACGT")
COMPLEMENT = str.maketrans("ACGT", "TGCA")


def arguments() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--trait", required=True, help="trait_id from config/locus_traits.tsv")
    parser.add_argument("--input-path", type=Path, help="Optional canonical GWAS input override")
    parser.add_argument("--model-db", action="append", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--qc-output", required=True, type=Path)
    parser.add_argument("--eaf-tolerance", type=float, default=0.15)
    parser.add_argument("--eaf-margin", type=float, default=0.05)
    parser.add_argument(
        "--trusted-forward-strand",
        action="store_true",
        help="Accept palindromic allele order only when the input is independently documented as forward-strand harmonised",
    )
    parser.add_argument("--skip-gene-recovery", action="store_true")
    parser.add_argument("--overwrite", action="store_true")
    return parser.parse_args()


def read_trait(trait_id: str) -> dict[str, str]:
    with TRAITS.open(newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    matches = [row for row in rows if row["trait_id"] == trait_id]
    if len(matches) != 1:
        raise ValueError(f"Expected one trait row for {trait_id}; found {len(matches)}")
    return matches[0]


def complement(allele: str) -> str:
    return allele.translate(COMPLEMENT)


def is_palindromic(a1: str, a2: str) -> bool:
    return frozenset((a1, a2)) in (frozenset(("A", "T")), frozenset(("C", "G")))


def load_models(paths: list[Path], collect_gene_recovery: bool) -> tuple[dict[str, set[frozenset[str]]], dict[str, set[str]], dict[str, int], dict[str, float]]:
    snp_pairs: dict[str, set[frozenset[str]]] = defaultdict(set)
    snp_genes: dict[str, set[str]] = defaultdict(set)
    gene_sizes: dict[str, int] = Counter()
    model_stats = Counter()
    for path in paths:
        if not path.is_file() or path.stat().st_size == 0:
            raise FileNotFoundError(f"Missing or empty model database: {path}")
        with sqlite3.connect(path) as connection:
            table_names = {row[0] for row in connection.execute("select name from sqlite_master where type='table'")}
            if not {"weights", "extra"}.issubset(table_names):
                raise ValueError(f"Model lacks weights/extra tables: {path}")
            extra_columns = {row[1] for row in connection.execute("pragma table_info(extra)")}
            if "phi" not in extra_columns:
                raise ValueError(f"Model lacks phi calibration column: {path}")
            model_stats["extra_rows"] += connection.execute("select count(*) from extra").fetchone()[0]
            model_stats["phi_nonnull"] += connection.execute("select count(*) from extra where phi is not null").fetchone()[0]
            model_stats["phi_negative"] += connection.execute("select count(*) from extra where phi < 0").fetchone()[0]
            model_stats["model_gene_count"] += connection.execute("select count(distinct gene) from weights").fetchone()[0]
            seen_gene_snp: set[tuple[str, str]] = set()
            for gene, rsid, ref, eff in connection.execute(
                "select gene, rsid, upper(ref_allele), upper(eff_allele) from weights"
            ):
                if not rsid or not ref or not eff:
                    continue
                ref, eff = str(ref), str(eff)
                if ref not in BASES or eff not in BASES or ref == eff:
                    continue
                gene_key = f"{path.stem}|{gene}"
                snp_pairs[str(rsid)].add(frozenset((ref, eff)))
                if collect_gene_recovery:
                    snp_genes[str(rsid)].add(gene_key)
                    key = (gene_key, str(rsid))
                    if key not in seen_gene_snp:
                        gene_sizes[gene_key] += 1
                        seen_gene_snp.add(key)
    if not snp_pairs or model_stats["model_gene_count"] == 0:
        raise ValueError("No usable model weights were found")
    return snp_pairs, snp_genes, dict(gene_sizes), dict(model_stats)


def load_reference(model_snps: set[str]) -> dict[str, tuple[str, str, float]]:
    if not REF_FREQ.is_file() or REF_FREQ.stat().st_size == 0:
        raise FileNotFoundError(f"Missing reference frequency file: {REF_FREQ}")
    reference: dict[str, tuple[str, str, float]] = {}
    with REF_FREQ.open() as handle:
        header = handle.readline().split()
        expected = ["CHR", "SNP", "A1", "A2", "MAF", "NCHROBS"]
        if header != expected:
            raise ValueError(f"Unexpected reference frequency header: {header}")
        for line in handle:
            chrom, rsid, a1, a2, maf, _ = line.split()
            if rsid not in model_snps:
                continue
            maf_value = float(maf)
            if a1 in BASES and a2 in BASES and a1 != a2 and 0 <= maf_value <= 0.5:
                reference[rsid] = (a1, a2, maf_value)
    return reference


def align_to_forward(
    a1: str,
    a2: str,
    eaf: float | None,
    reference: tuple[str, str, float] | None,
    model_pairs: set[frozenset[str]],
    tolerance: float,
    margin: float,
    trusted_forward_strand: bool = False,
) -> tuple[str, str, str] | None:
    pair = frozenset((a1, a2))
    complement_pair = frozenset((complement(a1), complement(a2)))
    if trusted_forward_strand and is_palindromic(a1, a2):
        return (a1, a2, "trusted_palindromic_forward") if pair in model_pairs else None
    if reference is not None:
        ref_a1, ref_a2, maf = reference
        ref_pair = frozenset((ref_a1, ref_a2))
        direct = pair == ref_pair
        reverse = complement_pair == ref_pair
        if direct and reverse:
            if eaf is None:
                return None
            direct_expected = maf if a1 == ref_a1 else 1.0 - maf
            comp_a1 = complement(a1)
            reverse_expected = maf if comp_a1 == ref_a1 else 1.0 - maf
            direct_diff = abs(eaf - direct_expected)
            reverse_diff = abs(eaf - reverse_expected)
            if min(direct_diff, reverse_diff) > tolerance or abs(direct_diff - reverse_diff) < margin:
                return None
            if reverse_diff < direct_diff:
                a1, a2 = complement(a1), complement(a2)
                status = "palindromic_complement"
            else:
                status = "palindromic_direct"
        elif direct:
            status = "direct"
        elif reverse:
            a1, a2 = complement(a1), complement(a2)
            status = "complement"
        else:
            return None
    else:
        direct = pair in model_pairs
        reverse = complement_pair in model_pairs
        if direct and reverse:
            return None
        if direct:
            status = "direct_no_reference"
        elif reverse:
            a1, a2 = complement(a1), complement(a2)
            status = "complement_no_reference"
        else:
            return None
    if frozenset((a1, a2)) not in model_pairs:
        return None
    return a1, a2, status


def weighted_median(counter: Counter[int]) -> int | None:
    if not counter:
        return None
    target = (sum(counter.values()) - 1) // 2
    cumulative = 0
    for value in sorted(counter):
        cumulative += counter[value]
        if cumulative > target:
            return value
    raise AssertionError("weighted median failed")


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def write_qc(path: Path, row: dict[str, object]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile("w", newline="", dir=path.parent, delete=False, prefix=f".{path.name}.") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(row), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerow(row)
        temporary = Path(handle.name)
    os.replace(temporary, path)


def main() -> None:
    args = arguments()
    args.output = args.output if args.output.is_absolute() else ROOT / args.output
    args.qc_output = args.qc_output if args.qc_output.is_absolute() else ROOT / args.qc_output
    if args.output.exists() and not args.overwrite:
        raise FileExistsError(f"Output exists; use --overwrite to replace it: {args.output}")
    trait = read_trait(args.trait)
    input_path = args.input_path or Path(trait["input_path"])
    input_path = input_path if input_path.is_absolute() else ROOT / input_path
    if not input_path.is_file() or input_path.stat().st_size == 0:
        raise FileNotFoundError(f"Missing or empty harmonised GWAS: {input_path}")
    model_paths = [path if path.is_absolute() else ROOT / path for path in args.model_db]
    model_pairs, snp_genes, gene_sizes, model_stats = load_models(model_paths, not args.skip_gene_recovery)
    reference = load_reference(set(model_pairs))

    counts = Counter()
    matched_snps: set[str] = set()
    seen_model_rsids: set[str] = set()
    gene_matched: dict[str, set[str]] = defaultdict(set)
    n_values: Counter[int] = Counter()
    z_pairs: list[tuple[float, float]] = []
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile("wb", dir=args.output.parent, delete=False, prefix=f".{args.output.name}.") as raw_out:
        temporary = Path(raw_out.name)
        with gzip.GzipFile(filename="", mode="wb", fileobj=raw_out, mtime=0) as gzip_out, \
                io.TextIOWrapper(gzip_out, newline="") as output_handle, \
                gzip.open(input_path, "rt", newline="") as input_handle:
            reader = csv.DictReader(input_handle, delimiter="\t")
            if reader.fieldnames != EXPECTED_HEADER:
                raise ValueError(f"Unexpected GWAS header in {input_path}: {reader.fieldnames}")
            writer = csv.writer(output_handle, delimiter="\t", lineterminator="\n")
            writer.writerow(["SNP", "A1", "A2", "Z"])
            for row in reader:
                counts["source_rows"] += 1
                rsid = row["SNP"]
                if rsid not in model_pairs:
                    continue
                counts["model_rsid_overlap"] += 1
                if rsid in seen_model_rsids:
                    counts["duplicate_model_rsid_dropped"] += 1
                    continue
                seen_model_rsids.add(rsid)
                try:
                    a1, a2 = row["A1"].upper(), row["A2"].upper()
                    beta = float(row["BETA"])
                    pvalue = float(row["P"])
                    eaf = None if row["EAF"] == "NA" else float(row["EAF"])
                    n_value = int(round(float(row["N"])))
                except (TypeError, ValueError):
                    counts["invalid_numeric_or_allele"] += 1
                    continue
                if a1 not in BASES or a2 not in BASES or a1 == a2 or not math.isfinite(beta):
                    counts["invalid_numeric_or_allele"] += 1
                    continue
                if not (0 < pvalue <= 1) or n_value <= 0 or (eaf is not None and not 0 <= eaf <= 1):
                    counts["invalid_numeric_or_allele"] += 1
                    continue
                aligned = align_to_forward(
                    a1,
                    a2,
                    eaf,
                    reference.get(rsid),
                    model_pairs[rsid],
                    args.eaf_tolerance,
                    args.eaf_margin,
                    args.trusted_forward_strand,
                )
                if aligned is None:
                    if is_palindromic(a1, a2):
                        counts["palindromic_ambiguous_dropped"] += 1
                    else:
                        counts["allele_incompatible_dropped"] += 1
                    continue
                aligned_a1, aligned_a2, status = aligned
                counts[f"orientation_{status}"] += 1
                if beta == 0:
                    if pvalue < 0.999999:
                        counts["zero_beta_inconsistent_dropped"] += 1
                        continue
                    zscore = 0.0
                else:
                    zscore = float(norm.isf(pvalue / 2.0)) * (1.0 if beta > 0 else -1.0)
                if not math.isfinite(zscore):
                    counts["nonfinite_z_dropped"] += 1
                    continue
                writer.writerow([rsid, aligned_a1, aligned_a2, f"{zscore:.12g}"])
                counts["retained_rows"] += 1
                matched_snps.add(rsid)
                n_values[n_value] += 1
                if not args.skip_gene_recovery:
                    for gene in snp_genes[rsid]:
                        gene_matched[gene].add(rsid)
                if row["SE"] != "NA":
                    try:
                        se = float(row["SE"])
                    except ValueError:
                        se = math.nan
                    if math.isfinite(se) and se > 0:
                        z_pairs.append((zscore, beta / se))
    os.replace(temporary, args.output)
    with gzip.open(args.output, "rb") as handle:
        while handle.read(1024 * 1024):
            pass

    model_gene_count = model_stats["model_gene_count"]
    recovered_gene_count = len(gene_matched) if not args.skip_gene_recovery else None
    gene_fractions = (
        [len(gene_matched.get(gene, set())) / size for gene, size in gene_sizes.items()]
        if not args.skip_gene_recovery else []
    )
    if len(z_pairs) >= 2:
        z_p, z_se = zip(*z_pairs)
        z_correlation = statistics.correlation(z_p, z_se)
        sign_discordant = sum((a > 0) != (b > 0) for a, b in z_pairs if a != 0 and b != 0)
    else:
        z_correlation = math.nan
        sign_discordant = 0
    model_snp_count = len(model_pairs)
    compatible_fraction = len(matched_snps) / model_snp_count
    gene_recovered_fraction = recovered_gene_count / model_gene_count if recovered_gene_count is not None else None
    phi_extra_fraction = model_stats["phi_nonnull"] / model_stats["extra_rows"]
    phi_fraction = model_stats["phi_nonnull"] / model_gene_count
    decision = "GO" if (
        compatible_fraction >= 0.70
        and (gene_recovered_fraction is None or gene_recovered_fraction >= 0.95)
        and phi_fraction >= 0.99
        and model_stats["phi_negative"] == 0
        and (not z_pairs or z_correlation >= 0.95)
    ) else "STOP"
    qc_row: dict[str, object] = {
        "trait_id": args.trait,
        "analysis_scope": trait["analysis_scope"],
        "model_count": len(model_paths),
        "model_files": ";".join(path.name for path in model_paths),
        "model_unique_snps": model_snp_count,
        "model_genes": model_gene_count,
        "model_extra_rows": model_stats["extra_rows"],
        "model_phi_nonnull": model_stats["phi_nonnull"],
        "model_phi_fraction": f"{phi_fraction:.8g}",
        "model_extra_phi_completeness": f"{phi_extra_fraction:.8g}",
        "model_phi_negative": model_stats["phi_negative"],
        "reference_model_snps": len(reference),
        "source_rows": counts["source_rows"],
        "model_rsid_overlap_rows": counts["model_rsid_overlap"],
        "retained_unique_snps": len(matched_snps),
        "model_snp_recovery_fraction": f"{compatible_fraction:.8g}",
        "recovered_genes": "NA" if recovered_gene_count is None else recovered_gene_count,
        "gene_recovery_fraction": "NA" if gene_recovered_fraction is None else f"{gene_recovered_fraction:.8g}",
        "median_gene_snp_recovery_fraction": "NA" if not gene_fractions else f"{statistics.median(gene_fractions):.8g}",
        "orientation_direct": counts["orientation_direct"],
        "orientation_complement": counts["orientation_complement"],
        "orientation_palindromic_direct": counts["orientation_palindromic_direct"],
        "orientation_palindromic_complement": counts["orientation_palindromic_complement"],
        "orientation_trusted_palindromic_forward": counts["orientation_trusted_palindromic_forward"],
        "orientation_direct_no_reference": counts["orientation_direct_no_reference"],
        "orientation_complement_no_reference": counts["orientation_complement_no_reference"],
        "palindromic_ambiguous_dropped": counts["palindromic_ambiguous_dropped"],
        "allele_incompatible_dropped": counts["allele_incompatible_dropped"],
        "duplicate_model_rsid_dropped": counts["duplicate_model_rsid_dropped"],
        "invalid_numeric_or_allele": counts["invalid_numeric_or_allele"],
        "zero_beta_inconsistent_dropped": counts["zero_beta_inconsistent_dropped"],
        "nonfinite_z_dropped": counts["nonfinite_z_dropped"],
        "matched_n_min": min(n_values) if n_values else "NA",
        "matched_n_median": weighted_median(n_values) or "NA",
        "matched_n_max": max(n_values) if n_values else "NA",
        "beta_se_z_comparison_n": len(z_pairs),
        "beta_se_vs_p_signed_z_correlation": "NA" if math.isnan(z_correlation) else f"{z_correlation:.8g}",
        "beta_se_vs_p_sign_discordant": sign_discordant,
        "eaf_tolerance": args.eaf_tolerance,
        "eaf_margin": args.eaf_margin,
        "trusted_forward_strand": args.trusted_forward_strand,
        "source_input_path": str(input_path.relative_to(ROOT)),
        "output_path": str(args.output.relative_to(ROOT)),
        "output_sha256": sha256(args.output),
        "decision": decision,
    }
    write_qc(args.qc_output, qc_row)
    print("\t".join(str(qc_row[key]) for key in ("trait_id", "retained_unique_snps", "model_snp_recovery_fraction", "gene_recovery_fraction", "model_phi_fraction", "decision")))


if __name__ == "__main__":
    main()
