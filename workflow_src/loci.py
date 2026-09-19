#!/usr/bin/env python3
"""Locus construction in two stages: clump-level architecture per trait, then the
cross-trait 500-kb proximity clusters that the manuscript reports."""

from __future__ import annotations

import argparse
import csv
import hashlib
import os
import pandas as pd
import tempfile
from collections import defaultdict
from pathlib import Path


MHC_CHR = 6
MHC_START = 25_000_000
MHC_END = 34_000_000


def arguments() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--traits", type=Path, required=True)
    parser.add_argument("--clump-dir", type=Path, required=True)
    parser.add_argument("--gws-dir", type=Path, required=True)
    parser.add_argument("--qc-blocks", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--window-kb", type=int, default=250)
    return parser.parse_args()


def write_tsv(path: Path, fields: list[str], rows: list[dict[str, object]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def read_clumps(path: Path, trait: dict[str, str]) -> list[dict[str, object]]:
    rows = []
    with path.open() as handle:
        header = handle.readline().split()
        expected = ["CHR", "F", "SNP", "BP", "P"]
        if header[:5] != expected:
            raise ValueError(f"Unexpected PLINK clump header in {path}: {header[:5]}")
        for line in handle:
            fields = line.split()
            if not fields:
                continue
            if len(fields) < 12:
                raise ValueError(f"Malformed PLINK clump row in {path}: {line.rstrip()}")
            rows.append({
                "trait_id": trait["trait_id"],
                "label": trait["label"],
                "category": trait["category"],
                "analysis_scope": trait["analysis_scope"],
                "CHR": int(fields[0]),
                "SNP": fields[2],
                "BP": int(fields[3]),
                "P": float(fields[4]),
                "TOTAL": int(fields[5]),
                "SP2": fields[11],
            })
    return rows


def read_gws(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return [
            row for row in csv.DictReader(handle, delimiter="\t")
            if row["eligibility"] == "eligible"
        ]


def initial_interval(lead: dict[str, object], window_bp: int) -> tuple[int, int, bool]:
    start = max(1, int(lead["BP"]) - window_bp)
    end = int(lead["BP"]) + window_bp
    is_mhc = int(lead["CHR"]) == MHC_CHR and start <= MHC_END and end >= MHC_START
    if is_mhc:
        return MHC_START, MHC_END, True
    return start, end, False


def merge_trait_loci(
    trait: dict[str, str],
    leads: list[dict[str, object]],
    gws: list[dict[str, str]],
    window_bp: int,
) -> tuple[list[dict[str, object]], list[dict[str, object]]]:
    intervals = []
    for lead in leads:
        start, end, is_mhc = initial_interval(lead, window_bp)
        intervals.append({"CHR": int(lead["CHR"]), "START": start, "END": end, "is_mhc": is_mhc, "leads": [lead]})
    intervals.sort(key=lambda row: (row["CHR"], row["START"], row["END"]))

    merged = []
    for interval in intervals:
        if merged and interval["CHR"] == merged[-1]["CHR"] and interval["START"] <= merged[-1]["END"]:
            merged[-1]["END"] = max(int(merged[-1]["END"]), int(interval["END"]))
            merged[-1]["is_mhc"] = bool(merged[-1]["is_mhc"] or interval["is_mhc"])
            merged[-1]["leads"].extend(interval["leads"])
        else:
            merged.append(interval)

    loci = []
    lead_membership = []
    for number, locus in enumerate(merged, 1):
        locus_id = f"{trait['trait_id']}_L{number:03d}"
        locus_leads = list(locus["leads"])
        representative = min(locus_leads, key=lambda row: float(row["P"]))
        candidates = [
            row for row in gws
            if int(row["CHR"]) == int(locus["CHR"])
            and int(locus["START"]) <= int(row["BP"]) <= int(locus["END"])
        ]
        gwas_top = min(candidates, key=lambda row: float(row["P"])) if candidates else None
        loci.append({
            "trait_locus_id": locus_id,
            "trait_id": trait["trait_id"],
            "label": trait["label"],
            "category": trait["category"],
            "analysis_scope": trait["analysis_scope"],
            "CHR": locus["CHR"],
            "START": locus["START"],
            "END": locus["END"],
            "MHC": "Yes" if locus["is_mhc"] else "No",
            "clump_lead_count": len(locus_leads),
            "representative_ref_snp": representative["SNP"],
            "representative_ref_bp": representative["BP"],
            "representative_ref_p": f"{float(representative['P']):.12g}",
            "gwas_top_snp": gwas_top["SNP"] if gwas_top else "NA",
            "gwas_top_bp": gwas_top["BP"] if gwas_top else "NA",
            "gwas_top_p": gwas_top["P"] if gwas_top else "NA",
            "gwas_top_reference_status": gwas_top["reference_status"] if gwas_top else "NA",
        })
        for lead in locus_leads:
            lead_membership.append({
                "trait_locus_id": locus_id,
                "trait_id": trait["trait_id"],
                "analysis_scope": trait["analysis_scope"],
                "CHR": lead["CHR"],
                "SNP": lead["SNP"],
                "BP": lead["BP"],
                "P": f"{float(lead['P']):.12g}",
                "TOTAL": lead["TOTAL"],
            })
    return loci, lead_membership


def sharing_class(trait_count: int) -> str:
    if trait_count == 1:
        return "disease_specific"
    if trait_count == 2:
        return "pairwise_shared"
    if trait_count == 3:
        return "multi_disease"
    return "highly_shared"


def build_core_regions(loci: list[dict[str, object]]) -> tuple[list[dict[str, object]], list[dict[str, str]]]:
    core = [row for row in loci if row["analysis_scope"] == "core"]
    core.sort(key=lambda row: (int(row["CHR"]), int(row["START"]), int(row["END"])))
    groups: list[list[dict[str, object]]] = []
    for locus in core:
        if groups and int(locus["CHR"]) == int(groups[-1][0]["CHR"]) and int(locus["START"]) <= max(int(x["END"]) for x in groups[-1]):
            groups[-1].append(locus)
        else:
            groups.append([locus])

    regions = []
    membership = []
    for number, group in enumerate(groups, 1):
        region_id = f"HBP_CORE_R{number:03d}"
        traits = sorted({str(row["trait_id"]) for row in group})
        top = min(group, key=lambda row: float(row["gwas_top_p"]) if row["gwas_top_p"] != "NA" else float("inf"))
        regions.append({
            "core_region_id": region_id,
            "CHR": group[0]["CHR"],
            "START": min(int(row["START"]) for row in group),
            "END": max(int(row["END"]) for row in group),
            "MHC": "Yes" if any(row["MHC"] == "Yes" for row in group) else "No",
            "trait_count": len(traits),
            "traits": ",".join(traits),
            "trait_locus_count": len(group),
            "sharing_class": sharing_class(len(traits)),
            "representative_gwas_snp": top["gwas_top_snp"],
            "representative_gwas_p": top["gwas_top_p"],
        })
        for locus in group:
            membership.append({
                "core_region_id": region_id,
                "trait_locus_id": str(locus["trait_locus_id"]),
                "trait_id": str(locus["trait_id"]),
            })
    return regions, membership


def build_architecture() -> int:
    args = arguments()
    with args.traits.open(newline="") as handle:
        traits = list(csv.DictReader(handle, delimiter="\t"))
    window_bp = args.window_kb * 1000

    all_loci = []
    all_leads = []
    for trait in traits:
        clumps = read_clumps(args.clump_dir / f"{trait['trait_id']}.clumped", trait)
        gws = read_gws(args.gws_dir / f"{trait['trait_id']}.gws.tsv")
        loci, membership = merge_trait_loci(trait, clumps, gws, window_bp)
        all_loci.extend(loci)
        all_leads.extend(membership)

    core_regions, core_membership = build_core_regions(all_loci)
    locus_by_id = {str(row["trait_locus_id"]): row for row in all_loci}

    hcc_overlaps = []
    for hcc in [row for row in all_loci if row["analysis_scope"] == "malignant_extension"]:
        for region in core_regions:
            if int(hcc["CHR"]) != int(region["CHR"]):
                continue
            overlap = min(int(hcc["END"]), int(region["END"])) - max(int(hcc["START"]), int(region["START"])) + 1
            if overlap > 0:
                hcc_overlaps.append({
                    "hcc_locus_id": hcc["trait_locus_id"],
                    "core_region_id": region["core_region_id"],
                    "CHR": hcc["CHR"],
                    "overlap_bp": overlap,
                    "core_traits": region["traits"],
                    "MHC": "Yes" if hcc["MHC"] == "Yes" or region["MHC"] == "Yes" else "No",
                })

    trait_ids = [trait["trait_id"] for trait in traits if trait["analysis_scope"] == "core"]
    membership_by_region: dict[str, set[str]] = defaultdict(set)
    for row in core_membership:
        membership_by_region[row["core_region_id"]].add(row["trait_id"])
    matrix_rows = []
    for region in core_regions:
        matrix_rows.append({
            "core_region_id": region["core_region_id"],
            "CHR": region["CHR"],
            "START": region["START"],
            "END": region["END"],
            **{trait_id: int(trait_id in membership_by_region[region["core_region_id"]]) for trait_id in trait_ids},
        })

    with args.qc_blocks.open(newline="") as handle:
        unresolved = [row for row in csv.DictReader(handle, delimiter="\t") if row["covered"] == "No"]

    locus_fields = [
        "trait_locus_id", "trait_id", "label", "category", "analysis_scope", "CHR", "START", "END",
        "MHC", "clump_lead_count", "representative_ref_snp", "representative_ref_bp",
        "representative_ref_p", "gwas_top_snp", "gwas_top_bp", "gwas_top_p", "gwas_top_reference_status",
    ]
    lead_fields = ["trait_locus_id", "trait_id", "analysis_scope", "CHR", "SNP", "BP", "P", "TOTAL"]
    region_fields = [
        "core_region_id", "CHR", "START", "END", "MHC", "trait_count", "traits", "trait_locus_count",
        "sharing_class", "representative_gwas_snp", "representative_gwas_p",
    ]
    core_membership_fields = ["core_region_id", "trait_locus_id", "trait_id"]
    hcc_fields = ["hcc_locus_id", "core_region_id", "CHR", "overlap_bp", "core_traits", "MHC"]
    matrix_fields = ["core_region_id", "CHR", "START", "END"] + trait_ids

    write_tsv(args.output_dir / "clump_leads.tsv", lead_fields, all_leads)
    write_tsv(args.output_dir / "trait_loci.tsv", locus_fields, all_loci)
    write_tsv(args.output_dir / "core_regions.tsv", region_fields, core_regions)
    write_tsv(args.output_dir / "core_region_membership.tsv", core_membership_fields, core_membership)
    write_tsv(args.output_dir / "core_trait_region_matrix.tsv", matrix_fields, matrix_rows)
    write_tsv(args.output_dir / "hcc_core_overlaps.tsv", hcc_fields, hcc_overlaps)
    write_tsv(args.output_dir / "unresolved_signal_blocks.tsv", list(unresolved[0].keys()) if unresolved else ["trait_id"], unresolved)
    with (args.output_dir / "all_clump_lead_snps.txt").open("w") as handle:
        for snp in sorted({str(row["SNP"]) for row in all_leads}):
            handle.write(snp + "\n")

    print("metric\tvalue")
    print(f"clump_leads\t{len(all_leads)}")
    print(f"trait_loci\t{len(all_loci)}")
    print(f"core_regions\t{len(core_regions)}")
    print(f"shared_core_regions\t{sum(int(row['trait_count']) >= 2 for row in core_regions)}")
    print(f"hcc_core_overlaps\t{len(hcc_overlaps)}")
    print(f"unresolved_signal_blocks\t{len(unresolved)}")
    for trait in traits:
        count = sum(row["trait_id"] == trait["trait_id"] for row in all_loci)
        print(f"trait_loci_{trait['trait_id']}\t{count}")
    return 0


ROOT = Path(__file__).resolve().parents[1]
CONFIG = ROOT / "config/locus_analysis.tsv"
LEADS = ROOT / "results/loci/architecture/primary/clump_leads.tsv"
OUT = ROOT / "results/primary/loci/final"
CORE = {"masld_proxy", "cirrhosis", "gallstones", "acute_pancreatitis", "pbc", "psc"}
HCC = "hepatocellular_carcinoma"


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def atomic_tsv(path: Path, frame: pd.DataFrame) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile("w", dir=path.parent, delete=False, prefix=f".{path.name}.") as handle:
        temporary = Path(handle.name)
        frame.to_csv(handle, sep="\t", index=False, na_rep="NA")
    os.replace(temporary, path)


def cluster(frame: pd.DataFrame, gap_bp: int) -> list[pd.DataFrame]:
    groups: list[pd.DataFrame] = []
    for chromosome, chrom_rows in frame.groupby("CHR", sort=True):
        ordered = chrom_rows.sort_values(["BP", "P", "SNP", "trait_id"])
        current = [ordered.index[0]]
        for left, right in zip(ordered.index, ordered.index[1:]):
            if int(ordered.loc[right, "BP"]) - int(ordered.loc[left, "BP"]) <= gap_bp:
                current.append(right)
            else:
                groups.append(ordered.loc[current].copy())
                current = [right]
        groups.append(ordered.loc[current].copy())
    return groups


def retained(frame: pd.DataFrame, gap_bp: int, scope: str) -> tuple[pd.DataFrame, pd.DataFrame]:
    candidates = cluster(frame, gap_bp)
    keep = []
    for candidate in candidates:
        traits = set(candidate["trait_id"])
        if scope == "core" and len(traits) >= 2:
            keep.append(candidate)
        elif scope == "hcc_extension" and HCC in traits and bool(traits & CORE):
            keep.append(candidate)
    prefix = "HBP_FINAL_CORE" if scope == "core" else "HBP_FINAL_HCCEXT"
    summaries = []
    memberships = []
    for number, candidate in enumerate(keep, 1):
        cluster_id = f"{prefix}_{number:03d}"
        representative = candidate.sort_values(["P", "BP", "SNP", "trait_id"]).iloc[0]
        traits = sorted(set(candidate["trait_id"]))
        start, end = int(candidate["BP"].min()), int(candidate["BP"].max())
        chromosome = int(candidate["CHR"].iloc[0])
        summaries.append({
            "cluster_id": cluster_id, "scope": scope, "CHR": chromosome,
            "START": start, "END": end, "span_bp": end - start,
            "MHC": "Yes" if chromosome == 6 and start <= 34_000_000 and end >= 25_000_000 else "No",
            "trait_count": len(traits), "traits": ",".join(traits),
            "lead_record_count": len(candidate), "unique_lead_rsid_count": candidate["SNP"].nunique(),
            "representative_trait": representative["trait_id"], "representative_rsid": representative["SNP"],
            "representative_bp": representative["BP"], "representative_p": representative["P"],
            "genome_build": "GRCh37", "clustering_rule": f"single_linkage_adjacent_gap_le_{gap_bp // 1000}kb",
        })
        for row in candidate.itertuples(index=False):
            memberships.append({
                "cluster_id": cluster_id, "scope": scope, "trait_id": row.trait_id,
                "analysis_scope": row.analysis_scope, "lead_rsid": row.SNP, "CHR": row.CHR,
                "BP": row.BP, "P": row.P,
                "is_representative": "Yes" if row.SNP == representative["SNP"] and row.trait_id == representative["trait_id"] else "No",
            })
    return pd.DataFrame(summaries), pd.DataFrame(memberships)


def build_catalogue() -> None:
    config = pd.read_csv(CONFIG, sep="\t", dtype=str).set_index("parameter")
    if "cross_trait_cluster_gap_kb" not in config.index:
        raise SystemExit("STOP: cross_trait_cluster_gap_kb missing from canonical config")
    gap_kb = int(config.loc["cross_trait_cluster_gap_kb", "primary_value"])
    sensitivity_kb = [int(value) for value in config.loc["cross_trait_cluster_gap_kb", "sensitivities"].split(",")]
    leads = pd.read_csv(LEADS, sep="\t", dtype={"SNP": str})
    for column in ("CHR", "BP"):
        leads[column] = pd.to_numeric(leads[column], errors="raise").astype(int)
    leads["P"] = pd.to_numeric(leads["P"], errors="raise")
    if len(leads) != 410 or set(leads["trait_id"]) != CORE | {HCC}:
        raise SystemExit("STOP: unexpected canonical lead table")
    core = leads.loc[leads["trait_id"].isin(CORE)].copy()
    core_clusters, core_membership = retained(core, gap_kb * 1000, "core")
    hcc_clusters, hcc_membership = retained(leads, gap_kb * 1000, "hcc_extension")
    if len(core_clusters) != 13:
        raise SystemExit(f"STOP: expected 13 final core clusters, found {len(core_clusters)}")
    atomic_tsv(OUT / "core_cross_trait_proximity_clusters.tsv", core_clusters)
    atomic_tsv(OUT / "core_cross_trait_cluster_membership.tsv", core_membership)
    atomic_tsv(OUT / "hcc_extension_proximity_clusters.tsv", hcc_clusters)
    atomic_tsv(OUT / "hcc_extension_cluster_membership.tsv", hcc_membership)
    sensitivity_rows = []
    for value in sorted(set([gap_kb, *sensitivity_kb])):
        frame, _ = retained(core, value * 1000, "core")
        sensitivity_rows.append({
            "cross_trait_cluster_gap_kb": value,
            "role": "primary" if value == gap_kb else "sensitivity",
            "core_shared_cluster_count": len(frame),
            "pairwise_cluster_count": int((frame["trait_count"] == 2).sum()),
            "multi_disease_cluster_count": int((frame["trait_count"] >= 3).sum()),
        })
    sensitivity = pd.DataFrame(sensitivity_rows)
    atomic_tsv(OUT / "cross_trait_cluster_gap_sensitivity.tsv", sensitivity)
    files = [CONFIG, LEADS, Path(__file__).resolve(), *sorted(OUT.glob("*.tsv"))]
    manifest = pd.DataFrame([{
        "path": str(path.relative_to(ROOT)), "bytes": path.stat().st_size, "sha256": sha256(path),
        "status": "canonical_primary" if path in {CONFIG, LEADS, Path(__file__).resolve()} or str(path).startswith(str(OUT)) else "input",
        "note": "results/loci/ckm_style retained as historical; this directory is the canonical revised cluster catalogue",
    } for path in files])
    atomic_tsv(OUT / "final_locus_manifest.tsv", manifest)
    print(f"FINAL_LOCUS_CATALOGUE_PASS\tcore={len(core_clusters)}\thcc_extension={len(hcc_clusters)}\tgap_kb={gap_kb}")


if __name__ == "__main__":
    build_architecture()
    build_catalogue()
