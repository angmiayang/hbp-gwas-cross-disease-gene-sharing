#!/usr/bin/env python3
"""Build the HBP cross-disease gene evidence catalogue.

The primary rule is deliberately uniform across phenotypes:
  * eGene: explicit GTEx significant-eQTL mapping from an R1 (P < 5e-8)
    independent variant or CEU LD proxy (r2 >= 0.8), deduplicated by locus;
  * MAGMA: phenotype-level BH FDR q < 0.05 (M2);
  * TWAS: phenotype-level BH FDR q < 0.05 across coverage-eligible
    gene-tissue tests (T2), with model coverage >= 0.80.

A cross-disease catalogue gene has qualifying evidence in at least two of the
six core diseases. HCC is an annotation overlay and cannot determine membership.
"""

from __future__ import annotations

import hashlib
import json
import os
import tempfile
from collections import defaultdict
from pathlib import Path

import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results/primary/gene_integration"
REGULATORY = ROOT / "results/gene_integration_expanded/regulatory/regulatory_gene_trait_summary.tsv"
MAGMA = ROOT / "results/gene_integration_expanded/magma/qualifying_gene_trait_summary.tsv"
TWAS = ROOT / "results/gene_integration_expanded/twas/qualifying_gene_trait_summary.tsv"
TWAS_QC = ROOT / "results/qc/gene_integration_expanded/expanded_twas_qc.tsv"
CORE = (
    "masld_proxy", "cirrhosis", "gallstones", "acute_pancreatitis", "pbc", "psc",
)
HCC = "hepatocellular_carcinoma"
MODALITIES = ("eGene", "MAGMA", "TWAS")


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


def normalize_symbol(value: object) -> str:
    return str(value).strip().upper()


def load_inputs() -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    missing = [path for path in (REGULATORY, MAGMA, TWAS, TWAS_QC) if not path.is_file()]
    if missing:
        raise SystemExit("STOP: missing input(s): " + ", ".join(str(path) for path in missing))
    regulatory = pd.read_csv(REGULATORY, sep="\t", dtype=str)
    magma = pd.read_csv(MAGMA, sep="\t", dtype=str)
    twas = pd.read_csv(TWAS, sep="\t", dtype=str)
    twas_qc = pd.read_csv(TWAS_QC, sep="\t", dtype=str)
    expected = set(CORE) | {HCC}
    for label, frame in (("eGene", regulatory), ("MAGMA", magma), ("TWAS", twas)):
        if set(frame["trait_id"]) - expected:
            raise SystemExit(f"STOP: unexpected {label} phenotype(s)")
        frame["gene"] = frame["gene_symbol_normalized"].map(normalize_symbol)
        if frame["gene"].isin({"", "NAN", "NA"}).any():
            raise SystemExit(f"STOP: blank {label} gene symbol")
        if frame.duplicated(["trait_id", "gene"]).any():
            raise SystemExit(f"STOP: duplicate {label} phenotype-gene rows")
    return regulatory, magma, twas, twas_qc


def build_evidence(
    regulatory: pd.DataFrame, magma: pd.DataFrame, twas: pd.DataFrame, twas_tier: str = "T2"
) -> pd.DataFrame:
    frames: list[pd.DataFrame] = []

    reg = regulatory.loc[regulatory["R1"] == "Yes"].copy()
    reg_out = pd.DataFrame({
        "trait_id": reg["trait_id"],
        "gene": reg["gene"],
        "modality": "eGene",
        "criterion": "R1_explicit_GTx_v8_significant_eQTL_from_GWS_lead_or_CEU_proxy_r2_ge_0.8",
        "non_mhc": reg["R1_non_mhc"],
        "source_gene_ids": reg["gene_ids"],
        "independent_locus_count": reg["r1_distinct_locus_count"],
        "minimum_p": reg["minimum_eqtl_p"],
        "best_context": reg["best_tissue"],
    })
    frames.append(reg_out)

    mag = magma.loc[magma["M2"] == "Yes"].copy()
    mag_out = pd.DataFrame({
        "trait_id": mag["trait_id"],
        "gene": mag["gene"],
        "modality": "MAGMA",
        "criterion": "phenotype_gene_level_BH_FDR_q_lt_0.05",
        "non_mhc": mag["MHC"].eq("No").map({True: "Yes", False: "No"}),
        "source_gene_ids": mag["gene_id"],
        "independent_locus_count": pd.NA,
        "minimum_p": mag["P"],
        "best_context": "gene_level",
    })
    frames.append(mag_out)

    twa = twas.loc[twas[twas_tier] == "Yes"].copy()
    if twas_tier == "T2":
        criterion = "phenotype_gene_tissue_BH_FDR_q_lt_0.05_after_model_coverage_ge_0.80"
    else:
        criterion = "global_core_gene_tissue_Bonferroni_P_lt_0.05_after_model_coverage_ge_0.80"
    twa_out = pd.DataFrame({
        "trait_id": twa["trait_id"],
        "gene": twa["gene"],
        "modality": "TWAS",
        "criterion": criterion,
        "non_mhc": twa["MHC"].eq("No").map({True: "Yes", False: "No"}),
        "source_gene_ids": twa["gene_ids"],
        "independent_locus_count": pd.NA,
        "minimum_p": twa["minimum_p"],
        "best_context": twa["best_tissue"],
    })
    frames.append(twa_out)

    evidence = pd.concat(frames, ignore_index=True)
    evidence["analysis_scope"] = evidence["trait_id"].map(
        lambda value: "core" if value in CORE else "malignant_extension"
    )
    if evidence.duplicated(["trait_id", "gene", "modality"]).any():
        raise SystemExit("STOP: duplicate phenotype-gene-modality evidence")
    return evidence.sort_values(["analysis_scope", "trait_id", "gene", "modality"])


def aggregate(evidence: pd.DataFrame) -> pd.DataFrame:
    core = evidence.loc[evidence["trait_id"].isin(CORE)]
    hcc = evidence.loc[evidence["trait_id"] == HCC]
    hcc_modality = hcc.groupby("gene")["modality"].agg(lambda values: ";".join(sorted(set(values))))
    rows: list[dict[str, object]] = []
    for gene, gene_rows in core.groupby("gene", sort=True):
        diseases = [trait for trait in CORE if trait in set(gene_rows["trait_id"])]
        modalities = [item for item in MODALITIES if item in set(gene_rows["modality"])]
        by_disease: dict[str, list[str]] = defaultdict(list)
        for record in gene_rows.itertuples(index=False):
            by_disease[record.trait_id].append(record.modality)
        rows.append({
            "gene": gene,
            "core_disease_count": len(diseases),
            "core_diseases": ";".join(diseases),
            "modality_count": len(modalities),
            "modalities": ";".join(modalities),
            "trait_modality_evidence": ";".join(
                f"{trait}:{','.join(sorted(set(by_disease[trait])))}" for trait in diseases
            ),
            "hcc_evidence": "Yes" if gene in hcc_modality.index else "No",
            "hcc_modalities": hcc_modality.get(gene, "NA"),
        })
    return pd.DataFrame(rows).sort_values(
        ["core_disease_count", "modality_count", "gene"], ascending=[False, False, True]
    )


def phenotype_counts(all_evidence: pd.DataFrame, non_mhc: pd.DataFrame) -> pd.DataFrame:
    rows: list[dict[str, object]] = []
    for trait in (*CORE, HCC):
        row: dict[str, object] = {
            "trait_id": trait,
            "analysis_scope": "core" if trait in CORE else "malignant_extension",
        }
        for modality in MODALITIES:
            row[f"{modality}_genes_mhc_inclusive"] = all_evidence.loc[
                (all_evidence["trait_id"] == trait) & (all_evidence["modality"] == modality), "gene"
            ].nunique()
            row[f"{modality}_genes_non_mhc"] = non_mhc.loc[
                (non_mhc["trait_id"] == trait) & (non_mhc["modality"] == modality), "gene"
            ].nunique()
        row["union_genes_mhc_inclusive"] = all_evidence.loc[all_evidence["trait_id"] == trait, "gene"].nunique()
        row["union_genes_non_mhc"] = non_mhc.loc[non_mhc["trait_id"] == trait, "gene"].nunique()
        rows.append(row)
    return pd.DataFrame(rows)


def crosswalk_audit(evidence: pd.DataFrame) -> pd.DataFrame:
    rows: list[dict[str, object]] = []
    for modality, subset in evidence.groupby("modality"):
        source_ids = subset.assign(source_gene_ids=subset["source_gene_ids"].fillna("NA"))
        collisions = source_ids.groupby("gene")["source_gene_ids"].agg(
            lambda values: sorted({item for value in values for item in str(value).split(";") if item not in {"", "NA"}})
        )
        rows.append({
            "modality": modality,
            "phenotype_gene_rows": len(subset),
            "unique_symbols": subset["gene"].nunique(),
            "symbols_with_multiple_source_ids": int(sum(len(values) > 1 for values in collisions)),
            "normalization": "trim_and_uppercase_symbol",
            "identifier_retention": "source IDs retained in evidence table; symbol is integration key",
        })
    return pd.DataFrame(rows)


def main() -> None:
    regulatory, magma, twas, twas_qc = load_inputs()
    evidence = build_evidence(regulatory, magma, twas, "T2")
    non_mhc = evidence.loc[evidence["non_mhc"] == "Yes"].copy()
    inclusive = aggregate(evidence)
    non_mhc_aggregate = aggregate(non_mhc)
    shared_inclusive = inclusive.loc[inclusive["core_disease_count"] >= 2].copy()
    shared_non_mhc = non_mhc_aggregate.loc[non_mhc_aggregate["core_disease_count"] >= 2].copy()
    strict_inclusive = shared_inclusive.loc[shared_inclusive["modality_count"] >= 2].copy()
    strict_non_mhc = shared_non_mhc.loc[shared_non_mhc["modality_count"] >= 2].copy()

    t1_evidence = build_evidence(regulatory, magma, twas, "T1")
    t1_shared_inclusive = aggregate(t1_evidence)
    t1_shared_inclusive = t1_shared_inclusive.loc[t1_shared_inclusive["core_disease_count"] >= 2]
    t1_non_mhc = t1_evidence.loc[t1_evidence["non_mhc"] == "Yes"]
    t1_shared_non_mhc = aggregate(t1_non_mhc)
    t1_shared_non_mhc = t1_shared_non_mhc.loc[t1_shared_non_mhc["core_disease_count"] >= 2]

    outputs = {
        "qualifying_evidence_uniform_twas_mhc_inclusive.tsv": evidence,
        "qualifying_evidence_uniform_twas_non_mhc.tsv": non_mhc,
        "core_gene_catalogue_mhc_inclusive.tsv": shared_inclusive,
        "core_gene_catalogue_non_mhc.tsv": shared_non_mhc,
        "core_gene_catalogue_two_disease_two_modality_mhc_inclusive.tsv": strict_inclusive,
        "core_gene_catalogue_two_disease_two_modality_non_mhc.tsv": strict_non_mhc,
        "core_gene_catalogue_twas_t1_sensitivity_mhc_inclusive.tsv": t1_shared_inclusive,
        "core_gene_catalogue_twas_t1_sensitivity_non_mhc.tsv": t1_shared_non_mhc,
        "phenotype_modality_counts.tsv": phenotype_counts(evidence, non_mhc),
        "identifier_crosswalk_audit.tsv": crosswalk_audit(evidence),
        "twas_testability_qc.tsv": twas_qc,
    }
    for name, frame in outputs.items():
        atomic_tsv(OUT / name, frame)

    for name, frame in (
        ("core_gene_catalogue_mhc_inclusive_genes.txt", shared_inclusive),
        ("core_gene_catalogue_non_mhc_genes.txt", shared_non_mhc),
    ):
        target = OUT / name
        target.write_text("\n".join(frame["gene"].astype(str)) + "\n", encoding="utf-8")

    summary = pd.DataFrame([
        {"analysis": "uniform_T2", "version": "MHC-inclusive", "shared_genes": len(shared_inclusive), "two_disease_two_modality_genes": len(strict_inclusive)},
        {"analysis": "uniform_T2", "version": "non-MHC", "shared_genes": len(shared_non_mhc), "two_disease_two_modality_genes": len(strict_non_mhc)},
        {"analysis": "TWAS_T1_sensitivity", "version": "MHC-inclusive", "shared_genes": len(t1_shared_inclusive), "two_disease_two_modality_genes": int((t1_shared_inclusive["modality_count"] >= 2).sum())},
        {"analysis": "TWAS_T1_sensitivity", "version": "non-MHC", "shared_genes": len(t1_shared_non_mhc), "two_disease_two_modality_genes": int((t1_shared_non_mhc["modality_count"] >= 2).sum())},
    ])
    atomic_tsv(OUT / "catalogue_count_summary.tsv", summary)

    manifest_paths = [Path(__file__).resolve(), REGULATORY, MAGMA, TWAS, TWAS_QC]
    manifest_paths += [OUT / name for name in outputs]
    manifest_paths += [OUT / "catalogue_count_summary.tsv"]
    manifest = {
        "analysis_id": "primary_uniform_twas",
        "core_traits": list(CORE),
        "hcc_role": "annotation_overlay_only",
        "primary_membership": "qualifying evidence in at least two core diseases",
        "eGene_rule": "R1 only; explicit GTEx v8 significant eQTL; locus-deduplicated",
        "MAGMA_rule": "phenotype-level gene BH FDR q<0.05",
        "TWAS_rule": "phenotype-level gene-tissue BH FDR q<0.05 after model coverage>=0.80",
        "TWAS_interpretation": "gene-tissue FDR collapsed to gene; not gene-level FDR and not independent replication",
        "files": [
            {"path": str(path.relative_to(ROOT)), "bytes": path.stat().st_size, "sha256": sha256(path)}
            for path in manifest_paths
        ],
    }
    (OUT / "run_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print(
        "REVIEWER_GENE_CATALOGUE_PASS"
        f"\tinclusive={len(shared_inclusive)}\tnon_mhc={len(shared_non_mhc)}"
        f"\tstrict_inclusive={len(strict_inclusive)}\tstrict_non_mhc={len(strict_non_mhc)}"
    )


if __name__ == "__main__":
    main()
