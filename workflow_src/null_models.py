#!/usr/bin/env python3
"""Conditional permutation nulls for cross-disease gene sharing: the aggregate
null over the whole panel, then the leave-pair-out decomposition that isolates
the contribution of the two cholangiopathies."""

from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import math
import numpy as np
import numpy as np, pandas as pd
import os
import pandas as pd
import json, os
import tempfile
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
BASE = ROOT / "results/primary"
EVIDENCE = BASE / "gene_integration/qualifying_evidence_uniform_twas_mhc_inclusive.tsv"
MAGMA = ROOT / "results/magma/summary/all_gene_results_primary.tsv"
TWAS = ROOT / "results/gene_integration_expanded/twas/eligible_gene_tissue_results.tsv.gz"
REGULATORY = BASE / "null_models/regulatory_testable_gene_universe.tsv"
OUT = BASE / "null_models"
CORE = (
    "masld_proxy", "cirrhosis", "gallstones", "acute_pancreatitis", "pbc", "psc",
)
MODALITIES = ("eGene", "MAGMA", "TWAS")
SEED = 20260823


def arguments() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--permutations", type=int, default=100_000)
    parser.add_argument("--workers", type=int, default=4)
    return parser.parse_args()


def stable_seed(*values: object) -> int:
    key = "|".join(map(str, values)).encode("utf-8")
    return SEED + int(hashlib.sha256(key).hexdigest()[:8], 16)


def atomic_tsv(path: Path, frame: pd.DataFrame) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile("w", dir=path.parent, delete=False, prefix=f".{path.name}.") as handle:
        temporary = Path(handle.name)
        frame.to_csv(handle, sep="\t", index=False, na_rep="NA")
    os.replace(temporary, path)


def bh(values: np.ndarray) -> np.ndarray:
    order = np.argsort(values, kind="mergesort")
    ranked = values[order]
    adjusted = np.minimum.accumulate((ranked * len(values) / np.arange(1, len(values) + 1))[::-1])[::-1]
    result = np.empty_like(adjusted)
    result[order] = np.minimum(adjusted, 1.0)
    return result


def quantile_bin(values: pd.Series, maximum: int = 5) -> pd.Series:
    numeric = pd.to_numeric(values, errors="coerce").fillna(0.0)
    ranked = numeric.rank(method="average")
    unique = int(numeric.nunique())
    bins = min(maximum, max(1, unique))
    if bins == 1:
        return pd.Series(["Q1"] * len(values), index=values.index)
    codes = pd.qcut(ranked, q=bins, labels=False, duplicates="drop")
    return codes.fillna(0).astype(int).map(lambda value: f"Q{value + 1}")


def load_universes() -> dict[tuple[str, str], pd.DataFrame]:
    universes: dict[tuple[str, str], pd.DataFrame] = {}
    regulatory = pd.read_csv(REGULATORY, sep="\t", dtype=str)
    regulatory["gene"] = regulatory["gene"].str.strip().str.upper()
    regulatory["opportunity_bin"] = quantile_bin(regulatory["gtex_significant_eqtl_tissue_count"])
    regulatory["stratum"] = regulatory["MHC"].fillna("Unknown") + "|" + regulatory["opportunity_bin"]
    regulatory = regulatory[["gene", "MHC", "stratum"]].drop_duplicates("gene")
    for trait in CORE:
        universes[(trait, "eGene")] = regulatory.copy()

    magma = pd.read_csv(MAGMA, sep="\t", dtype={"gene_id": str}, low_memory=False)
    magma = magma.loc[magma["trait_id"].isin(CORE)].copy()
    magma["gene"] = magma["gene_symbol"].astype(str).str.strip().str.upper()
    magma["gene_length"] = pd.to_numeric(magma["STOP"], errors="coerce") - pd.to_numeric(magma["START"], errors="coerce") + 1
    magma["snp_bin"] = magma.groupby("trait_id", group_keys=False)["NSNPS"].apply(quantile_bin)
    magma["length_bin"] = magma.groupby("trait_id", group_keys=False)["gene_length"].apply(quantile_bin)
    magma["stratum"] = magma["MHC"].fillna("Unknown") + "|S" + magma["snp_bin"] + "|L" + magma["length_bin"]
    for trait, frame in magma.groupby("trait_id", sort=False):
        if frame.duplicated("gene").any():
            frame = frame.sort_values(["gene", "NSNPS"], ascending=[True, False]).drop_duplicates("gene")
        universes[(trait, "MAGMA")] = frame[["gene", "MHC", "stratum"]].copy()

    twas = pd.read_csv(
        TWAS, sep="\t", compression="gzip", dtype=str,
        usecols=["trait_id", "gene_symbol_normalized", "tissue", "MHC"],
    )
    twas = twas.loc[twas["trait_id"].isin(CORE)].copy()
    twas["gene"] = twas["gene_symbol_normalized"].str.strip().str.upper()
    twas_universe = twas.groupby(["trait_id", "gene"], as_index=False).agg(
        MHC=("MHC", lambda values: "Yes" if "Yes" in set(values) else ("No" if set(values) == {"No"} else "Unknown")),
        eligible_tissue_count=("tissue", "nunique"),
    )
    twas_universe["opportunity_bin"] = twas_universe.groupby("trait_id", group_keys=False)["eligible_tissue_count"].apply(quantile_bin)
    twas_universe["stratum"] = twas_universe["MHC"] + "|" + twas_universe["opportunity_bin"]
    for trait, frame in twas_universe.groupby("trait_id", sort=False):
        universes[(trait, "TWAS")] = frame[["gene", "MHC", "stratum"]].copy()
    return universes


def make_plan(universe: pd.DataFrame, observed: set[str], non_mhc: bool, gene_index: dict[str, int]) -> list[tuple[np.ndarray, int]]:
    frame = universe.loc[universe["MHC"] == "No"].copy() if non_mhc else universe.copy()
    frame = frame.drop_duplicates("gene")
    available = set(frame["gene"])
    missing = sorted(observed - available)
    if missing:
        raise ValueError(f"observed genes absent from testable universe: {missing[:10]} (n={len(missing)})")
    observed_strata = frame.loc[frame["gene"].isin(observed), "stratum"].value_counts()
    plans: list[tuple[np.ndarray, int]] = []
    for stratum, k in observed_strata.items():
        pool = frame.loc[frame["stratum"] == stratum, "gene"].map(gene_index).to_numpy(np.int32)
        if int(k) > len(pool):
            raise ValueError("stratum sample size exceeds testable pool")
        plans.append((pool, int(k)))
    if sum(k for _, k in plans) != len(observed):
        raise ValueError("sampling plan does not preserve observed list size")
    return plans


def sample_plan(plan: list[tuple[np.ndarray, int]], rng: np.random.Generator) -> np.ndarray:
    pieces = [rng.choice(pool, size=k, replace=False) for pool, k in plan if k]
    if not pieces:
        return np.empty(0, dtype=np.int32)
    return np.concatenate(pieces)


def pairwise_worker(task: tuple[object, ...]) -> dict[str, object]:
    version, modality, trait_a, trait_b, plan_a, plan_b, observed_overlap, permutations, seed = task
    rng = np.random.default_rng(seed)
    null = np.empty(permutations, dtype=np.int32)
    for index in range(permutations):
        a = sample_plan(plan_a, rng)
        b = sample_plan(plan_b, rng)
        null[index] = np.intersect1d(a, b, assume_unique=True).size
    return {
        "version": version,
        "modality": modality,
        "trait_a": trait_a,
        "trait_b": trait_b,
        "observed_overlap": observed_overlap,
        "null_mean": float(null.mean()),
        "observed_expected_ratio": float(observed_overlap / null.mean()) if null.mean() > 0 else math.inf,
        "null_2_5_percentile": float(np.quantile(null, 0.025)),
        "null_97_5_percentile": float(np.quantile(null, 0.975)),
        "empirical_p_upper": float((1 + np.count_nonzero(null >= observed_overlap)) / (permutations + 1)),
        "permutations": permutations,
        "seed": seed,
    }


def aggregate_worker(task: tuple[object, ...]) -> dict[str, object]:
    version, plans_by_trait, gene_count, observed, iterations, seed = task
    rng = np.random.default_rng(seed)
    null = np.empty(iterations, dtype=np.int32)
    counts = np.zeros(gene_count, dtype=np.int8)
    disease_seen = np.zeros(gene_count, dtype=bool)
    for iteration in range(iterations):
        touched_parts = []
        for trait in CORE:
            selected_parts = [sample_plan(plan, rng) for plan in plans_by_trait[trait]]
            selected_parts = [part for part in selected_parts if part.size]
            if not selected_parts:
                continue
            selected = np.unique(np.concatenate(selected_parts))
            disease_seen[selected] = True
            disease_genes = np.flatnonzero(disease_seen)
            counts[disease_genes] += 1
            touched_parts.append(disease_genes)
            disease_seen[disease_genes] = False
        touched = np.unique(np.concatenate(touched_parts)) if touched_parts else np.empty(0, dtype=np.int32)
        null[iteration] = np.count_nonzero(counts[touched] >= 2)
        counts[touched] = 0
    return {
        "version": version,
        "iterations": iterations,
        "seed": seed,
        "sum": int(null.sum()),
        "sum_squares": int(np.square(null.astype(np.int64)).sum()),
        "ge_observed": int(np.count_nonzero(null >= observed)),
        "values": null,
    }


def run_aggregate_null() -> None:
    args = arguments()
    if args.permutations < 1_000:
        raise SystemExit("STOP: at least 1,000 permutations are required")
    if args.workers < 1 or args.workers > 6:
        raise SystemExit("STOP: workers must be between 1 and 6")
    missing = [path for path in (EVIDENCE, MAGMA, TWAS, REGULATORY) if not path.is_file()]
    if missing:
        raise SystemExit("STOP: missing null-model input(s): " + ", ".join(str(path) for path in missing))

    evidence = pd.read_csv(EVIDENCE, sep="\t", dtype=str)
    evidence = evidence.loc[evidence["trait_id"].isin(CORE)].copy()
    evidence["gene"] = evidence["gene"].str.strip().str.upper()
    universes = load_universes()
    all_genes = sorted({gene for universe in universes.values() for gene in universe["gene"]})
    gene_index = {gene: index for index, gene in enumerate(all_genes)}

    observed_sets: dict[tuple[str, str, str], set[str]] = {}
    plans: dict[tuple[str, str, str], list[tuple[np.ndarray, int]]] = {}
    opportunity_rows = []
    for version, non_mhc in (("MHC-inclusive", False), ("non-MHC", True)):
        for trait in CORE:
            for modality in MODALITIES:
                subset = evidence.loc[(evidence["trait_id"] == trait) & (evidence["modality"] == modality)]
                if non_mhc:
                    subset = subset.loc[subset["non_mhc"] == "Yes"]
                observed = set(subset["gene"])
                observed_sets[(version, trait, modality)] = observed
                plan = make_plan(universes[(trait, modality)], observed, non_mhc, gene_index)
                plans[(version, trait, modality)] = plan
                universe = universes[(trait, modality)]
                if non_mhc:
                    universe = universe.loc[universe["MHC"] == "No"]
                opportunity_rows.append({
                    "version": version,
                    "trait_id": trait,
                    "modality": modality,
                    "testable_genes": universe["gene"].nunique(),
                    "qualifying_genes": len(observed),
                    "strata": universe["stratum"].nunique(),
                })

    pair_tasks = []
    for version in ("MHC-inclusive", "non-MHC"):
        for modality in MODALITIES:
            for index, trait_a in enumerate(CORE):
                for trait_b in CORE[index + 1:]:
                    a = observed_sets[(version, trait_a, modality)]
                    b = observed_sets[(version, trait_b, modality)]
                    pair_tasks.append((
                        version, modality, trait_a, trait_b,
                        plans[(version, trait_a, modality)], plans[(version, trait_b, modality)],
                        len(a & b), args.permutations,
                        stable_seed("pair", version, modality, trait_a, trait_b),
                    ))
    with ProcessPoolExecutor(max_workers=args.workers) as executor:
        pair_results = list(executor.map(pairwise_worker, pair_tasks))
    pairwise = pd.DataFrame(pair_results)
    pairwise["q_BH_within_version_45_tests"] = np.nan
    for version, indices in pairwise.groupby("version").groups.items():
        pairwise.loc[indices, "q_BH_within_version_45_tests"] = bh(
            pairwise.loc[indices, "empirical_p_upper"].to_numpy(float)
        )
    pairwise.sort_values(["version", "q_BH_within_version_45_tests", "modality", "trait_a", "trait_b"], inplace=True)

    aggregate_tasks = []
    for version in ("MHC-inclusive", "non-MHC"):
        observed_by_trait = {
            trait: set().union(*(observed_sets[(version, trait, modality)] for modality in MODALITIES))
            for trait in CORE
        }
        disease_counts: dict[str, int] = {}
        for genes in observed_by_trait.values():
            for gene in genes:
                disease_counts[gene] = disease_counts.get(gene, 0) + 1
        observed = sum(count >= 2 for count in disease_counts.values())
        plans_by_trait = {
            trait: [plans[(version, trait, modality)] for modality in MODALITIES]
            for trait in CORE
        }
        chunks = []
        quotient, remainder = divmod(args.permutations, args.workers)
        for worker in range(args.workers):
            iterations = quotient + (1 if worker < remainder else 0)
            if iterations:
                chunks.append((
                    version, plans_by_trait, len(all_genes), observed, iterations,
                    stable_seed("aggregate", version, worker),
                ))
        aggregate_tasks.extend(chunks)
    with ProcessPoolExecutor(max_workers=args.workers) as executor:
        aggregate_parts = list(executor.map(aggregate_worker, aggregate_tasks))

    aggregate_rows = []
    for version in ("MHC-inclusive", "non-MHC"):
        parts = [part for part in aggregate_parts if part["version"] == version]
        values = np.concatenate([part.pop("values") for part in parts])
        observed_by_trait = {
            trait: set().union(*(observed_sets[(version, trait, modality)] for modality in MODALITIES))
            for trait in CORE
        }
        disease_counts: dict[str, int] = {}
        for genes in observed_by_trait.values():
            for gene in genes:
                disease_counts[gene] = disease_counts.get(gene, 0) + 1
        observed = sum(count >= 2 for count in disease_counts.values())
        aggregate_rows.append({
            "version": version,
            "observed_shared_genes": observed,
            "null_mean": float(values.mean()),
            "observed_expected_ratio": float(observed / values.mean()),
            "null_sd": float(values.std(ddof=1)),
            "null_2_5_percentile": float(np.quantile(values, 0.025)),
            "null_97_5_percentile": float(np.quantile(values, 0.975)),
            "empirical_p_upper": float((1 + np.count_nonzero(values >= observed)) / (len(values) + 1)),
            "permutations": len(values),
            "seed_base": SEED,
        })
    aggregate = pd.DataFrame(aggregate_rows)
    aggregate["q_BH_2_tests"] = bh(aggregate["empirical_p_upper"].to_numpy(float))

    atomic_tsv(OUT / "pairwise_modality_overlap_null.tsv", pairwise)
    atomic_tsv(OUT / "aggregate_cross_disease_overlap_null.tsv", aggregate)
    atomic_tsv(OUT / "testability_and_list_sizes.tsv", pd.DataFrame(opportunity_rows))
    manifest = {
        "analysis_id": "primary_overlap_null",
        "permutations": args.permutations,
        "workers": args.workers,
        "seed_base": SEED,
        "pairwise_family": "45 tests per MHC version; BH adjusted within version",
        "stratification": {
            "eGene": "MHC and GTEx significant-eQTL tissue-count quintile",
            "MAGMA": "MHC, tested-SNP quintile and gene-length quintile",
            "TWAS": "MHC and eligible prediction-tissue-count quintile",
        },
        "aggregate_null": "phenotype-modality list sizes and strata preserved; modalities resampled independently conditional on opportunity",
        "interpretation_limit": "modalities share GWAS and LD; this is a conditional random-list null, not proof of independent replication or causality",
    }
    (OUT / "overlap_null_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print("OVERLAP_NULL_PASS")
    print(aggregate.to_string(index=False))


_p = Path(__file__).with_name("16_overlap_null_models.py")
_spec = importlib.util.spec_from_file_location("overlap_null_models", _p)
base = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(base)

LPO_OUT = Path(os.environ.get("OUT_DIR", "results/leave_pair_out"))
LPO_OUT.mkdir(parents=True, exist_ok=True)
PAIR = ("pbc", "psc")
FOUR = ("masld_proxy", "cirrhosis", "gallstones", "acute_pancreatitis")
PERMS = int(os.environ.get('PERMS', 100_000))


def build():
    evidence = pd.read_csv(base.EVIDENCE, sep="\t", dtype=str)
    evidence = evidence.loc[evidence["trait_id"].isin(base.CORE)].copy()
    evidence["gene"] = evidence["gene"].str.strip().str.upper()
    universes = base.load_universes()
    all_genes = sorted({g for u in universes.values() for g in u["gene"]})
    gene_index = {g: i for i, g in enumerate(all_genes)}
    out = {}
    for version, non_mhc in (("MHC-inclusive", False), ("non-MHC", True)):
        obs, plans = {}, {}
        for trait in base.CORE:
            for mod in base.MODALITIES:
                sub = evidence.loc[(evidence["trait_id"] == trait) & (evidence["modality"] == mod)]
                if non_mhc:
                    sub = sub.loc[sub["non_mhc"] == "Yes"]
                o = set(sub["gene"])
                obs[(trait, mod)] = o
                plans[(trait, mod)] = base.make_plan(universes[(trait, mod)], o, non_mhc, gene_index)
        out[version] = (obs, plans, len(all_genes))
    return out


def observed_stats(obs):
    by_trait = {t: set().union(*(obs[(t, m)] for m in base.MODALITIES)) for t in base.CORE}
    support = {}
    for t, genes in by_trait.items():
        for g in genes:
            support.setdefault(g, set()).add(t)
    baseline = sum(1 for s in support.values() if len(s) >= 2)
    excl = sum(1 for s in support.values() if len(s) >= 2 and s != set(PAIR))
    four = sum(1 for s in support.values() if len(s & set(FOUR)) >= 2)
    return baseline, excl, four, support


def run_null(plans, gene_count, iters, seed):
    """One worker chunk; returns the three null series on the same draws."""
    rng = np.random.default_rng(seed)
    pair_idx = {t: i for i, t in enumerate(base.CORE)}
    n_b = np.empty(iters, np.int32); n_e = np.empty(iters, np.int32); n_f = np.empty(iters, np.int32)
    for it in range(iters):
        masks = np.zeros((len(base.CORE), gene_count), dtype=bool)
        for t in base.CORE:
            parts = [base.sample_plan(plans[(t, m)], rng) for m in base.MODALITIES]
            parts = [p for p in parts if p.size]
            if parts:
                masks[pair_idx[t], np.unique(np.concatenate(parts))] = True
        counts = masks.sum(axis=0)
        ge2 = counts >= 2
        n_b[it] = int(ge2.sum())
        only_pair = ge2 & (counts == 2) & masks[pair_idx["pbc"]] & masks[pair_idx["psc"]]
        n_e[it] = int(ge2.sum() - only_pair.sum())
        four_counts = masks[[pair_idx[t] for t in FOUR]].sum(axis=0)
        n_f[it] = int((four_counts >= 2).sum())
    return n_b, n_e, n_f


def summarise(name, version, observed, null):
    null = np.asarray(null)
    ge = int((null >= observed).sum())
    p = (ge + 1) / (null.size + 1)
    return {
        "statistic": name, "version": version, "observed": int(observed),
        "null_mean": float(null.mean()), "null_sd": float(null.std(ddof=1)),
        "observed_expected_ratio": float(observed / null.mean()) if null.mean() else float("nan"),
        "null_2_5_percentile": float(np.percentile(null, 2.5)),
        "null_97_5_percentile": float(np.percentile(null, 97.5)),
        "empirical_p_upper": p, "permutations": int(null.size), "seed_base": base.SEED,
    }


def _chunk(task):
    plans, gene_count, iters, seed = task
    return run_null(plans, gene_count, iters, seed)


def run_leave_pair_out():
    from concurrent.futures import ProcessPoolExecutor
    WORKERS = 4
    built = build()
    rows = []
    for version, (obs, plans, gene_count) in built.items():
        b_obs, e_obs, f_obs, _ = observed_stats(obs)
        q, r = divmod(PERMS, WORKERS)
        tasks = [(plans, gene_count, q + (1 if w < r else 0),
                  base.stable_seed("aggregate", version, w)) for w in range(WORKERS)]
        with ProcessPoolExecutor(max_workers=WORKERS) as ex:
            parts = list(ex.map(_chunk, tasks))
        nb = np.concatenate([p[0] for p in parts])
        ne = np.concatenate([p[1] for p in parts])
        nf = np.concatenate([p[2] for p in parts])
        rows.append(summarise("baseline_ge2_of_6", version, b_obs, nb))
        rows.append(summarise("excl_pbc_psc_only", version, e_obs, ne))
        rows.append(summarise("four_disease_panel", version, f_obs, nf))
        print(f"[{version}] observed: baseline={b_obs} excl={e_obs} four={f_obs}", flush=True)
    df = pd.DataFrame(rows)
    LPO_OUT.mkdir(parents=True, exist_ok=True)
    df.to_csv(LPO_OUT / "leave_pair_out_null.tsv", sep="\t", index=False)
    print(df.to_string(index=False))


if __name__ == "__main__":
    run_aggregate_null()
    run_leave_pair_out()
