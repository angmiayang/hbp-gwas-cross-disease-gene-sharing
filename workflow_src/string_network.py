#!/usr/bin/env python3
"""STRING functional-association network and hub sensitivity analyses."""

from __future__ import annotations

import gzip
import hashlib
import json
import math
import os
import platform
import re
import sys
import tempfile
from pathlib import Path

import networkx as nx
import numpy as np
import pandas as pd
from analyze_ppi_hubs import descending_ranks, mcc_scores, self_test as mcc_self_test


ROOT = Path(__file__).resolve().parents[1]
BASE = ROOT / "results/primary"
PRIMARY_API = BASE / "network/string_score400_api"
SCORE700_API = BASE / "network/string_score700_api"
EVIDENCE = BASE / "gene_integration/qualifying_evidence_uniform_twas_mhc_inclusive.tsv"
CATALOGUE = BASE / "gene_integration/core_gene_catalogue_mhc_inclusive.tsv"
NON_MHC = BASE / "gene_integration/core_gene_catalogue_non_mhc.tsv"
GTF = ROOT / "data_raw/reference/gencode_v19/gencode.v19.annotation.gtf.gz"
LEGACY_HUBS = ROOT / "results/gene_integration_simplified_audit/ppi_string_score400_mhc_inclusive/consensus_hubs.tsv"
OUT = BASE / "network/analysis"
CORE = (
    "masld_proxy", "cirrhosis", "gallstones", "acute_pancreatitis", "pbc", "psc",
)
METRICS = ("degree", "betweenness", "closeness", "mcc")
TOP_FRACTION = 0.10
CONSENSUS_MIN = 3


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


def bh(values: np.ndarray) -> np.ndarray:
    order = np.argsort(values, kind="mergesort")
    ranked = values[order]
    adjusted = np.minimum.accumulate((ranked * len(values) / np.arange(1, len(values) + 1))[::-1])[::-1]
    result = np.empty_like(adjusted)
    result[order] = np.minimum(adjusted, 1.0)
    return result


def mann_whitney_normal(a: np.ndarray, b: np.ndarray) -> tuple[float, float]:
    """Two-sided Mann-Whitney U with average ranks and tie-corrected normal P."""
    a = np.asarray(a, dtype=float)
    b = np.asarray(b, dtype=float)
    combined = np.concatenate([a, b])
    ranks = pd.Series(combined).rank(method="average").to_numpy(float)
    n_a, n_b = len(a), len(b)
    u_a = float(ranks[:n_a].sum() - n_a * (n_a + 1) / 2)
    mean = n_a * n_b / 2
    _, tie_counts = np.unique(combined, return_counts=True)
    n_total = n_a + n_b
    tie_term = float(np.sum(tie_counts**3 - tie_counts))
    variance = n_a * n_b / 12 * ((n_total + 1) - tie_term / (n_total * (n_total - 1)))
    if variance <= 0:
        return u_a, 1.0
    z = max(0.0, (abs(u_a - mean) - 0.5) / math.sqrt(variance))
    return u_a, math.erfc(z / math.sqrt(2.0))


def fisher_exact_two_sided(table: np.ndarray) -> tuple[float, float]:
    """Exact two-sided Fisher test for one 2x2 integer table."""
    a, b = (int(value) for value in table[0])
    c, d = (int(value) for value in table[1])
    row1, row2 = a + b, c + d
    col1, col2 = a + c, b + d
    total = row1 + row2
    denominator = math.comb(total, row1)

    def probability(x: int) -> float:
        return math.comb(col1, x) * math.comb(col2, row1 - x) / denominator

    lower = max(0, row1 - col2)
    upper = min(row1, col1)
    observed_probability = probability(a)
    # Tables are admitted on a RELATIVE tolerance. An absolute epsilon (previously 1e-15)
    # swamps the comparison whenever the observed table's probability is far below it, so
    # near-deterministic tables admitted almost every other table and the p-value collapsed
    # onto the epsilon itself (~1e-15) instead of its true value (~1e-77).
    tolerance = observed_probability * (1.0 + 1e-7)
    pvalue = sum(
        probability(x) for x in range(lower, upper + 1)
        if probability(x) <= tolerance
    )
    if b * c == 0:
        odds = math.inf if a * d > 0 else 0.0
    else:
        odds = (a * d) / (b * c)
    return float(odds), min(1.0, float(pvalue))


def spearman_rho(a: np.ndarray, b: np.ndarray) -> float:
    rank_a = pd.Series(a).rank(method="average").to_numpy(float)
    rank_b = pd.Series(b).rank(method="average").to_numpy(float)
    if np.std(rank_a) == 0 or np.std(rank_b) == 0:
        return float("nan")
    return float(np.corrcoef(rank_a, rank_b)[0, 1])


def gene_biotypes() -> dict[str, str]:
    result: dict[str, str] = {}
    attribute = re.compile(r'(\w+) "([^"]+)"')
    with gzip.open(GTF, "rt") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 9 or fields[2] != "gene":
                continue
            attrs = dict(attribute.findall(fields[8]))
            symbol = attrs.get("gene_name", "").strip().upper()
            biotype = attrs.get("gene_type", attrs.get("gene_biotype", "Unknown"))
            if symbol:
                result[symbol] = biotype
    return result


def load_graph(nodes_path: Path, edges_path: Path, edge_filter=None) -> tuple[nx.Graph, pd.DataFrame, pd.DataFrame]:
    nodes = pd.read_csv(nodes_path, sep="\t", dtype=str)
    edges = pd.read_csv(edges_path, sep="\t", dtype=str)
    if nodes.duplicated("string_id").any() or nodes.duplicated("input_gene").any():
        raise SystemExit("STOP: non-unique STRING node mapping")
    numeric = [
        "combined_score", "neighborhood_score", "fusion_score", "phylogenetic_score",
        "coexpression_score", "experimental_score", "database_score", "textmining_score",
    ]
    for column in numeric:
        edges[column] = pd.to_numeric(edges[column], errors="coerce").fillna(0.0)
    if edge_filter is not None:
        edges = edges.loc[edge_filter(edges)].copy()
    graph = nx.Graph()
    graph.add_nodes_from(nodes["input_gene"])
    seen: set[tuple[str, str]] = set()
    for row in edges.itertuples(index=False):
        source, target = row.source_input_gene, row.target_input_gene
        if not source or not target or source == target:
            raise SystemExit("STOP: invalid STRING edge")
        pair = tuple(sorted((source, target)))
        if pair in seen:
            raise SystemExit("STOP: duplicate STRING undirected edge")
        seen.add(pair)
        graph.add_edge(
            source, target, combined_score=float(row.combined_score),
            experimental_score=float(row.experimental_score), database_score=float(row.database_score),
            textmining_score=float(row.textmining_score),
        )
    return graph, nodes, edges


def components(graph: nx.Graph) -> tuple[list[set[str]], dict[str, tuple[int, int]]]:
    ordered = sorted(nx.connected_components(graph), key=lambda values: (-len(values), min(values)))
    membership = {}
    for component_id, values in enumerate(ordered, 1):
        for gene in values:
            membership[gene] = (component_id, len(values))
    return ordered, membership


def analyse(label: str, graph: nx.Graph, catalogue: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, dict[str, object]]:
    ordered_components, membership = components(graph)
    if not ordered_components:
        raise SystemExit(f"STOP: {label} network has no nodes")
    lcc_genes = ordered_components[0]
    lcc = graph.subgraph(lcc_genes).copy()
    degree = dict(lcc.degree())
    values: dict[str, dict[str, float | int]] = {
        "degree": degree,
        "betweenness": nx.betweenness_centrality(lcc, normalized=True, weight=None),
        "closeness": nx.closeness_centrality(lcc, distance=None),
    }
    values["mcc"], clique_count, maximum_clique_size = mcc_scores(lcc)
    ranks = {metric: descending_ranks(values[metric]) for metric in METRICS}
    cutoff = math.ceil(TOP_FRACTION * lcc.number_of_nodes())
    evidence = catalogue.set_index("gene")
    rows = []
    for gene in sorted(lcc):
        if gene not in evidence.index:
            raise SystemExit(f"STOP: network gene absent from catalogue: {gene}")
        top = {metric: ranks[metric][gene] <= cutoff for metric in METRICS}
        source = evidence.loc[gene]
        rows.append({
            "network": label, "gene": gene,
            "degree": degree[gene],
            "betweenness_centrality": values["betweenness"][gene],
            "closeness_centrality": values["closeness"][gene],
            "mcc": values["mcc"][gene],
            **{f"{metric}_rank": ranks[metric][gene] for metric in METRICS},
            **{f"{metric}_top_decile": "Yes" if top[metric] else "No" for metric in METRICS},
            "top_metric_count": sum(top.values()),
            "rank_sum_display_only": sum(ranks[metric][gene] for metric in METRICS),
            "consensus_hub": "Yes" if sum(top.values()) >= CONSENSUS_MIN else "No",
            "core_disease_count": source["core_disease_count"],
            "core_diseases": source["core_diseases"],
            "modality_count": source["modality_count"],
            "modalities": source["modalities"],
            "hcc_evidence": source["hcc_evidence"],
            "hcc_modalities": source["hcc_modalities"],
        })
    metrics = pd.DataFrame(rows).sort_values(
        ["consensus_hub", "top_metric_count", "rank_sum_display_only", "gene"],
        ascending=[False, False, True, True],
    )
    hubs = metrics.loc[metrics["consensus_hub"] == "Yes"].copy()
    component_rows = []
    for gene in sorted(graph):
        component_id, component_size = membership[gene]
        component_rows.append({
            "network": label, "gene": gene, "component_id": component_id,
            "component_size": component_size,
            "in_largest_connected_component": "Yes" if component_id == 1 else "No",
            "isolated": "Yes" if component_size == 1 else "No",
        })
    component_frame = pd.DataFrame(component_rows)
    summary = {
        "network": label,
        "mapped_nodes": graph.number_of_nodes(),
        "edges": graph.number_of_edges(),
        "components": len(ordered_components),
        "isolates": sum(len(item) == 1 for item in ordered_components),
        "lcc_nodes": lcc.number_of_nodes(),
        "lcc_edges": lcc.number_of_edges(),
        "top_decile_nominal_rank": cutoff,
        "maximal_clique_count": clique_count,
        "maximum_clique_size": maximum_clique_size,
        "consensus_hubs": len(hubs),
    }
    return metrics, hubs, component_frame, summary


def mapping_bias(
    mapping: pd.DataFrame, components_primary: pd.DataFrame, catalogue: pd.DataFrame, biotypes: dict[str, str]
) -> tuple[pd.DataFrame, pd.DataFrame]:
    frame = catalogue.copy()
    frame["mapping_status"] = frame["gene"].map(mapping.set_index("input_gene")["mapping_status"])
    component_lookup = components_primary.set_index("gene")
    frame["in_lcc"] = frame["gene"].map(component_lookup["in_largest_connected_component"]).fillna("No")
    frame["gene_type"] = frame["gene"].map(biotypes).fillna("Unknown")
    frame["protein_coding"] = frame["gene_type"].eq("protein_coding").map({True: "Yes", False: "No"})
    frame["mapped_unique"] = frame["mapping_status"].eq("mapped_unique").map({True: "Yes", False: "No"})
    atomic = frame[[
        "gene", "core_disease_count", "modality_count", "mapping_status", "mapped_unique",
        "in_lcc", "gene_type", "protein_coding", "hcc_evidence",
    ]].copy()
    tests = []
    comparisons = [
        ("mapped_unique_vs_unmapped", frame["mapped_unique"] == "Yes", frame["mapped_unique"] != "Yes"),
        ("LCC_vs_outside_LCC", frame["in_lcc"] == "Yes", frame["in_lcc"] != "Yes"),
    ]
    for comparison, group_a, group_b in comparisons:
        for outcome in ("core_disease_count", "modality_count"):
            a = pd.to_numeric(frame.loc[group_a, outcome], errors="coerce").dropna()
            b = pd.to_numeric(frame.loc[group_b, outcome], errors="coerce").dropna()
            statistic, pvalue = mann_whitney_normal(a.to_numpy(float), b.to_numpy(float))
            tests.append({
                "comparison": comparison, "outcome": outcome, "test": "Mann-Whitney U",
                "group_a_n": len(a), "group_b_n": len(b), "group_a_median": float(a.median()),
                "group_b_median": float(b.median()), "effect": float(a.median() - b.median()),
                "statistic": statistic, "p_raw": pvalue,
            })
        table = np.array([
            [int((group_a & frame["protein_coding"].eq("Yes")).sum()), int((group_a & frame["protein_coding"].eq("No")).sum())],
            [int((group_b & frame["protein_coding"].eq("Yes")).sum()), int((group_b & frame["protein_coding"].eq("No")).sum())],
        ])
        odds, pvalue = fisher_exact_two_sided(table)
        tests.append({
            "comparison": comparison, "outcome": "protein_coding", "test": "Fisher exact",
            "group_a_n": int(group_a.sum()), "group_b_n": int(group_b.sum()),
            "group_a_median": float((group_a & frame["protein_coding"].eq("Yes")).sum() / group_a.sum()),
            "group_b_median": float((group_b & frame["protein_coding"].eq("Yes")).sum() / group_b.sum()),
            "effect": odds, "statistic": odds, "p_raw": pvalue,
        })
    tests_frame = pd.DataFrame(tests)
    tests_frame["q_BH_6_tests"] = bh(tests_frame["p_raw"].to_numpy(float))
    return atomic, tests_frame


def hub_stability(primary_metrics: pd.DataFrame, variants: dict[str, tuple[pd.DataFrame, pd.DataFrame]]) -> pd.DataFrame:
    primary_hubs = set(primary_metrics.loc[primary_metrics["consensus_hub"] == "Yes", "gene"])
    primary_ranks = primary_metrics.set_index("gene")["rank_sum_display_only"]
    rows = []
    for label, (metrics, hubs) in variants.items():
        genes = sorted(set(primary_ranks.index) & set(metrics["gene"]))
        rho = spearman_rho(
            primary_ranks.loc[genes].to_numpy(float),
            metrics.set_index("gene").loc[genes, "rank_sum_display_only"].to_numpy(float),
        )
        hub_set = set(hubs["gene"])
        union = primary_hubs | hub_set
        rows.append({
            "comparison": f"primary_vs_{label}",
            "primary_hubs": len(primary_hubs), "sensitivity_hubs": len(hub_set),
            "hub_overlap": len(primary_hubs & hub_set),
            "hub_jaccard": len(primary_hubs & hub_set) / len(union) if union else 1.0,
            "primary_hub_retention_fraction": len(primary_hubs & hub_set) / len(primary_hubs) if primary_hubs else 1.0,
            "common_ranked_nodes": len(genes), "rank_sum_spearman_rho": rho,
        })
    return pd.DataFrame(rows)


def main() -> None:
    required = [
        PRIMARY_API / "nodes.tsv", PRIMARY_API / "edges_score400.tsv", PRIMARY_API / "mapping.tsv",
        PRIMARY_API / "mapping_raw.json", PRIMARY_API / "network_raw.json", PRIMARY_API / "run_manifest.json",
        SCORE700_API / "nodes.tsv", SCORE700_API / "edges_score700.tsv", SCORE700_API / "network_raw.json",
        EVIDENCE, CATALOGUE, NON_MHC, GTF,
    ]
    missing = [path for path in required if not path.is_file()]
    if missing:
        raise SystemExit("STOP: missing network input(s): " + ", ".join(str(path) for path in missing))
    mcc_self_test()
    catalogue = pd.read_csv(CATALOGUE, sep="\t", dtype=str)
    non_mhc = set(pd.read_csv(NON_MHC, sep="\t", dtype=str)["gene"])
    evidence = pd.read_csv(EVIDENCE, sep="\t", dtype=str)
    evidence = evidence.loc[evidence["trait_id"].isin(CORE)].copy()
    mapping = pd.read_csv(PRIMARY_API / "mapping.tsv", sep="\t", dtype=str)

    graph400, nodes400, edges400 = load_graph(PRIMARY_API / "nodes.tsv", PRIMARY_API / "edges_score400.tsv")
    graph700, _, edges700 = load_graph(SCORE700_API / "nodes.tsv", SCORE700_API / "edges_score700.tsv")
    graph_channel, _, edges_channel = load_graph(
        PRIMARY_API / "nodes.tsv", PRIMARY_API / "edges_score400.tsv",
        lambda frame: (frame["experimental_score"] > 0) | (frame["database_score"] > 0),
    )
    primary_metrics, primary_hubs, primary_components, primary_summary = analyse("score400_all_channels", graph400, catalogue)
    score700_metrics, score700_hubs, score700_components, score700_summary = analyse("score700_all_channels", graph700, catalogue)
    channel_metrics, channel_hubs, channel_components, channel_summary = analyse("score400_experiment_or_database", graph_channel, catalogue)

    for stem, frame in (
        ("primary_score400_node_metrics.tsv", primary_metrics),
        ("primary_score400_consensus_hubs.tsv", primary_hubs),
        ("primary_score400_component_membership.tsv", primary_components),
        ("score700_node_metrics.tsv", score700_metrics),
        ("score700_consensus_hubs.tsv", score700_hubs),
        ("score700_component_membership.tsv", score700_components),
        ("experiment_database_node_metrics.tsv", channel_metrics),
        ("experiment_database_consensus_hubs.tsv", channel_hubs),
        ("experiment_database_component_membership.tsv", channel_components),
    ):
        atomic_tsv(OUT / stem, frame)

    stability = hub_stability(primary_metrics, {
        "score700": (score700_metrics, score700_hubs),
        "experiment_or_database": (channel_metrics, channel_hubs),
    })
    atomic_tsv(OUT / "hub_threshold_channel_stability.tsv", stability)

    biotypes = gene_biotypes()
    mapping_audit, mapping_tests = mapping_bias(mapping, primary_components, catalogue, biotypes)
    mapping_audit["MHC_membership"] = mapping_audit["gene"].isin(non_mhc).map({True: "non-MHC", False: "MHC-dependent"})
    atomic_tsv(OUT / "mapping_and_lcc_opportunity_audit.tsv", mapping_audit)
    atomic_tsv(OUT / "mapping_and_lcc_bias_tests.tsv", mapping_tests)

    lodo_rows = []
    lodo_hub_rows = []
    baseline_hubs = set(primary_hubs["gene"])
    for excluded in CORE:
        retained_evidence = evidence.loc[evidence["trait_id"] != excluded]
        disease_count = retained_evidence.groupby("gene")["trait_id"].nunique()
        retained_genes = set(disease_count.loc[disease_count >= 2].index)
        subgraph = graph400.subgraph(set(graph400) & retained_genes).copy()
        retained_catalogue = catalogue.loc[catalogue["gene"].isin(retained_genes)].copy()
        metrics, hubs, component_frame, summary = analyse(f"leave_out_{excluded}", subgraph, retained_catalogue)
        hub_set = set(hubs["gene"])
        union = baseline_hubs | hub_set
        lodo_rows.append({
            "excluded_trait": excluded,
            "retained_catalogue_genes": len(retained_genes),
            "mapped_nodes": summary["mapped_nodes"], "edges": summary["edges"],
            "lcc_nodes": summary["lcc_nodes"], "lcc_edges": summary["lcc_edges"],
            "consensus_hubs": summary["consensus_hubs"],
            "baseline_hubs_retained": len(baseline_hubs & hub_set),
            "baseline_hub_retention_fraction": len(baseline_hubs & hub_set) / len(baseline_hubs),
            "hub_jaccard_vs_baseline": len(baseline_hubs & hub_set) / len(union) if union else 1.0,
        })
        hubs = hubs.copy()
        hubs.insert(0, "excluded_trait", excluded)
        lodo_hub_rows.append(hubs)
    atomic_tsv(OUT / "leave_one_disease_out_network_summary.tsv", pd.DataFrame(lodo_rows))
    atomic_tsv(OUT / "leave_one_disease_out_consensus_hubs.tsv", pd.concat(lodo_hub_rows, ignore_index=True))

    legacy_rows = []
    if LEGACY_HUBS.is_file():
        legacy = set(pd.read_csv(LEGACY_HUBS, sep="\t", dtype=str)["preferred_gene_symbol"])
        revised = set(primary_hubs["gene"])
        for gene in sorted(legacy | revised):
            legacy_rows.append({
                "gene": gene, "legacy_hub": "Yes" if gene in legacy else "No",
                "revised_hub": "Yes" if gene in revised else "No",
                "retained_in_both": "Yes" if gene in legacy & revised else "No",
            })
        atomic_tsv(OUT / "legacy_revised_hub_comparison.tsv", pd.DataFrame(legacy_rows))

    summary = pd.DataFrame([primary_summary, score700_summary, channel_summary])
    atomic_tsv(OUT / "network_construction_summary.tsv", summary)
    manifest = {
        "analysis_id": "primary_string_network",
        "network_label": "STRING protein functional-association network",
        "species": 9606,
        "add_nodes": 0,
        "primary_score": 0.400,
        "primary_topology": "unweighted undirected LCC",
        "sensitivity_networks": ["score>=0.700", "score>=0.400 and experimental_score>0 or database_score>0"],
        "metrics": list(METRICS),
        "hub_rule": "top decile including ties in at least three of four metrics",
        "hub_rule_interpretation": "consensus centrality heuristic; metrics are correlated and rank sum is display-only",
        "leave_one_disease_out": "membership recomputed, induced zero-added-protein network rebuilt, LCC and centralities recalculated",
        "python": sys.version,
        "networkx": nx.__version__,
        "platform": platform.platform(),
        "thread_budget": 1,
        "inputs": [
            {"path": str(path.relative_to(ROOT)), "sha256": sha256(path), "bytes": path.stat().st_size}
            for path in required
        ],
    }
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "run_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print("NETWORK_ANALYSIS_PASS")
    print(summary.to_string(index=False))
    print("Primary hubs:", ", ".join(primary_hubs["gene"]))


if __name__ == "__main__":
    main()
