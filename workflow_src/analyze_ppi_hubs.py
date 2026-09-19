#!/usr/bin/env python3
"""Calculate score-0.400 LCC centralities and consensus PPI hubs."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import os
import platform
import sys
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path

import networkx as nx


METRICS = ("degree", "betweenness", "closeness", "mcc")
TOP_FRACTION = 0.10
CONSENSUS_MIN_METRICS = 3
MAXIMAL_CLIQUE_LIMIT = 1_000_000


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--project-root", type=Path, default=Path("."))
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=Path("results/gene_integration_expanded/network/centrality_score400"),
    )
    parser.add_argument("--self-test-only", action="store_true")
    return parser.parse_args()


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def read_tsv(path: Path) -> list[dict[str, str]]:
    if not path.is_file():
        raise ValueError(f"Missing input: {path}")
    with path.open(encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict], columns: list[str]) -> None:
    if path.exists():
        raise ValueError(f"Refusing to overwrite: {path}")
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def mcc_scores(graph: nx.Graph) -> tuple[dict[str, int], int, int]:
    scores = {node: 0 for node in graph}
    clique_count = 0
    maximum_clique_size = 0
    for clique in nx.find_cliques(graph):
        clique_count += 1
        if clique_count > MAXIMAL_CLIQUE_LIMIT:
            raise RuntimeError(f"MCC stopped after {MAXIMAL_CLIQUE_LIMIT:,} maximal cliques")
        size = len(clique)
        maximum_clique_size = max(maximum_clique_size, size)
        contribution = math.factorial(size - 1)
        for node in clique:
            scores[node] += contribution
    return scores, clique_count, maximum_clique_size


def self_test() -> None:
    triangle = nx.complete_graph(["A", "B", "C"])
    scores, cliques, maximum = mcc_scores(triangle)
    assert scores == {"A": 2, "B": 2, "C": 2}
    assert cliques == 1 and maximum == 3

    path = nx.path_graph(["A", "B", "C"])
    scores, cliques, maximum = mcc_scores(path)
    assert scores == {"A": 1, "B": 2, "C": 1}
    assert cliques == 2 and maximum == 2


def descending_ranks(values: dict[str, float | int]) -> dict[str, int]:
    ordered = sorted(values.items(), key=lambda item: (-item[1], item[0]))
    ranks: dict[str, int] = {}
    previous_value: float | int | None = None
    current_rank = 0
    for position, (node, value) in enumerate(ordered, start=1):
        if previous_value is None or value != previous_value:
            current_rank = position
            previous_value = value
        ranks[node] = current_rank
    return ranks


def load_graph(nodes_path: Path, edges_path: Path, expected: dict) -> tuple[nx.Graph, dict[str, dict], list[dict]]:
    node_rows = read_tsv(nodes_path)
    edge_rows = read_tsv(edges_path)
    node_by_id = {row["string_id"]: row for row in node_rows}
    if len(node_by_id) != len(node_rows):
        raise ValueError(f"Duplicate STRING node identifiers in {nodes_path}")

    graph = nx.Graph()
    graph.add_nodes_from(node_by_id)
    seen_pairs: set[tuple[str, str]] = set()
    for row in edge_rows:
        source = row["source_string_id"]
        target = row["target_string_id"]
        if source == target:
            raise ValueError(f"Self-loop detected: {source}")
        if source not in node_by_id or target not in node_by_id:
            raise ValueError(f"External edge node detected: {source}, {target}")
        if row["source_input_gene"] != node_by_id[source]["input_gene"]:
            raise ValueError(f"Source gene mapping mismatch: {source}")
        if row["target_input_gene"] != node_by_id[target]["input_gene"]:
            raise ValueError(f"Target gene mapping mismatch: {target}")
        score = float(row["combined_score"])
        if score < 0.400:
            raise ValueError(f"Sub-threshold STRING edge: {source}, {target}, {score}")
        pair = tuple(sorted((source, target)))
        if pair in seen_pairs:
            raise ValueError(f"Duplicate undirected edge: {pair}")
        seen_pairs.add(pair)
        graph.add_edge(source, target, combined_score=score)

    components = sorted(nx.connected_components(graph), key=lambda component: (-len(component), min(component)))
    if not components:
        raise ValueError("Network has no nodes")
    lcc = graph.subgraph(components[0]).copy()
    observed = {
        "nodes": graph.number_of_nodes(),
        "edges": graph.number_of_edges(),
        "lcc_nodes": lcc.number_of_nodes(),
    }
    if observed != expected:
        raise ValueError(f"Network counts changed: expected {expected}, observed {observed}")
    return lcc, node_by_id, edge_rows


def analyze_network(
    label: str,
    nodes_path: Path,
    edges_path: Path,
    evidence_path: Path,
    output_dir: Path,
    expected: dict,
) -> dict:
    lcc, node_by_id, edge_rows = load_graph(nodes_path, edges_path, expected)
    evidence_rows = read_tsv(evidence_path)
    evidence_by_gene = {row["gene_symbol_normalized"]: row for row in evidence_rows}

    degree_raw = dict(lcc.degree())
    degree_centrality = nx.degree_centrality(lcc)
    values: dict[str, dict[str, float | int]] = {
        "degree": degree_raw,
        "betweenness": nx.betweenness_centrality(lcc, normalized=True, weight=None),
        "closeness": nx.closeness_centrality(lcc, distance=None),
    }
    values["mcc"], clique_count, maximum_clique_size = mcc_scores(lcc)
    ranks = {metric: descending_ranks(values[metric]) for metric in METRICS}
    cutoff = math.ceil(TOP_FRACTION * lcc.number_of_nodes())

    output_rows: list[dict] = []
    for string_id in sorted(lcc, key=lambda node: node_by_id[node]["input_gene"]):
        node = node_by_id[string_id]
        gene = node["input_gene"]
        if gene not in evidence_by_gene:
            raise ValueError(f"Missing integrated evidence for {label} gene: {gene}")
        top_flags = {metric: ranks[metric][string_id] <= cutoff for metric in METRICS}
        top_count = sum(top_flags.values())
        evidence = evidence_by_gene[gene]
        output_rows.append(
            {
                "network": label,
                "input_gene": gene,
                "string_id": string_id,
                "preferred_name": node["preferred_name"],
                "degree": degree_raw[string_id],
                "degree_centrality": degree_centrality[string_id],
                "betweenness_centrality": values["betweenness"][string_id],
                "closeness_centrality": values["closeness"][string_id],
                "mcc": values["mcc"][string_id],
                **{f"{metric}_rank": ranks[metric][string_id] for metric in METRICS},
                **{f"{metric}_top_decile": "Yes" if top_flags[metric] else "No" for metric in METRICS},
                "top_metric_count": top_count,
                "rank_sum": sum(ranks[metric][string_id] for metric in METRICS),
                "consensus_hub": "Yes" if top_count >= CONSENSUS_MIN_METRICS else "No",
                "core_modality_count": evidence["core_modality_count"],
                "core_modalities": evidence["core_modalities"],
                "core_disease_count": evidence["core_disease_count"],
                "core_diseases": evidence["core_diseases"],
                "core_evidence_tiers": evidence["core_evidence_tiers"],
                "same_disease_multimodal_support": evidence["same_disease_multimodal_support"],
                "same_disease_multimodal_diseases": evidence["same_disease_multimodal_diseases"],
                "eqtl_diseases": evidence["eqtl_diseases"],
                "magma_diseases": evidence["magma_diseases"],
                "twas_diseases": evidence["twas_diseases"],
                "hcc_evidence": evidence["hcc_evidence"],
                "hcc_modalities": evidence["hcc_modalities"],
                "hcc_tiers": evidence["hcc_tiers"],
            }
        )

    output_rows.sort(
        key=lambda row: (
            row["consensus_hub"] != "Yes",
            -row["top_metric_count"],
            row["rank_sum"],
            row["input_gene"],
        )
    )
    columns = list(output_rows[0])
    hubs = [row for row in output_rows if row["consensus_hub"] == "Yes"]
    prefix = "ppi_a_multimodal" if label == "PPI-A" else "ppi_b_cross_disease"
    write_tsv(output_dir / f"{prefix}_lcc_node_metrics.tsv", output_rows, columns)
    write_tsv(output_dir / f"{prefix}_consensus_hubs.tsv", hubs, columns)

    lcc_edges = [
        row
        for row in edge_rows
        if row["source_string_id"] in lcc and row["target_string_id"] in lcc
    ]
    write_tsv(output_dir / f"{prefix}_lcc_edges.tsv", lcc_edges, list(lcc_edges[0]))

    metric_top_counts = {
        metric: sum(row[f"{metric}_top_decile"] == "Yes" for row in output_rows)
        for metric in METRICS
    }
    hub_fraction = len(hubs) / lcc.number_of_nodes()
    return {
        "label": label,
        "input_nodes": expected["nodes"],
        "input_edges": expected["edges"],
        "lcc_nodes": lcc.number_of_nodes(),
        "lcc_edges": lcc.number_of_edges(),
        "top_decile_nominal_cutoff_rank": cutoff,
        "metric_top_counts_including_ties": metric_top_counts,
        "maximal_clique_count": clique_count,
        "maximum_clique_size": maximum_clique_size,
        "consensus_hub_count": len(hubs),
        "consensus_hub_fraction": hub_fraction,
        "hub_count_gate_pass": 3 <= len(hubs) and hub_fraction <= 0.20,
        "hub_genes": [row["input_gene"] for row in hubs],
        "node_file": str(nodes_path),
        "node_sha256": sha256(nodes_path),
        "edge_file": str(edges_path),
        "edge_sha256": sha256(edges_path),
        "evidence_file": str(evidence_path),
        "evidence_sha256": sha256(evidence_path),
    }


def main() -> int:
    args = parse_args()
    self_test()
    if args.self_test_only:
        print("MCC_SELF_TEST_PASS")
        return 0

    root = args.project_root.resolve()
    output_dir = (root / args.output_dir).resolve() if not args.output_dir.is_absolute() else args.output_dir.resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    planned = [
        output_dir / "ppi_a_multimodal_lcc_node_metrics.tsv",
        output_dir / "ppi_a_multimodal_consensus_hubs.tsv",
        output_dir / "ppi_a_multimodal_lcc_edges.tsv",
        output_dir / "ppi_b_cross_disease_lcc_node_metrics.tsv",
        output_dir / "ppi_b_cross_disease_consensus_hubs.tsv",
        output_dir / "ppi_b_cross_disease_lcc_edges.tsv",
        output_dir / "consensus_hub_overlap.tsv",
        output_dir / "qc_summary.tsv",
        output_dir / "run_manifest.json",
    ]
    existing = [str(path) for path in planned if path.exists()]
    if existing:
        raise ValueError(f"Refusing to overwrite existing outputs: {existing}")

    started = datetime.now(timezone.utc).isoformat(timespec="seconds")
    network_root = root / "results/gene_integration_expanded/network"
    gene_sets = root / "results/gene_integration_expanded/gene_sets"
    summaries = []
    summaries.append(
        analyze_network(
            "PPI-A",
            network_root / "ppi_a_multimodal/string_score400_sensitivity/nodes.tsv",
            network_root / "ppi_a_multimodal/string_score400_sensitivity/edges_score400.tsv",
            gene_sets / "ppi_a_multimodal_non_mhc.tsv",
            output_dir,
            {"nodes": 518, "edges": 1336, "lcc_nodes": 433},
        )
    )
    summaries.append(
        analyze_network(
            "PPI-B",
            network_root / "ppi_b_cross_disease/string_score400_sensitivity/nodes.tsv",
            network_root / "ppi_b_cross_disease/string_score400_sensitivity/edges_score400.tsv",
            gene_sets / "ppi_b_cross_disease_non_mhc.tsv",
            output_dir,
            {"nodes": 128, "edges": 184, "lcc_nodes": 85},
        )
    )

    hub_sets = {summary["label"]: set(summary["hub_genes"]) for summary in summaries}
    all_hubs = sorted(hub_sets["PPI-A"] | hub_sets["PPI-B"])
    overlap_rows = [
        {
            "gene": gene,
            "ppi_a_consensus_hub": "Yes" if gene in hub_sets["PPI-A"] else "No",
            "ppi_b_consensus_hub": "Yes" if gene in hub_sets["PPI-B"] else "No",
            "hub_in_both_networks": "Yes" if gene in hub_sets["PPI-A"] & hub_sets["PPI-B"] else "No",
        }
        for gene in all_hubs
    ]
    write_tsv(
        output_dir / "consensus_hub_overlap.tsv",
        overlap_rows,
        ["gene", "ppi_a_consensus_hub", "ppi_b_consensus_hub", "hub_in_both_networks"],
    )

    qc_rows: list[dict] = []
    for summary in summaries:
        for key, value in summary.items():
            if key.endswith(("_file", "_sha256")) or key == "hub_genes":
                continue
            qc_rows.append(
                {
                    "network": summary["label"],
                    "metric": key,
                    "value": json.dumps(value, sort_keys=True) if isinstance(value, dict) else value,
                }
            )
    qc_rows.extend(
        [
            {"network": "combined", "metric": "hub_union_count", "value": len(all_hubs)},
            {"network": "combined", "metric": "hub_overlap_count", "value": len(hub_sets["PPI-A"] & hub_sets["PPI-B"])},
        ]
    )
    write_tsv(output_dir / "qc_summary.tsv", qc_rows, ["network", "metric", "value"])

    manifest = {
        "started_utc": started,
        "completed_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "analysis": "score-0.400 largest-connected-component consensus hubs",
        "network_topology": "unweighted undirected",
        "string_score_threshold": 0.400,
        "metrics": list(METRICS),
        "mcc_definition": "sum((maximal_clique_size - 1)!) over maximal cliques containing node",
        "top_fraction": TOP_FRACTION,
        "ties_at_cutoff_included": True,
        "consensus_minimum_metrics": CONSENSUS_MIN_METRICS,
        "mcc_self_test": "passed",
        "python": sys.version,
        "networkx": nx.__version__,
        "platform": platform.platform(),
        "thread_budget": 1,
        "thread_environment": {
            key: os.environ.get(key)
            for key in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMEXPR_NUM_THREADS")
        },
        "networks": summaries,
    }
    (output_dir / "run_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    print(json.dumps({"networks": summaries, "hub_overlap": sorted(hub_sets["PPI-A"] & hub_sets["PPI-B"])}, indent=2))
    return 0 if all(summary["hub_count_gate_pass"] for summary in summaries) else 2


if __name__ == "__main__":
    raise SystemExit(main())
