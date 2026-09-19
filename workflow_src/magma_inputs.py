#!/usr/bin/env python3
"""Stream frozen harmonised GWAS files into MAGMA SNP/P/N inputs."""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import math
import os
import re
from pathlib import Path


RSID = re.compile(r"^rs[0-9]+$")


def args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--project-root", type=Path, required=True)
    parser.add_argument("--traits", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--manifest", type=Path, required=True)
    return parser.parse_args()


def digest(path: Path) -> str:
    value = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            value.update(block)
    return value.hexdigest()


def main() -> int:
    options = args()
    root = options.project_root.resolve()
    traits_path = options.traits if options.traits.is_absolute() else root / options.traits
    output_dir = options.output_dir if options.output_dir.is_absolute() else root / options.output_dir
    manifest_path = options.manifest if options.manifest.is_absolute() else root / options.manifest
    with traits_path.open(newline="") as handle:
        traits = list(csv.DictReader(handle, delimiter="\t"))
    output_dir.mkdir(parents=True, exist_ok=True)
    manifest = []

    for trait in traits:
        source = root / trait["input_path"]
        target = output_dir / f"{trait['trait_id']}.pval.tsv"
        temporary = target.with_suffix(target.suffix + ".partial")
        if not source.is_file():
            raise SystemExit(f"STOP: missing harmonised GWAS: {source}")
        rows = invalid = 0
        n_min = math.inf
        n_max = 0
        p_min = 1.0
        opener = gzip.open if source.suffix == ".gz" else open
        with opener(source, "rt", newline="") as input_handle, temporary.open("w", newline="") as output_handle:
            reader = csv.DictReader(input_handle, delimiter="\t")
            required = {"SNP", "P", "N"}
            if not required.issubset(reader.fieldnames or []):
                raise SystemExit(f"STOP: {source} lacks {sorted(required)}")
            writer = csv.writer(output_handle, delimiter="\t", lineterminator="\n")
            writer.writerow(["SNP", "P", "N"])
            for row in reader:
                rows += 1
                try:
                    p_value = float(row["P"])
                    sample_size_float = float(row["N"])
                    sample_size = int(sample_size_float)
                    valid = RSID.fullmatch(row["SNP"] or "") and 0 < p_value <= 1 and math.isfinite(p_value) and sample_size_float == sample_size and sample_size >= 50
                except (TypeError, ValueError):
                    valid = False
                if not valid:
                    invalid += 1
                    continue
                writer.writerow([row["SNP"], format(p_value, ".12g"), sample_size])
                n_min = min(n_min, sample_size)
                n_max = max(n_max, sample_size)
                p_min = min(p_min, p_value)
        if invalid:
            temporary.unlink(missing_ok=True)
            raise SystemExit(f"STOP: {trait['trait_id']} contains {invalid} invalid MAGMA input rows")
        os.replace(temporary, target)
        manifest.append({
            "trait_id": trait["trait_id"],
            "analysis_scope": trait["analysis_scope"],
            "input_path": str(source.relative_to(root)),
            "output_path": str(target.relative_to(root)),
            "rows": rows,
            "invalid_rows": invalid,
            "n_min": int(n_min),
            "n_max": n_max,
            "p_min": format(p_min, ".12g"),
            "bytes": target.stat().st_size,
            "sha256": digest(target),
            "status": "GO",
        })
        print(f"{trait['trait_id']}: {rows:,} rows, N={int(n_min):,}-{n_max:,}, Pmin={p_min:.3g}")

    manifest_path.parent.mkdir(parents=True, exist_ok=True)
    with manifest_path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(manifest[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(manifest)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
