#!/usr/bin/env python3
"""Phase 1: Download GWAS Catalog summary statistics and the GTEx v8 prediction models."""

import subprocess
import sys
from pathlib import Path

IMPLEMENTATION = Path(__file__).resolve().parents[1] / "workflow_src" / "download_inputs.sh"

if __name__ == "__main__":
    raise SystemExit(subprocess.call(["bash", str(IMPLEMENTATION), *sys.argv[1:]]))
