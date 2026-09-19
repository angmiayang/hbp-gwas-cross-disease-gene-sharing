#!/usr/bin/env python3
"""Phase 12: Integrate regulatory eGene, MAGMA and TWAS evidence into the cross-disease catalogue."""

import runpy
import sys
from pathlib import Path

IMPLEMENTATION = Path(__file__).resolve().parents[1] / "workflow_src" / "gene_catalogue.py"

if __name__ == "__main__":
    sys.path.insert(0, str(IMPLEMENTATION.parent))
    runpy.run_path(str(IMPLEMENTATION), run_name="__main__")
