#!/usr/bin/env python3
"""Phase 14: Run the MAGMA gene-property analysis across 54 GTEx v8 tissues."""

import runpy
import sys
from pathlib import Path

IMPLEMENTATION = Path(__file__).resolve().parents[1] / "workflow_src" / "tissue_enrichment.py"

if __name__ == "__main__":
    sys.path.insert(0, str(IMPLEMENTATION.parent))
    runpy.run_path(str(IMPLEMENTATION), run_name="__main__")
