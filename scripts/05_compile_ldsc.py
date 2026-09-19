#!/usr/bin/env python3
"""Phase 5: Compile the genetic-correlation matrices and apply multiple-testing correction."""

import runpy
import sys
from pathlib import Path

IMPLEMENTATION = Path(__file__).resolve().parents[1] / "workflow_src" / "ldsc_summary.py"

if __name__ == "__main__":
    sys.path.insert(0, str(IMPLEMENTATION.parent))
    runpy.run_path(str(IMPLEMENTATION), run_name="__main__")
