#!/usr/bin/env python3
"""Phase 15: Build the STRING network and compute centrality and robustness."""

import runpy
import sys
from pathlib import Path

IMPLEMENTATION = Path(__file__).resolve().parents[1] / "workflow_src" / "string_network.py"

if __name__ == "__main__":
    sys.path.insert(0, str(IMPLEMENTATION.parent))
    runpy.run_path(str(IMPLEMENTATION), run_name="__main__")
