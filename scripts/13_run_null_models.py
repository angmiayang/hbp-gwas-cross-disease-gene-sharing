#!/usr/bin/env python3
"""Phase 13: Run the conditional permutation nulls and the leave-pair-out decomposition."""

import runpy
import sys
from pathlib import Path

IMPLEMENTATION = Path(__file__).resolve().parents[1] / "workflow_src" / "null_models.py"

if __name__ == "__main__":
    sys.path.insert(0, str(IMPLEMENTATION.parent))
    runpy.run_path(str(IMPLEMENTATION), run_name="__main__")
