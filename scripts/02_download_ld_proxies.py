#!/usr/bin/env python3
"""Phase 2: Query LDlink for CEU proxy variants around each regulatory lead SNP."""

import runpy
import sys
from pathlib import Path

IMPLEMENTATION = Path(__file__).resolve().parents[1] / "workflow_src" / "ld_proxies.py"

if __name__ == "__main__":
    sys.path.insert(0, str(IMPLEMENTATION.parent))
    runpy.run_path(str(IMPLEMENTATION), run_name="__main__")
