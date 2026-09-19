#!/usr/bin/env python3
"""Phase 4: Run LD Score regression: observed-scale heritability, then pairwise correlation."""

import subprocess
import sys
from pathlib import Path

IMPLEMENTATION = Path(__file__).resolve().parents[1] / "workflow_src" / "ldsc.sh"

if __name__ == "__main__":
    raise SystemExit(subprocess.call(["bash", str(IMPLEMENTATION), *sys.argv[1:]]))
