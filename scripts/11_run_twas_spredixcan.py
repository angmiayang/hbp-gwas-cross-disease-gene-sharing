#!/usr/bin/env python3
"""Phase 11: Run S-PrediXcan across the GTEx v8 tissues."""

import subprocess
import sys
from pathlib import Path

IMPLEMENTATION = Path(__file__).resolve().parents[1] / "workflow_src" / "spredixcan.sh"

if __name__ == "__main__":
    raise SystemExit(subprocess.call(["bash", str(IMPLEMENTATION), *sys.argv[1:]]))
