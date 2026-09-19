#!/usr/bin/env python3
"""Phase 9: Run the MAGMA gene analysis, 10-kb window plus a gene-body sensitivity."""

import subprocess
import sys
from pathlib import Path

IMPLEMENTATION = Path(__file__).resolve().parents[1] / "workflow_src" / "magma.sh"

if __name__ == "__main__":
    raise SystemExit(subprocess.call(["bash", str(IMPLEMENTATION), *sys.argv[1:]]))
