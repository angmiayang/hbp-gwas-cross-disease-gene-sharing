#!/usr/bin/env python3
"""Phase 6: Clump each trait against the 1000 Genomes EUR panel to independent lead variants."""

import subprocess
import sys
from pathlib import Path

IMPLEMENTATION = Path(__file__).resolve().parents[1] / "workflow_src" / "locus_clumping.sh"

if __name__ == "__main__":
    raise SystemExit(subprocess.call(["bash", str(IMPLEMENTATION), *sys.argv[1:]]))
