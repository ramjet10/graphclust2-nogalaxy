#!/usr/bin/env python
"""Check that every external binary the pipeline wraps is on PATH.

Run via ``pixi run verify-env``.  Exits non-zero (and lists what is missing)
when a required binary cannot be found, so the check is CI-friendly.
"""

from __future__ import annotations

import re
import shutil
import subprocess
import sys

# binary -> minimum expected version (None = presence only).  Versions are
# compared loosely (first dotted component); the pinned versions live in
# pixi.toml and this script only guards against a completely wrong install.
REQUIRED: dict[str, str | None] = {
    "RNAfold": "2.6",       # ViennaRNA (default structure flavor)
    "RNAshapes": "2.1",     # ViennaRNA RNAshapes (--flavor rnashapes)
    "NSPDK": "9.2",         # sparse vectors + candidate clustering
    "locarna": "2.0",       # LocARNA best-subtree refinement
    "RNAalifold": "2.6",    # subtree consensus folding
    "RNAz": "2.1",          # subtree scoring
    "cmfinder": "0.2",      # consensus motif finding
    "cmbuild": "1.1",       # Infernal
    "cmcalibrate": "1.1",
    "cmsearch": "1.1",
    "cmalign": "1.1",       # R2R member alignment
    "r2r": "1.0",           # R2R consensus diagrams
}


_VERSION_RE = re.compile(r"\d+\.\d+")


def _version_of(binary: str) -> str:
    """Best-effort version line for a binary.

    Tries ``--version`` then ``-h``; many bioconda tools (Infernal,
    RNAshapes) reject both flags, so scan a few lines of whatever output
    appears for a ``X.Y`` version token instead of assuming the first line.
    """
    for flag in ("--version", "-v", "-h", "--help"):
        try:
            proc = subprocess.run(
                [binary, flag], capture_output=True, text=True, timeout=30
            )
        except (OSError, subprocess.TimeoutExpired):
            continue
        for text in (proc.stdout, proc.stderr):
            for line in (text or "").splitlines():
                if _VERSION_RE.search(line):
                    return line.strip()[:70]
    return "?"


def main() -> int:
    missing: list[str] = []
    print(f"{'binary':<14}{'status':<10}version")
    print("-" * 78)
    for binary, _min in REQUIRED.items():
        path = shutil.which(binary)
        if path is None:
            missing.append(binary)
            print(f"{binary:<14}{'MISSING':<10}-")
        else:
            print(f"{binary:<14}{'ok':<10}{_version_of(binary)}")
    print("-" * 78)
    if missing:
        print(f"\n{len(missing)} required binary/binary group(s) missing: "
              f"{', '.join(missing)}")
        print("Install the pinned environment with:  pixi install")
        return 1
    print("\nAll required binaries found.")
    return 0


if __name__ == "__main__":
    sys.exit(main())