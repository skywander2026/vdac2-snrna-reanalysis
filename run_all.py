"""One-command reproduction of every number and figure in the manuscript.

Usage (from the repository root):
    python run_all.py                 # run all six analysis scripts
    python run_all.py --check-only   # only verify the environment / inputs

The execution order is 01, 02, 03, 04, 06, 05 (NOT numeric order):
script 06 writes the HGNC-remapped OXPHOS sensitivity block into
reanalysis_summary.json, which script 05 needs to draw Figure 4B.

Runtime: ~2-4 min on a desktop with 16 GB RAM; peak memory ~3 GB.
The 1.75 GB h5ad file is NOT distributed with this repository (GitHub's
100 MB per-file limit). See README.md for how to obtain it from GEO.
"""
import os
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
from config import H5AD, DATA, RESULTS, FIGURES, require_inputs  # noqa: E402

SCRIPTS = [
    "01_inspect_h5ad.py",
    "02_read_metadata.py",
    "03_reanalysis.py",
    "04_followup.py",
    "06_oxphos_symbol_sensitivity.py",
    "05_figures.py",
]


def main():
    check_only = "--check-only" in sys.argv
    require_inputs()
    print("Repository root :", ROOT)
    print("Count matrix    :", H5AD, "(%.2f GB)" % (os.path.getsize(H5AD) / 1e9))
    print("Input tables    :", DATA)
    print("Derived outputs :", RESULTS)
    print("Figures         :", FIGURES)
    if check_only:
        print("\nEnvironment OK. Use `python run_all.py` to reproduce everything.")
        return 0

    for fn in SCRIPTS:
        path = ROOT / "scripts" / fn
        print("\n" + "=" * 74)
        print("RUN", fn)
        print("=" * 74, flush=True)
        t0 = time.time()
        r = subprocess.run([sys.executable, str(path)], cwd=str(ROOT))
        if r.returncode != 0:
            print("\nFAILED: %s (exit %d)" % (fn, r.returncode), file=sys.stderr)
            return r.returncode
        print("done in %.1f s" % (time.time() - t0), flush=True)

    print("\n" + "=" * 74)
    print("ALL SIX SCRIPTS COMPLETED. Now run: python verify_release.py")
    print("=" * 74)
    return 0


if __name__ == "__main__":
    sys.exit(main())
