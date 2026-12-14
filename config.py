"""Central path configuration for the VDAC2 snRNA-seq re-analysis.

All scripts in scripts/ resolve their inputs and outputs through this module so
that the repository can be cloned to any location and run without editing code.

Override any of these with environment variables if your data live elsewhere:

    VDAC2_ROOT      repository root (default: parent of this file)
    VDAC2_H5AD      full path to GSE169379_MIBC_snSeq.h5ad
    VDAC2_DATA      directory holding the eight legacy result tables
    VDAC2_RESULTS   directory for derived tables
    VDAC2_FIGURES   directory for figures
"""
import os
from pathlib import Path

ROOT = Path(os.environ.get("VDAC2_ROOT", str(Path(__file__).resolve().parent)))
DATA = str(Path(os.environ.get("VDAC2_DATA", str(ROOT / "data"))))
RESULTS = str(Path(os.environ.get("VDAC2_RESULTS", str(ROOT / "results"))))
FIGURES = str(Path(os.environ.get("VDAC2_FIGURES", str(ROOT / "figures"))))
H5AD = str(Path(os.environ.get(
    "VDAC2_H5AD", str(ROOT / "data" / "GSE169379_MIBC_snSeq.h5ad"))))

for _d in (RESULTS, FIGURES):
    os.makedirs(_d, exist_ok=True)


def require_inputs():
    """Fail early with an actionable message if the primary data are missing."""
    import sys
    missing = []
    if not os.path.exists(H5AD):
        missing.append(
            "H5AD count matrix not found: %s\n"
            "  Download GSE169379_MIBC_snSeq.h5ad from GEO (GSE169379) and place it "
            "in data/, or set VDAC2_H5AD to its absolute path." % H5AD)
    for fn in ("VDAC2_DEG_posVSneg.csv", "TCGA_VDAC2_pathway_correlations.csv",
               "GSEA_KEGG_results.csv", "GSEA_Hallmark_results.csv",
               "GSEA_GO_BP_results.csv", "DepMap_VDAC2_codependency.csv",
               "VDAC2_CD8_correlation.csv", "umap_coords.csv"):
        if not os.path.exists(os.path.join(DATA, fn)):
            missing.append("Missing input table in data/: %s" % fn)
    if missing:
        print("INPUT CHECK FAILED:\n  - " + "\n  - ".join(missing), file=sys.stderr)
        sys.exit(2)
