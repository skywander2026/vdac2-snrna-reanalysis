"""Post-reproduction self-check: compare regenerated outputs with the
frozen values reported in the manuscript.

Run after `python run_all.py`. Exits non-zero if any check fails.
"""
import hashlib
import json
import os
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
from config import RESULTS, FIGURES  # noqa: E402

report = {"checks": [], "fail": []}


def chk(name, ok, detail=""):
    report["checks"].append({"check": name, "pass": bool(ok), "detail": detail})
    if not ok:
        report["fail"].append("%s: %s" % (name, detail))


S_path = os.path.join(RESULTS, "reanalysis_summary.json")
chk("reanalysis_summary.json exists", os.path.exists(S_path))
if not os.path.exists(S_path):
    print(json.dumps(report, indent=2))
    sys.exit(1)
S = json.load(open(S_path, encoding="utf-8"))

# ---- core numbers ---------------------------------------------------------
def get(*keys):
    d = S
    for k in keys:
        d = d[k]
    return d

checks = [
    ("matrix shape 67988 x 33538", lambda: get("matrix", "n_cells") == 67988 and get("matrix", "n_genes") == 33538),
    ("X is integer raw counts", lambda: get("matrix", "X_is_raw_integer_counts") is True),
    ("VDAC2 detected 12,623 nuclei", lambda: get("vdac2_detection", "n_positive") == 12623),
    ("epithelial median nUMI 8,003 / 4,094", lambda: get("epithelial_depth_bias", "median_nUMI_positive") == 8003
     and get("epithelial_depth_bias", "median_nUMI_negative") == 4094),
    ("unmatched 3,988 up", lambda: get("epithelial_depth_matching", "n_up_gt_0_25_all") == 3988),
    ("depth-matched 484 up / 349 down", lambda: get("epithelial_depth_matching", "n_up_gt_0_25_matched") == 484
     and get("epithelial_depth_matching", "n_down_lt_m0_25_matched") == 349),
    ("11,817 genes with adjusted p = 0", lambda: get("original_cell_level", "n_padj_eq_zero") == 11817),
    ("patient-level screen 6,463 genes q<0.05", lambda: get("patient_spearman", "n_q_lt_0_05") == 6463),
    ("21-gene OXPHOS rho = 0.559", lambda: abs(get("sn_patient_oxphos", "hgnc_symbol_sensitivity",
                                                   "sensitivity_21gene_mapped", "spearman_rho") - 0.559) < 0.001),
    ("15-gene sensitivity rho = 0.452", lambda: abs(get("sn_patient_oxphos", "hgnc_symbol_sensitivity",
                                                       "primary_15gene", "spearman_rho") - 0.452) < 0.001),
    ("TCGA 6/6 significant after BH", lambda: get("tcga_multiplicity", "n_BH_q_lt_0_05") == 6),
    ("GSEA 0/97, 0/34, 0/3400 at q<0.05", lambda: all(
        get("gsea_reassessment", k, "n_q_lt_0_05") == 0 for k in ("KEGG", "Hallmark", "GO_BP"))),
]
for name, fn in checks:
    try:
        chk(name, bool(fn()))
    except Exception as ex:
        chk(name, False, "%s: %s" % (type(ex).__name__, ex))

# ---- derived tables -------------------------------------------------------
TABLES = ["cell_qc_metrics.csv", "celltype_vdac2_stats.csv",
          "patient_celltype_vdac2.csv", "patient_pseudobulk_log2CPM.csv",
          "patient_pseudobulk_log2CPM.npy", "DEG_patient_spearman.csv",
          "DEG_patient_ttest.csv", "depth_matched_comparison.csv",
          "depth_matched_epithelial.csv", "patient_centering_comparison.csv",
          "patient_vdac2_oxphos.csv", "patient_oxphos_sensitivity.csv",
          "TCGA_pathway_cor_BH.csv"]
for fn in TABLES:
    chk("output table %s" % fn, os.path.getsize(os.path.join(RESULTS, fn)) > 0 if
        os.path.exists(os.path.join(RESULTS, fn)) else False)

# ---- figures --------------------------------------------------------------
pngs = sorted(p.name for p in Path(FIGURES).glob("*.png"))
pdfs = sorted(p.name for p in Path(FIGURES).glob("*.pdf"))
chk("7 PNG figures", len(pngs) == 7, str(pngs))
chk("7 vector PDF figures", len(pdfs) == 7, str(pdfs))
chk("every PNG has a PDF twin", all(p.replace(".png", ".pdf") in pdfs for p in pngs))

# ---- input-table integrity ------------------------------------------------
manifest = ROOT / "MANIFEST.sha256"
if manifest.exists():
    bad = []
    for line in manifest.read_text(encoding="utf-8").splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        h, rel = line.split("  ", 1)
        fp = ROOT / rel
        if not fp.exists():
            bad.append("missing " + rel)
            continue
        if hashlib.sha256(fp.read_bytes()).hexdigest() != h:
            bad.append("changed " + rel)
    chk("SHA256 manifest (inputs + scripts)", not bad, "; ".join(bad[:8]))

out = ROOT / "results" / "release_verification.json"
out.write_text(json.dumps(report, indent=2, ensure_ascii=False), encoding="utf-8")
print("CHECKS: %d   FAIL: %d" % (len(report["checks"]), len(report["fail"])))
for f in report["fail"]:
    print("  FAIL", f)
print("Saved:", out)
sys.exit(1 if report["fail"] else 0)
