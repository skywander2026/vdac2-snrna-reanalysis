"""
Sensitivity check for the patient-level VDAC2-OXPHOS result.

The h5ad uses updated HGNC symbols, so six legacy ATP synthase symbols in the
project's 21-gene OXPHOS set are absent. We map them and recompute the score.
"""
import json
import os
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from config import RESULTS

OUT = RESULTS
pat = pd.read_csv(os.path.join(OUT, "patient_vdac2_oxphos.csv"))
cols = list(pd.read_csv(os.path.join(OUT, "patient_pseudobulk_log2CPM.csv"), nrows=0).columns[1:])
X = np.load(os.path.join(OUT, "patient_pseudobulk_log2CPM.npy")).astype(np.float64)
vi = cols.index("VDAC2")
v = X[:, vi]

LEGACY = ["NDUFS1", "NDUFS2", "NDUFS3", "NDUFS8", "SDHA", "SDHB", "SDHC", "SDHD",
          "UQCRC1", "UQCRC2", "COX4I1", "COX5A", "COX5B", "COX6B1", "COX7A2",
          "ATP5A1", "ATP5B", "ATP5C1", "ATP5D", "ATP5O", "ATP5F1"]
MAP = {"ATP5A1": "ATP5F1A", "ATP5B": "ATP5F1B", "ATP5C1": "ATP5F1C",
       "ATP5D": "ATP5F1D", "ATP5O": "ATP5PO", "ATP5F1": "ATP5PB"}
remapped = [MAP.get(g, g) for g in LEGACY]
present15 = [g for g in LEGACY if g in cols]
present21 = [g for g in remapped if g in cols]
missing = [g for g in remapped if g not in cols]

def score(gl):
    return X[:, [cols.index(g) for g in gl]].mean(axis=1)

def boot(x, y, n=5000, seed=20261105):
    rng = np.random.default_rng(seed)
    out = []
    for _ in range(n):
        k = rng.integers(0, len(x), len(x))
        if len(np.unique(x[k])) >= 3:
            out.append(spearmanr(x[k], y[k]).statistic)
    return [float(np.percentile(out, 2.5)), float(np.percentile(out, 97.5))]

res = {"legacy_21_symbols": LEGACY, "hgnc_map": MAP,
       "present_legacy": present15, "present_after_mapping": present21,
       "still_missing": missing}
for tag, gl in [("primary_15gene", present15), ("sensitivity_21gene_mapped", present21)]:
    s = score(gl)
    r, p = spearmanr(v, s)
    res[tag] = {"n_genes": len(gl), "spearman_rho": float(r), "p": float(p),
                "bootstrap_ci95": boot(v, s)}

with open(os.path.join(OUT, "reanalysis_summary.json"), encoding="utf-8") as fh:
    S = json.load(fh)
S["sn_patient_oxphos"]["hgnc_symbol_sensitivity"] = res
with open(os.path.join(OUT, "reanalysis_summary.json"), "w", encoding="utf-8") as fh:
    json.dump(S, fh, indent=2, ensure_ascii=False)

pd.DataFrame({
    "Patient": pat["Patient"],
    "VDAC2_log2CPM": v,
    "OXPHOS_15gene": score(present15),
    "OXPHOS_21gene_mapped": score(present21),
}).to_csv(os.path.join(OUT, "patient_oxphos_sensitivity.csv"), index=False)

print(json.dumps(res, indent=2, ensure_ascii=False))
