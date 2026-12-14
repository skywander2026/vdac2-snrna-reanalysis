"""
Follow-up analyses for the re-analysis.

1. Depth-bias + depth-matching restricted to the Epithelial compartment
   (the exact population used by the original DEG analysis).
2. Patient-level global co-variation diagnostics: does per-patient VDAC2
   merely track global expression level / epithelial fraction?
3. A genuinely defensible result: VDAC2 vs OXPHOS score at patient level
   in the snRNA-seq cohort itself (n = 25), with bootstrap CI.
4. Multiplicity-corrected re-reading of the original TCGA / GSEA outputs.
"""
import h5py
import json
import os
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.stats import rankdata, mannwhitneyu, spearmanr, t as tdist

import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from config import H5AD, DATA, RESULTS, require_inputs

require_inputs()
H5, ORIG, OUT = H5AD, DATA, RESULTS


def bh(p):
    p = np.asarray(p, dtype=float)
    q = np.full(p.shape, np.nan)
    idx = np.flatnonzero(np.isfinite(p))
    if not len(idx):
        return q
    order = np.argsort(p[idx])
    m = len(idx)
    adj = p[idx][order] * m / np.arange(1, m + 1)
    adj = np.minimum.accumulate(adj[::-1])[::-1]
    tmp = np.empty(m)
    tmp[order] = np.minimum(adj, 1.0)
    q[idx] = tmp
    return q


def spear_vec(x, Y):
    """Spearman correlation of vector x (n,) with every column of Y (n, G)."""
    n, G = Y.shape
    R = rankdata(Y, axis=0)
    rv = rankdata(x)
    Rc = R - R.mean(axis=0)
    vc = rv - rv.mean()
    den = np.sqrt((vc @ vc) * (Rc * Rc).sum(axis=0))
    rho = np.divide(vc @ Rc, den, out=np.zeros(G), where=den > 0)
    rho = np.clip(rho, -0.999999, 0.999999)
    tt = rho * np.sqrt((n - 2) / (1 - rho ** 2))
    p = 2 * tdist.sf(np.abs(tt), n - 2)
    return rho, p


cell = pd.read_csv(os.path.join(OUT, "cell_qc_metrics.csv"))
cols = pd.read_csv(os.path.join(OUT, "patient_pseudobulk_log2CPM.csv"), nrows=0).columns[1:].to_numpy()
genes = [str(g) for g in cols]
log2cpm = np.load(os.path.join(OUT, "patient_pseudobulk_log2CPM.npy")).astype(np.float64)
pat_names = pd.read_csv(os.path.join(OUT, "patient_pseudobulk_log2CPM.csv"), usecols=[0]).iloc[:, 0].tolist()
vi = genes.index("VDAC2")
vdac2_pat = log2cpm[:, vi]
n_pat = log2cpm.shape[0]

with open(os.path.join(OUT, "reanalysis_summary.json"), encoding="utf-8") as fh:
    res = json.load(fh)

# ------------------------------------------------------------------ 1. epithelial-only depth bias
epi = cell[cell["celltype"] == "Epithelial"].copy()
epos = epi["VDAC2_detected"].to_numpy()
u, p_mw = mannwhitneyu(epi.loc[epos, "nUMI"], epi.loc[~epos, "nUMI"], alternative="two-sided")
rb = 2.0 * u / (epos.sum() * (~epos).sum()) - 1.0
res["epithelial_depth_bias"] = {
    "n_epithelial": int(len(epi)),
    "n_positive": int(epos.sum()), "n_negative": int((~epos).sum()),
    "detection_rate": float(epos.mean()),
    "median_nUMI_positive": float(epi.loc[epos, "nUMI"].median()),
    "median_nUMI_negative": float(epi.loc[~epos, "nUMI"].median()),
    "nUMI_ratio": float(epi.loc[epos, "nUMI"].median() / epi.loc[~epos, "nUMI"].median()),
    "median_nFeature_positive": float(epi.loc[epos, "nFeature"].median()),
    "median_nFeature_negative": float(epi.loc[~epos, "nFeature"].median()),
    "rank_biserial_nUMI": float(rb),
    "mannwhitney_p_nUMI_underflow": bool(p_mw == 0.0),
}

# Epithelial-only depth matching, using the same 50 nUMI quantile bins
nUMI_epi = epi["nUMI"].to_numpy()
edges = np.quantile(nUMI_epi, np.linspace(0, 1, 51))
bid = np.clip(np.searchsorted(edges, nUMI_epi, side="right") - 1, 0, 49)
rng = np.random.default_rng(20261105)
mp, mn = [], []
for b in range(50):
    ip = np.flatnonzero(epos & (bid == b))
    ing = np.flatnonzero((~epos) & (bid == b))
    k = min(len(ip), len(ing))
    if k:
        mp.append(rng.choice(ip, k, replace=False))
        mn.append(rng.choice(ing, k, replace=False))
mp = np.concatenate(mp)
mn = np.concatenate(mn)
cell_ids = epi["cell_id"].to_numpy()
set_mp = set(cell_ids[mp].tolist())
set_mn = set(cell_ids[mn].tolist())
set_pos = set(cell_ids[epos].tolist())
set_epi = set(cell_ids.tolist())

f = h5py.File(H5, "r")
indptr = f["X/indptr"][:]
d_ds, i_ds = f["X/data"], f["X/indices"]
n_cells, n_genes = int(f["X"].attrs["shape"][0]), int(f["X"].attrs["shape"][1])
sum_p, sum_n, sum_mp, sum_mn = [np.zeros(n_genes) for _ in range(4)]
CH = 4000
for s in range(0, n_cells, CH):
    e = min(n_cells, s + CH)
    a, b = int(indptr[s]), int(indptr[e])
    rp = (indptr[s:e + 1] - a).astype(np.int64)
    blk = sparse.csr_matrix((d_ds[a:b], i_ds[a:b], rp), shape=(e - s, n_genes))
    ids = np.arange(s, e)
    m_epi = np.fromiter((x in set_epi for x in ids), bool, count=e - s)
    m_p = m_epi & np.fromiter((x in set_pos for x in ids), bool, count=e - s)
    m_n = m_epi & ~m_p
    m_mp = np.fromiter((x in set_mp for x in ids), bool, count=e - s)
    m_mn = np.fromiter((x in set_mn for x in ids), bool, count=e - s)
    if m_p.any():
        sum_p += np.asarray(blk[m_p].sum(axis=0)).ravel()
    if m_n.any():
        sum_n += np.asarray(blk[m_n].sum(axis=0)).ravel()
    if m_mp.any():
        sum_mp += np.asarray(blk[m_mp].sum(axis=0)).ravel()
    if m_mn.any():
        sum_mn += np.asarray(blk[m_mn].sum(axis=0)).ravel()
f.close()

diff_all = sum_p / len(set_pos) - sum_n / (len(set_epi) - len(set_pos))
diff_m = sum_mp / len(set_mp) - sum_mn / len(set_mn)
res["epithelial_depth_matching"] = {
    "n_matched_per_group": int(len(set_mp)),
    "n_up_gt_0_25_all": int((diff_all > 0.25).sum()),
    "n_down_lt_m0_25_all": int((diff_all < -0.25).sum()),
    "n_up_gt_0_25_matched": int((diff_m > 0.25).sum()),
    "n_down_lt_m0_25_matched": int((diff_m < -0.25).sum()),
    "median_diff_all": float(np.median(diff_all)),
    "median_diff_matched": float(np.median(diff_m)),
}
pd.DataFrame({"gene": genes, "mean_diff_epi_all": diff_all, "mean_diff_epi_depth_matched": diff_m}).to_csv(
    os.path.join(OUT, "depth_matched_epithelial.csv"), index=False)

# ------------------------------------------------------------------ 2. patient-level global co-variation
med = np.median(log2cpm, axis=1)
r_g, p_g = spearmanr(vdac2_pat, med)
epi_frac = cell.groupby("Patient")["celltype"].apply(lambda x: (x == "Epithelial").mean())
epi_frac = epi_frac.reindex(pat_names).to_numpy()
r_e, p_e = spearmanr(vdac2_pat, epi_frac)

centered = log2cpm - med[:, None]
vdac2_c = vdac2_pat - med
rho_raw, p_raw = spear_vec(vdac2_pat, log2cpm)
rho_c, p_c = spear_vec(vdac2_c, centered)
q_raw, q_c = bh(p_raw), bh(p_c)
res["patient_global_covariation"] = {
    "NOTE": "Per-patient median centring on compositional data introduces a shared "
            "negative component across all genes (closure artefact). The centring "
            "results below are DIAGNOSTIC ONLY and are NOT used for any conclusion "
            "in the manuscript.",
    "spearman_vdac2_vs_patient_median_log2CPM": float(r_g),
    "p_vs_median": float(p_g),
    "spearman_vdac2_vs_epithelial_fraction": float(r_e),
    "p_vs_epithelial_fraction": float(p_e),
    "n_q_lt_0_05_uncorrected": int((q_raw < 0.05).sum()),
    "n_q_lt_0_05_after_patient_centering": int((q_c < 0.05).sum()),
    "n_q_lt_0_10_after_patient_centering": int((q_c < 0.10).sum()),
    "median_abs_rho_raw": float(np.median(np.abs(rho_raw))),
    "median_abs_rho_centered": float(np.median(np.abs(rho_c))),
}
pd.DataFrame({"gene": genes, "rho_raw": rho_raw, "q_raw": q_raw,
              "rho_patient_centered": rho_c, "q_centered": q_c}).to_csv(
    os.path.join(OUT, "patient_centering_comparison.csv"), index=False)

# ------------------------------------------------------------------ 3. VDAC2 vs OXPHOS, patient level, snRNA cohort
OXPHOS = ["NDUFS1", "NDUFS2", "NDUFS3", "NDUFS8", "SDHA", "SDHB", "SDHC", "SDHD",
          "UQCRC1", "UQCRC2", "COX4I1", "COX5A", "COX5B", "COX6B1", "COX7A2",
          "ATP5A1", "ATP5B", "ATP5C1", "ATP5D", "ATP5O", "ATP5F1"]
ox_idx = [genes.index(g) for g in OXPHOS if g in genes]
ox_score = log2cpm[:, ox_idx].mean(axis=1)
r_ox, p_ox = spearmanr(vdac2_pat, ox_score)
# bootstrap CI
rng = np.random.default_rng(20261105)
bs = []
for _ in range(5000):
    k = rng.integers(0, n_pat, n_pat)
    if len(np.unique(vdac2_pat[k])) < 3:
        continue
    bs.append(spearmanr(vdac2_pat[k], ox_score[k]).statistic)
res["sn_patient_oxphos"] = {
    "n_patients": n_pat, "n_OXPHOS_genes": len(ox_idx),
    "spearman_rho": float(r_ox), "p": float(p_ox),
    "bootstrap_ci95": [float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))],
    "n_bootstrap": len(bs),
}
# also centred (global-level adjusted)
r_oxc, p_oxc = spearmanr(vdac2_c, ox_score - med)
res["sn_patient_oxphos"]["spearman_rho_patient_centered"] = float(r_oxc)
res["sn_patient_oxphos"]["p_patient_centered"] = float(p_oxc)
pd.DataFrame({"Patient": pat_names, "VDAC2_log2CPM": vdac2_pat,
              "OXPHOS_score_log2CPM": ox_score, "patient_median_log2CPM": med,
              "epithelial_fraction": epi_frac}).to_csv(
    os.path.join(OUT, "patient_vdac2_oxphos.csv"), index=False)

# ------------------------------------------------------------------ 4. multiplicity-corrected legacy outputs
tcga = pd.read_csv(os.path.join(ORIG, "TCGA_VDAC2_pathway_correlations.csv"), encoding="utf-8-sig")
pv = pd.to_numeric(tcga["P"], errors="coerce").to_numpy()
rr = pd.to_numeric(tcga["Rho"], errors="coerce").to_numpy()
q_tcga = bh(pv)
tcga["p_BH_6tests"] = q_tcga
# Fisher z 95% CI (n = 428)
n428 = 428
z = np.arctanh(np.clip(rr, -0.999, 0.999))
se = 1 / np.sqrt(n428 - 3)
tcga["ci95_low"] = np.tanh(z - 1.96 * se)
tcga["ci95_high"] = np.tanh(z + 1.96 * se)
tcga["significant_after_BH"] = q_tcga < 0.05
tcga.to_csv(os.path.join(OUT, "TCGA_pathway_cor_BH.csv"), index=False)
res["tcga_multiplicity"] = {
    "n_tests": 6, "n_significant_before": int((pv < 0.05).sum()),
    "n_BH_q_lt_0_05": int((q_tcga < 0.05).sum()),
    "n_bonferroni_lt_0_05": int((pv < 0.05 / 6).sum()),
    "min_p": float(np.nanmin(pv)), "max_BH_q": float(np.nanmax(q_tcga)),
}

gsea = {}
for name, fn in [("KEGG", "GSEA_KEGG_results.csv"), ("Hallmark", "GSEA_Hallmark_results.csv"),
                 ("GO_BP", "GSEA_GO_BP_results.csv")]:
    df = pd.read_csv(os.path.join(ORIG, fn), encoding="utf-8-sig")
    q = pd.to_numeric(df["p.adjust"], errors="coerce").to_numpy()
    gsea[name] = {
        "rows_output": int(len(df)),
        "n_q_lt_0_05": int((q < 0.05).sum()),
        "n_q_lt_0_30": int((q < 0.30).sum()),
        "min_q": float(np.nanmin(q)),
    }
res["gsea_reassessment"] = gsea

with open(os.path.join(OUT, "reanalysis_summary.json"), "w", encoding="utf-8") as fh:
    json.dump(res, fh, indent=2, ensure_ascii=False)

print(json.dumps({k: res[k] for k in [
    "epithelial_depth_bias", "epithelial_depth_matching",
    "patient_global_covariation", "sn_patient_oxphos",
    "tcga_multiplicity", "gsea_reassessment"]}, indent=2, ensure_ascii=False))
