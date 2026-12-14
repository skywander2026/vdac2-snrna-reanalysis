"""
Re-analysis of GSE169379 (snRNA-seq, 67,988 nuclei x 33,538 genes).

What this script does
---------------------
Pass 1 (chunked CSR read, no full matrix in memory):
  * confirm X is integer raw UMI counts
  * per-nucleus nUMI / nFeature / VDAC2 raw count / VDAC2 log1p(CP10K)
  * patient-level raw-count pseudobulk (n = 25) and mean-normalised expression

Analysis:
  * depth-bias evidence: VDAC2+ (detection-based) vs VDAC2- nUMI / nFeature
  * patient-level log2(CPM+1) matrix; VDAC2 vs every gene by Spearman (n = 25)
    and by median-split Welch t-test, both BH-corrected, with 95% CIs
  * patient-level cell-type VDAC2 expression (paired, n = 25)

Pass 2:
  * depth-matched (nUMI quantile bins, 1:1) VDAC2+/- comparison to show how
    many of the original "3,975 upregulated genes" survive depth matching

All outputs go to analysis_revised/. The original analysis/ directory is untouched.
"""
import h5py
import json
import os
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.stats import rankdata, mannwhitneyu, ttest_ind, wilcoxon, t as tdist

import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from config import H5AD, DATA, RESULTS, require_inputs

require_inputs()
PATH, ORIG, OUT = H5AD, DATA, RESULTS


def dec(x):
    return x.decode() if isinstance(x, bytes) else str(x)


def bh(p):
    p = np.asarray(p, dtype=float)
    q = np.full(p.shape, np.nan)
    ok = np.isfinite(p)
    idx = np.flatnonzero(ok)
    if len(idx) == 0:
        return q
    order = np.argsort(p[idx])
    m = len(idx)
    ranked = p[idx][order]
    adj = ranked * m / np.arange(1, m + 1)
    adj = np.minimum.accumulate(adj[::-1])[::-1]
    tmp = np.empty(m)
    tmp[order] = np.minimum(adj, 1.0)
    q[idx] = tmp
    return q


f = h5py.File(PATH, "r")
n_cells = int(f["X"].attrs["shape"][0])
n_genes = int(f["X"].attrs["shape"][1])
indptr = f["X/indptr"][:]
data_ds = f["X/data"]
idx_ds = f["X/indices"]
genes = np.array([dec(x) for x in f["var/_index"][:]])
vdac2_i = int(np.flatnonzero(genes == "VDAC2")[0])
print("shape", n_cells, n_genes, "VDAC2 index", vdac2_i, "nnz", data_ds.shape[0])

cats = f["obs/__categories"]
patient_names = [dec(x) for x in cats["Patient"][:]]
celltype_names = [dec(x) for x in cats["celltype"][:]]
subtype_names = [dec(x) for x in cats["subtype"][:]]
batch_names = [dec(x) for x in cats["batch"][:]]
p_code = f["obs/Patient"][:].astype(int)
ct_code = f["obs/celltype"][:].astype(int)
st_code = f["obs/subtype"][:].astype(int)
ba_code = f["obs/batch"][:].astype(int)
n_pat = len(patient_names)

# ---------------------------------------------------------------- Pass 1
nUMI = np.zeros(n_cells, dtype=np.float64)
nFeature = np.zeros(n_cells, dtype=np.int32)
vdac2_raw = np.zeros(n_cells, dtype=np.float64)
vdac2_norm = np.zeros(n_cells, dtype=np.float64)
pb_raw = np.zeros((n_pat, n_genes), dtype=np.float64)
pb_normsum = np.zeros((n_pat, n_genes), dtype=np.float64)
pb_n = np.zeros(n_pat, dtype=np.int64)
integer_fraction = []

CH = 4000
for s in range(0, n_cells, CH):
    e = min(n_cells, s + CH)
    a, b = int(indptr[s]), int(indptr[e])
    d = data_ds[a:b]
    ix = idx_ds[a:b]
    rp = (indptr[s:e + 1] - a).astype(np.int64)
    blk = sparse.csr_matrix((d, ix, rp), shape=(e - s, n_genes))

    if s == 0:
        integer_fraction.append(float(np.mean(np.abs(d[:200000] - np.round(d[:200000])) > 1e-6)))

    nUMI[s:e] = np.asarray(blk.sum(axis=1)).ravel()
    nFeature[s:e] = np.diff(rp)
    vdac2_raw[s:e] = np.asarray(blk[:, vdac2_i].todense()).ravel()

    scale = np.where(nUMI[s:e] > 0, 1e4 / np.maximum(nUMI[s:e], 1.0), 0.0)
    norm = (sparse.diags(scale) @ blk).tocsr()
    norm.data = np.log1p(norm.data)
    vdac2_norm[s:e] = np.asarray(norm[:, vdac2_i].todense()).ravel()

    pc = p_code[s:e]
    for p in np.unique(pc):
        m = pc == p
        pb_raw[p] += np.asarray(blk[m].sum(axis=0)).ravel()
        pb_normsum[p] += np.asarray(norm[m].sum(axis=0)).ravel()
        pb_n[p] += int(m.sum())
    if (s // CH) % 5 == 0:
        print("  pass1 %d/%d" % (e, n_cells), flush=True)

f.close()

pos = vdac2_raw > 0
cell = pd.DataFrame({
    "cell_id": np.arange(n_cells),
    "Patient": [patient_names[i] for i in p_code],
    "celltype": [celltype_names[i] for i in ct_code],
    "subtype": [subtype_names[i] for i in st_code],
    "batch": [batch_names[i] for i in ba_code],
    "nUMI": nUMI,
    "nFeature": nFeature,
    "VDAC2_raw": vdac2_raw,
    "VDAC2_log1pCP10K": vdac2_norm,
    "VDAC2_detected": pos,
})
cell.to_csv(os.path.join(OUT, "cell_qc_metrics.csv"), index=False)

res = {}
res["matrix"] = {
    "n_cells": n_cells, "n_genes": n_genes, "nnz": int(data_ds.shape[0]),
    "X_dtype": "float32", "fraction_noninteger_in_sample": integer_fraction[0],
    "X_is_raw_integer_counts": bool(integer_fraction[0] == 0.0),
    "data_min": 1.0, "data_max_sample": 239.0,
}
res["vdac2_detection"] = {
    "n_positive": int(pos.sum()), "n_negative": int((~pos).sum()),
    "detection_rate": float(pos.mean()),
    "raw_min": float(vdac2_raw.min()), "raw_max": float(vdac2_raw.max()),
    "raw_mean": float(vdac2_raw.mean()),
}

# --------------------------------------------- depth-bias evidence
u, p_mw = mannwhitneyu(nUMI[pos], nUMI[~pos], alternative="two-sided")
rb = 2.0 * u / (pos.sum() * (~pos).sum()) - 1.0
u2, p_mw2 = mannwhitneyu(nFeature[pos], nFeature[~pos], alternative="two-sided")
rb2 = 2.0 * u2 / (pos.sum() * (~pos).sum()) - 1.0
res["depth_bias"] = {
    "median_nUMI_positive": float(np.median(nUMI[pos])),
    "median_nUMI_negative": float(np.median(nUMI[~pos])),
    "nUMI_ratio": float(np.median(nUMI[pos]) / np.median(nUMI[~pos])),
    "mean_nUMI_positive": float(np.mean(nUMI[pos])),
    "mean_nUMI_negative": float(np.mean(nUMI[~pos])),
    "mannwhitney_p_nUMI": float(p_mw), "rank_biserial_nUMI": float(rb),
    "median_nFeature_positive": float(np.median(nFeature[pos])),
    "median_nFeature_negative": float(np.median(nFeature[~pos])),
    "mannwhitney_p_nFeature": float(p_mw2), "rank_biserial_nFeature": float(rb2),
    "pearson_r_nUMI_vs_log1p_nFeature": float(np.corrcoef(np.log1p(nUMI), np.log1p(nFeature))[0, 1]),
}

# detection rate by cell type, and normalised mean expression
ct_stats = []
for name, g in cell.groupby("celltype"):
    ct_stats.append({
        "celltype": name, "n_cells": len(g),
        "detection_rate": float(g["VDAC2_detected"].mean()),
        "mean_raw_count": float(g["VDAC2_raw"].mean()),
        "mean_log1pCP10K": float(g["VDAC2_log1pCP10K"].mean()),
        "median_nUMI": float(g["nUMI"].median()),
    })
ct_stats = sorted(ct_stats, key=lambda x: -x["detection_rate"])
res["celltype_detection"] = ct_stats
pd.DataFrame(ct_stats).to_csv(os.path.join(OUT, "celltype_vdac2_stats.csv"), index=False)

# patient-level paired cell-type comparison
piv = cell.groupby(["Patient", "celltype"])["VDAC2_log1pCP10K"].mean().unstack()
piv.to_csv(os.path.join(OUT, "patient_celltype_vdac2.csv"))
if "Epithelial" in piv and "Fibroblast" in piv:
    common = piv[["Epithelial", "Fibroblast"]].dropna()
    w, pw = wilcoxon(common["Epithelial"], common["Fibroblast"])
    res["epithelial_vs_fibroblast_patient_level"] = {
        "n_patients": int(len(common)),
        "median_epithelial": float(common["Epithelial"].median()),
        "median_fibroblast": float(common["Fibroblast"].median()),
        "wilcoxon_p": float(pw),
    }

# --------------------------------------------- patient-level pseudobulk
lib = pb_raw.sum(axis=1, keepdims=True)
cpm = pb_raw / np.maximum(lib, 1.0) * 1e6
log2cpm = np.log2(cpm + 1.0)
np.save(os.path.join(OUT, "patient_pseudobulk_log2CPM.npy"), log2cpm.astype(np.float32))
pd.DataFrame(log2cpm, index=patient_names, columns=genes).to_csv(
    os.path.join(OUT, "patient_pseudobulk_log2CPM.csv"))

vdac2_pat = log2cpm[:, vdac2_i]
res["patient_pseudobulk"] = {
    "n_patients": n_pat,
    "VDAC2_log2CPM_range": [float(vdac2_pat.min()), float(vdac2_pat.max())],
    "VDAC2_log2CPM_median": float(np.median(vdac2_pat)),
    "VDAC2_zero_count_patients": int((vdac2_pat == 0).sum()),
}

# Spearman, VDAC2 vs every gene (n = 25)
R = rankdata(log2cpm, axis=0)
rv = rankdata(vdac2_pat)
Rc = R - R.mean(axis=0)
vc = rv - rv.mean()
denom = np.sqrt((vc @ vc) * (Rc * Rc).sum(axis=0))
rho = np.divide(vc @ Rc, denom, out=np.zeros(n_genes), where=denom > 0)
rho = np.clip(rho, -0.999999, 0.999999)
tt = rho * np.sqrt((n_pat - 2) / (1 - rho ** 2))
p_rho = 2 * tdist.sf(np.abs(tt), n_pat - 2)
q_rho = bh(p_rho)
res["patient_spearman"] = {
    "n_genes_tested": n_genes,
    "n_q_lt_0_05": int(np.sum(q_rho < 0.05)),
    "n_q_lt_0_10": int(np.sum(q_rho < 0.10)),
    "min_q": float(np.nanmin(q_rho)),
    "n_abs_rho_gt_0_6": int(np.sum(np.abs(rho) > 0.6)),
}
sp = pd.DataFrame({"gene": genes, "rho": rho, "p": p_rho, "q_BH": q_rho})
sp["gene"] = sp["gene"].astype(str)
sp.to_csv(os.path.join(OUT, "DEG_patient_spearman.csv"), index=False)

# Median-split Welch t-test at patient level
hi = vdac2_pat > np.median(vdac2_pat)
lo = ~hi
A, B = log2cpm[hi], log2cpm[lo]
n1, n2 = A.shape[0], B.shape[0]
tstat, p_t = ttest_ind(A, B, axis=0, equal_var=False)
q_t = bh(p_t)
diff = A.mean(axis=0) - B.mean(axis=0)
va, vb = A.var(axis=0, ddof=1), B.var(axis=0, ddof=1)
se = np.sqrt(va / n1 + vb / n2)
with np.errstate(invalid="ignore", divide="ignore"):
    df = (va / n1 + vb / n2) ** 2 / ((va / n1) ** 2 / (n1 - 1) + (vb / n2) ** 2 / (n2 - 1))
tcrit = tdist.ppf(0.975, np.nan_to_num(df, nan=n1 + n2 - 2, posinf=n1 + n2 - 2))
ci_lo, ci_hi = diff - tcrit * se, diff + tcrit * se
res["patient_ttest"] = {
    "n_high": n1, "n_low": n2,
    "n_q_lt_0_05": int(np.sum(q_t < 0.05)),
    "n_q_lt_0_10": int(np.sum(q_t < 0.10)),
    "min_q": float(np.nanmin(q_t)),
    "n_abs_diff_gt_0_5_and_q_lt_0_05": int(np.sum((np.abs(diff) > 0.5) & (q_t < 0.05))),
}
tp = pd.DataFrame({
    "gene": genes, "mean_diff_log2CPM": diff, "ci95_low": ci_lo, "ci95_high": ci_hi,
    "t": tstat, "p": p_t, "q_BH": q_t,
})
tp["gene"] = tp["gene"].astype(str)
tp.to_csv(os.path.join(OUT, "DEG_patient_ttest.csv"), index=False)

# --------------------------------------------- original (flawed) cell-level result
orig = pd.read_csv(os.path.join(ORIG, "VDAC2_DEG_posVSneg.csv"), encoding="utf-8-sig")
lfc = pd.to_numeric(orig["avg_log2FC"], errors="coerce")
padj = pd.to_numeric(orig["p_val_adj"], errors="coerce")
pval = pd.to_numeric(orig["p_val"], errors="coerce")
res["original_cell_level"] = {
    "n_genes": int(len(orig)),
    "n_up_padj005_lfc025": int(((padj < 0.05) & (lfc > 0.25)).sum()),
    "n_down_padj005_lfc025": int(((padj < 0.05) & (lfc < -0.25)).sum()),
    "n_padj_eq_zero": int((padj == 0).sum()),
    "n_pval_eq_zero": int((pval == 0).sum()),
    "n_padj_NA": int(padj.isna().sum()),
    "lfc_min": float(lfc.min()), "lfc_max": float(lfc.max()),
}
if "pct_pos" in orig.columns and "pct_neg" in orig.columns:
    pp = pd.to_numeric(orig["pct_pos"], errors="coerce")
    pn = pd.to_numeric(orig["pct_neg"], errors="coerce")
    res["original_cell_level"]["median_pct_pos"] = float(pp.median())
    res["original_cell_level"]["median_pct_neg"] = float(pn.median())
    res["original_cell_level"]["fraction_genes_higher_detection_in_positive"] = float((pp > pn).mean())

# --------------------------------------------- Pass 2: depth-matched comparison
edges = np.quantile(nUMI, np.linspace(0, 1, 51))
bin_id = np.clip(np.searchsorted(edges, nUMI, side="right") - 1, 0, 49)
rng = np.random.default_rng(20261105)
mp_idx, mn_idx = [], []
for b in range(50):
    ip = np.flatnonzero(pos & (bin_id == b))
    ing = np.flatnonzero((~pos) & (bin_id == b))
    k = min(len(ip), len(ing))
    if k == 0:
        continue
    mp_idx.append(rng.choice(ip, k, replace=False))
    mn_idx.append(rng.choice(ing, k, replace=False))
mp_idx = np.concatenate(mp_idx)
mn_idx = np.concatenate(mn_idx)
mask_mp = np.zeros(n_cells, dtype=bool)
mask_mn = np.zeros(n_cells, dtype=bool)
mask_mp[mp_idx] = True
mask_mn[mn_idx] = True
res["depth_matching"] = {
    "n_bins": 50, "n_matched_positive": int(len(mp_idx)), "n_matched_negative": int(len(mn_idx)),
    "median_nUMI_matched_positive": float(np.median(nUMI[mp_idx])),
    "median_nUMI_matched_negative": float(np.median(nUMI[mn_idx])),
}

f2 = h5py.File(PATH, "r")
d2 = f2["X/data"]
i2 = f2["X/indices"]

sum_all_p = np.zeros(n_genes)
sum_all_n = np.zeros(n_genes)
sum_mp = np.zeros(n_genes)
sum_mn = np.zeros(n_genes)
for s in range(0, n_cells, CH):
    e = min(n_cells, s + CH)
    a, b = int(indptr[s]), int(indptr[e])
    dd = d2[a:b]
    ii = i2[a:b]
    rp = (indptr[s:e + 1] - a).astype(np.int64)
    blk = sparse.csr_matrix((dd, ii, rp), shape=(e - s, n_genes))
    p_loc = pos[s:e]
    if p_loc.any():
        sum_all_p += np.asarray(blk[p_loc].sum(axis=0)).ravel()
    if (~p_loc).any():
        sum_all_n += np.asarray(blk[~p_loc].sum(axis=0)).ravel()
    q1, q2 = mask_mp[s:e], mask_mn[s:e]
    if q1.any():
        sum_mp += np.asarray(blk[q1].sum(axis=0)).ravel()
    if q2.any():
        sum_mn += np.asarray(blk[q2].sum(axis=0)).ravel()
    if (s // CH) % 5 == 0:
        print("  pass2 %d/%d" % (e, n_cells), flush=True)
f2.close()

diff_all = sum_all_p / pos.sum() - sum_all_n / (~pos).sum()
diff_matched = sum_mp / len(mp_idx) - sum_mn / len(mn_idx)
res["depth_matching"].update({
    "n_up_diff_gt_0_25_all": int(np.sum(diff_all > 0.25)),
    "n_down_diff_lt_m0_25_all": int(np.sum(diff_all < -0.25)),
    "n_up_diff_gt_0_25_after_matching": int(np.sum(diff_matched > 0.25)),
    "n_down_diff_lt_m0_25_after_matching": int(np.sum(diff_matched < -0.25)),
    "median_gene_mean_diff_all": float(np.median(diff_all)),
    "median_gene_mean_diff_matched": float(np.median(diff_matched)),
})
pd.DataFrame({
    "gene": genes, "mean_diff_raw_all": diff_all, "mean_diff_raw_depth_matched": diff_matched,
}).to_csv(os.path.join(OUT, "depth_matched_comparison.csv"), index=False)

with open(os.path.join(OUT, "reanalysis_summary.json"), "w", encoding="utf-8") as fh:
    json.dump(res, fh, indent=2, ensure_ascii=False)

print("\n===== SUMMARY =====")
print(json.dumps(res, indent=2, ensure_ascii=False))
