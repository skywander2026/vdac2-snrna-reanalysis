"""
Publication-quality, style-unified figures for the V12 re-analysis.

All figures: white background, dark text, colour-blind-safe Okabe-Ito palette,
300 dpi PNG + vector PDF, 8-10 pt type, no decorative redundancy.
"""
import h5py
import json
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from scipy.stats import spearmanr, mannwhitneyu

import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from config import H5AD, DATA, RESULTS, FIGURES

AN, ORIG, OUT = RESULTS, DATA, FIGURES

C = {
    "Epi": "#0072B2", "Fib": "#E69F00", "Lym": "#009E73",
    "Mye": "#D55E00", "End": "#CC79A7",
    "pos": "#D55E00", "neg": "#0072B2",
    "grey": "#777777", "light": "#CCCCCC", "dark": "#222222",
    "accent": "#009E73",
}
plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 9,
    "axes.titlesize": 10, "axes.labelsize": 9, "xtick.labelsize": 8,
    "ytick.labelsize": 8, "legend.fontsize": 8,
    "axes.edgecolor": "#444444", "axes.linewidth": 0.8,
    "text.color": C["dark"], "axes.labelcolor": C["dark"],
    "xtick.color": C["dark"], "ytick.color": C["dark"],
    "figure.facecolor": "white", "axes.facecolor": "white",
    "savefig.facecolor": "white",
})


def save(fig, name):
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(OUT, name + "." + ext), dpi=300,
                    bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print("saved", name)


def despine(ax):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(axis="y", color="#E8E8E8", lw=0.6, zorder=0)
    ax.set_axisbelow(True)


with open(os.path.join(AN, "reanalysis_summary.json"), encoding="utf-8") as fh:
    S = json.load(fh)
cell = pd.read_csv(os.path.join(AN, "cell_qc_metrics.csv"))
epi = cell[cell["celltype"] == "Epithelial"].copy()
epos = epi["VDAC2_detected"].to_numpy()

# ------------------------------------------------------------------ Fig 1 : UMAP
try:
    um = pd.read_csv(os.path.join(ORIG, "umap_coords.csv"), index_col=0)
    f = h5py.File(H5AD, "r")
    barcodes = [x.decode() if isinstance(x, bytes) else str(x) for x in f["obs/_index"][:]]
    f.close()
    um = um.reindex(barcodes)
    keep = um.notna().all(axis=1).to_numpy() & (np.arange(len(um)) < len(cell))
    xy = um.to_numpy()[keep]
    ct = cell["celltype"].to_numpy()[keep]
    fig, ax = plt.subplots(figsize=(5.2, 4.4))
    for name, col in [("Epithelial", C["Epi"]), ("Fibroblast", C["Fib"]),
                      ("Endothelial", C["End"]), ("Myeloid", C["Mye"]),
                      ("Lymphocyte", C["Lym"])]:
        m = ct == name
        ax.scatter(xy[m, 0], xy[m, 1], s=0.35, c=col, alpha=0.55,
                   edgecolors="none", rasterized=True, label="%s (n=%d)" % (name, m.sum()))
    ax.set_xlabel("UMAP 1")
    ax.set_ylabel("UMAP 2")
    ax.set_title("GSE169379 single-nucleus atlas (67,988 nuclei, 25 patients)")
    leg = ax.legend(markerscale=8, frameon=False, loc="best", fontsize=7)
    for h in leg.legend_handles:
        h.set_alpha(1)
    despine(ax)
    ax.grid(False)
    save(fig, "Fig1_UMAP_celltype")
except Exception as e:
    print("Fig1 skipped:", e)

# ------------------------------------------------------------------ Fig 2 : depth bias + matching
fig, axes = plt.subplots(2, 2, figsize=(9.2, 7.0))
ax = axes[0, 0]
bp = ax.boxplot([np.log10(epi.loc[epos, "nUMI"] + 1), np.log10(epi.loc[~epos, "nUMI"] + 1)],
                tick_labels=["VDAC2 detected", "VDAC2 not detected"],
                patch_artist=True, widths=0.55, showfliers=False,
                medianprops=dict(color="black", lw=1.4))
for b, col in zip(bp["boxes"], [C["pos"], C["neg"]]):
    b.set_facecolor(col)
    b.set_alpha(0.65)
    b.set_edgecolor("#444444")
ax.set_ylabel("log10(nUMI + 1) per nucleus")
ax.set_title("A  Detection status tracks library depth (epithelial nuclei)")
ax.text(0.98, 0.04,
        "median 8,003 vs 4,094 UMI  (ratio 1.95)\nrank-biserial = 0.431",
        transform=ax.transAxes, ha="right", va="bottom", fontsize=7.5,
        bbox=dict(fc="white", ec="#CCCCCC", alpha=0.9))
despine(ax)

ax = axes[0, 1]
bp = ax.boxplot([epi.loc[epos, "nFeature"], epi.loc[~epos, "nFeature"]],
                tick_labels=["VDAC2 detected", "VDAC2 not detected"],
                patch_artist=True, widths=0.55, showfliers=False,
                medianprops=dict(color="black", lw=1.4))
for b, col in zip(bp["boxes"], [C["pos"], C["neg"]]):
    b.set_facecolor(col)
    b.set_alpha(0.65)
    b.set_edgecolor("#444444")
ax.set_ylabel("Genes detected per nucleus")
ax.set_title("B  Detection status tracks gene-detection count")
u_nf, _ = mannwhitneyu(epi.loc[epos, "nFeature"], epi.loc[~epos, "nFeature"], alternative="two-sided")
rb_nf = 2.0 * u_nf / (epos.sum() * (~epos).sum()) - 1.0
ax.text(0.98, 0.04, "median 4,040 vs 2,730 genes\nrank-biserial = %.3f" % rb_nf,
        transform=ax.transAxes, ha="right", va="bottom", fontsize=7.5,
        bbox=dict(fc="white", ec="#CCCCCC", alpha=0.9))
despine(ax)

dm = pd.read_csv(os.path.join(AN, "depth_matched_epithelial.csv"))
ax = axes[1, 0]
bins = np.linspace(-1.5, 1.5, 160)
ax.hist(dm["mean_diff_epi_all"], bins=bins,
        density=True, histtype="step", lw=1.4, color=C["pos"], label="Unmatched (all epithelial nuclei)")
ax.hist(dm["mean_diff_epi_depth_matched"], bins=bins,
        density=True, histtype="step", lw=1.4, color=C["neg"], label="Depth-matched (1:1, 50 nUMI bins)")
ax.set_xlim(-0.8, 0.8)
ax.axvline(0, color="#888888", lw=0.8, ls="--")
ax.set_xlabel("Per-gene difference in mean raw UMI count (VDAC2+ minus VDAC2-)")
ax.set_ylabel("Density")
ax.set_title("C  Genome-wide effect-size distribution")
ax.legend(frameon=False, fontsize=7, loc="upper right")
ax.set_yscale("log")
despine(ax)

ax = axes[1, 1]
cats = ["Unmatched\nup", "Unmatched\ndown", "Depth-matched\nup", "Depth-matched\ndown"]
vals = [S["epithelial_depth_matching"]["n_up_gt_0_25_all"],
        S["epithelial_depth_matching"]["n_down_lt_m0_25_all"],
        S["epithelial_depth_matching"]["n_up_gt_0_25_matched"],
        S["epithelial_depth_matching"]["n_down_lt_m0_25_matched"]]
bars = ax.bar(cats, vals, color=[C["pos"], C["pos"], C["neg"], C["neg"]], width=0.6)
for b, v in zip(bars, vals):
    ax.text(b.get_x() + b.get_width() / 2, v + 90, "{:,}".format(v), ha="center", fontsize=8)
ax.set_ylabel("Genes with |mean difference| > 0.25")
ax.set_title("D  Asymmetry disappears after depth matching")
ax.set_ylim(0, max(vals) * 1.18)
despine(ax)
fig.tight_layout()
save(fig, "Fig2_detection_bias")

# ------------------------------------------------------------------ Fig 3 : cell-type landscape
ctab = pd.DataFrame(S["celltype_detection"])
ctab["detection_pct"] = ctab["detection_rate"] * 100
order = ["Epithelial", "Fibroblast", "Endothelial", "Myeloid", "Lymphocyte"]
ctab = ctab.set_index("celltype").reindex(order).reset_index()
cols = [C["Epi"], C["Fib"], C["End"], C["Mye"], C["Lym"]]
fig, axes = plt.subplots(1, 2, figsize=(9.2, 3.8))
ax = axes[0]
ax.bar(ctab["celltype"], ctab["detection_pct"], color=cols, width=0.62)
for i, (v, n) in enumerate(zip(ctab["detection_pct"], ctab["n_cells"])):
    ax.text(i, v + 0.35, "%.1f%%" % v, ha="center", fontsize=8)
ax.set_ylabel("Nuclei with >=1 VDAC2 UMI (%)")
ax.set_title("A  VDAC2 detection rate by lineage")
ax.set_ylim(0, 23)
plt.setp(ax.get_xticklabels(), rotation=25, ha="right")
despine(ax)

ax = axes[1]
piv = pd.read_csv(os.path.join(AN, "patient_celltype_vdac2.csv"), index_col=0)
piv = piv.reindex(columns=order)
for i, name in enumerate(order):
    y = piv[name].dropna().to_numpy()
    x = np.random.default_rng(20261105 + i).normal(i + 1, 0.075, len(y))
    ax.scatter(x, y, s=9, color=cols[i], alpha=0.6, edgecolors="none", zorder=3)
    ax.hlines(y.mean(), i + 0.72, i + 1.28, color="#222222", lw=1.6, zorder=4)
ax.set_xticks(range(1, 6))
ax.set_xticklabels(order, rotation=25, ha="right")
ax.set_ylabel("Mean VDAC2 log1p(CP10K) per patient")
ax.set_title("B  Patient-level expression (n = 25 patients)")
ax.text(0.5, 0.95, "Epithelial vs Fibroblast: paired Wilcoxon p = 0.075 (n.s.)",
        transform=ax.transAxes, ha="center", va="top", fontsize=7.5)
despine(ax)
fig.tight_layout()
save(fig, "Fig3_celltype_vdac2")

# ------------------------------------------------------------------ Fig 4 : patient-level VDAC2-OXPHOS
po = pd.read_csv(os.path.join(AN, "patient_vdac2_oxphos.csv"))
fig, axes = plt.subplots(1, 2, figsize=(9.2, 3.8))
ax = axes[0]
srt = po.sort_values("VDAC2_log2CPM")
ax.vlines(range(len(srt)), srt["VDAC2_log2CPM"].min() - 0.25, srt["VDAC2_log2CPM"],
          color="#CCCCCC", lw=1.0)
ax.scatter(range(len(srt)), srt["VDAC2_log2CPM"], s=22, color=C["Epi"], zorder=3)
ax.axhline(srt["VDAC2_log2CPM"].median(), color=C["pos"], ls="--", lw=1.0)
ax.set_xlabel("Patients (sorted)")
ax.set_ylabel("VDAC2 log2(CPM + 1), pseudobulk")
ax.set_title("A  Patient-level VDAC2 expression (n = 25)")
ax.set_xticks([])
despine(ax)

ps = pd.read_csv(os.path.join(AN, "patient_oxphos_sensitivity.csv"))
sens = S["sn_patient_oxphos"]["hgnc_symbol_sensitivity"]
main = sens["sensitivity_21gene_mapped"]
alt = sens["primary_15gene"]
ax = axes[1]
x, y = ps["VDAC2_log2CPM"], ps["OXPHOS_21gene_mapped"]
ax.scatter(x, y, s=28, color=C["Epi"], edgecolors="white", linewidths=0.6, zorder=3)
m, b = np.polyfit(x, y, 1)
xs = np.linspace(x.min(), x.max(), 50)
ax.plot(xs, m * xs + b, color=C["pos"], lw=1.2, ls="--")
ax.set_xlabel("VDAC2 log2(CPM + 1), pseudobulk")
ax.set_ylabel("OXPHOS score (21 genes, log2 CPM)")
ax.set_title("B  VDAC2 - OXPHOS co-expression at patient level")
ax.text(0.04, 0.94,
        "Spearman rho = %.3f, p = %.4f\n95%% CI (5,000 bootstrap) = %.3f to %.3f\n"
        "15-gene sensitivity: rho = %.3f, p = %.3f\nlinear fit shown for illustration only"
        % (main["spearman_rho"], main["p"],
           main["bootstrap_ci95"][0], main["bootstrap_ci95"][1],
           alt["spearman_rho"], alt["p"]),
        transform=ax.transAxes, va="top", fontsize=7.2,
        bbox=dict(fc="white", ec="#CCCCCC", alpha=0.9))
despine(ax)
fig.tight_layout()
save(fig, "Fig4_patient_oxphos")

# ------------------------------------------------------------------ Fig 5 : TCGA forest
tc = pd.read_csv(os.path.join(AN, "TCGA_pathway_cor_BH.csv"))
tc = tc.sort_values("Rho")
labels = [x.replace("_", "-") for x in tc["Pathway"]]
fig, ax = plt.subplots(figsize=(6.4, 3.8))
y = np.arange(len(tc))
ax.errorbar(tc["Rho"], y,
            xerr=[tc["Rho"] - tc["ci95_low"], tc["ci95_high"] - tc["Rho"]],
            fmt="o", color=C["Epi"], ecolor=C["Epi"], capsize=3, ms=6, lw=1.2)
for i, (q, rr) in enumerate(zip(tc["p_BH_6tests"], tc["Rho"])):
    ax.text(0.79, i, "q = %.2g" % q, va="center", fontsize=7.5)
ax.axvline(0, color="#888888", lw=0.8)
ax.set_yticks(y)
ax.set_yticklabels(labels)
ax.set_xlim(0, 1.02)
ax.set_xlabel("Spearman rho with VDAC2 (95% CI), TCGA-BLCA n = 428")
ax.set_title("Bulk-tissue replication after multiplicity correction")
ax.text(0.02, 0.98, "All 6 pathways remain significant\nat BH q < 0.05 (5/6 at Bonferroni)",
        transform=ax.transAxes, ha="left", va="top", fontsize=7.5,
        bbox=dict(fc="white", ec="#CCCCCC", alpha=0.9))
despine(ax)
ax.grid(axis="x", color="#E8E8E8", lw=0.6)
ax.grid(axis="y", visible=False)
fig.tight_layout()
save(fig, "Fig5_TCGA_forest")

# ------------------------------------------------------------------ Fig 6 : exploratory analyses
fig, axes = plt.subplots(1, 2, figsize=(9.6, 4.0))
ax = axes[0]
data, names = [], []
for key, fn in [("KEGG (97)", "GSEA_KEGG_results.csv"),
                ("Hallmark (34)", "GSEA_Hallmark_results.csv"),
                ("GO BP (3,400)", "GSEA_GO_BP_results.csv")]:
    df = pd.read_csv(os.path.join(ORIG, fn), encoding="utf-8-sig")
    q = pd.to_numeric(df["p.adjust"], errors="coerce").dropna().to_numpy()
    data.append(q)
    names.append(key)
for i, (q, col) in enumerate(zip(data, [C["Epi"], C["Fib"], C["Lym"]])):
    ax.scatter(np.random.default_rng(100 + i).normal(i + 1, 0.09, len(q)), q,
               s=4, color=col, alpha=0.35, edgecolors="none", zorder=3)
    ax.hlines(np.min(q), i + 0.72, i + 1.28, color="#222222", lw=1.5, zorder=4)
ax.axhline(0.05, color=C["pos"], lw=1.2, ls="--")
ax.set_xticks(range(1, 4))
ax.set_xticklabels(names)
ax.set_ylabel("GSEA adjusted p (BH q)")
ax.set_title("A  No gene set reaches q < 0.05")
ax.set_ylim(-0.02, 1.02)
ax.text(0.5, 0.95, "0 / 97   |   0 / 34   |   0 / 3,400",
        transform=ax.transAxes, ha="center", va="top", fontsize=8, color=C["pos"])
despine(ax)

ax = axes[1]
dp = pd.read_csv(os.path.join(ORIG, "DepMap_VDAC2_codependency.csv"), encoding="utf-8-sig")
dp["Gene"] = dp["Gene"].astype(str).str.replace(r"\s*\(.*\)$", "", regex=True)
dp = dp[dp["Gene"] != "VDAC2"].copy()
dp = dp.sort_values("Spearman_rho")
cols = [C["pos"] if v < 0 else C["neg"] for v in dp["Spearman_rho"]]
ax.barh(range(len(dp)), dp["Spearman_rho"], color=cols, height=0.72)
ax.set_yticks(range(len(dp)))
ax.set_yticklabels(dp["Gene"], fontsize=7)
ax.axvline(0, color="#444444", lw=0.8)
ax.set_xlabel("Spearman rho of Chronos score with VDAC2")
ax.set_title("B  DepMap co-dependency (VDAC2 self-correlation removed)\n"
             "all |rho| <= 0.14; 23 genes, ancillary", fontsize=9)
despine(ax)
ax.grid(axis="x", color="#E8E8E8", lw=0.6)
ax.grid(axis="y", visible=False)
fig.tight_layout()
save(fig, "Fig6_exploratory")

# ------------------------------------------------------------------ Fig 7 : CD8 negative result
cd = pd.read_csv(os.path.join(ORIG, "VDAC2_CD8_correlation.csv"), encoding="utf-8-sig")
r, p = spearmanr(cd["VDAC2_Epi"], cd["CD8_Ratio"])
z = np.arctanh(np.clip(r, -0.999, 0.999))
se = 1 / np.sqrt(len(cd) - 3)
ci = (np.tanh(z - 1.96 * se), np.tanh(z + 1.96 * se))
fig, ax = plt.subplots(figsize=(5.0, 3.8))
ax.scatter(cd["VDAC2_Epi"], cd["CD8_Ratio"], s=30, color=C["Epi"],
           edgecolors="white", linewidths=0.6, zorder=3)
ax.set_xlabel("Mean VDAC2 raw UMI count in epithelial nuclei")
ax.set_ylabel("CD8T nuclei / all nuclei (per patient)")
ax.set_title("No association with CD8T nuclear fraction")
ax.text(0.04, 0.94,
        "n = 25 patients\nSpearman rho = %.3f, p = %.3f\n95%% CI = %.3f to %.3f"
        % (r, p, ci[0], ci[1]),
        transform=ax.transAxes, va="top", fontsize=8,
        bbox=dict(fc="white", ec="#CCCCCC", alpha=0.9))
despine(ax)
fig.tight_layout()
save(fig, "Fig7_CD8_correlation")

print("DONE")
