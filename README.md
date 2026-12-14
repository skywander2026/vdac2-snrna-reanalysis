# VDAC2 snRNA-seq re-analysis — reproduction package

Code and data accompanying:

> **Detection-Based Stratification Inflates Single-Nucleus Differential Expression:
> A Depth-Aware Re-Analysis of VDAC2 in Muscle-Invasive Bladder Cancer**
> Yu Dianjun. Department of Urology, Ningbo Medical Center Lihuili Hospital, Ningbo, China.

This repository reproduces **every number and all seven figures** in the manuscript
from the primary count matrix of GSE169379. It is the object referred to in the
manuscript's *Data and Code Availability* statement.

---

## 1. What this study is (and is not)

A re-analysis of a public single-**nucleus** RNA-seq dataset showing that defining a
"VDAC2-positive" nucleus by `VDAC2 >= 1 UMI` largely stratifies nuclei by library
depth (median 8,003 vs 4,094 UMI) and, combined with cell-level pseudoreplication,
produces a near-unidirectional, genome-wide spurious "upregulation" signal
(3,988 genes up / 5 down; 11,817 genes with adjusted p exactly 0). After 1:1 depth
matching across 50 nUMI quantile bins the asymmetry largely disappears (484 up /
349 down). The one reproducible biological observation is a **descriptive**
VDAC2–OXPHOS co-expression at patient level (Spearman rho = 0.559, n = 25 patients)
and in TCGA-BLCA bulk tissue (rho = 0.697, n = 428).

**No mechanistic, causal, predictive-biomarker or immunotherapy claim is made.**
The manuscript is deliberately written as a methodological audit with explicit
negative results. Please read the Limitations section before reusing any result.

---

## 2. Requirements

| | Version used for the manuscript |
|---|---|
| Python | 3.12.10 |
| numpy | 2.5.4 |
| h5py | 3.16.0 |
| scipy | 1.18.1 |
| pandas | 3.1.1 |
| matplotlib | 3.11.2 |

Install:

```bash
python -m venv .venv
source .venv/bin/activate        # Windows: .venv\Scripts\activate
pip install -r requirements.txt
# or: conda env create -f environment.yml && conda activate vdac2-reanalysis
```

No R installation, no Seurat, no scVI and no external web service are needed.

---

## 3. Data you must obtain yourself

The primary count matrix is **1.75 GB** and cannot be hosted on GitHub
(100 MB per-file limit). It is not redistributed here.

1. Download `GSE169379_MIBC_snSeq.h5ad` from the Gene Expression Omnibus:
   <https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE169379> (Gouin et al.,
   *Nature Communications* 2021;12:4906, doi:10.1038/s41467-021-25103-7).
2. Put it in `data/`, **or** point to it without copying:

```bash
export VDAC2_H5AD=/path/to/GSE169379_MIBC_snSeq.h5ad     # Linux/macOS
set VDAC2_H5AD=D:\data\GSE169379_MIBC_snSeq.h5ad          # Windows cmd
$env:VDAC2_H5AD = "D:\data\GSE169379_MIBC_snSeq.h5ad"     # PowerShell
```

The eight small input tables in `data/` **are** included. They are the legacy
result tables produced by the project's earlier R pipeline and are read (not
recomputed) by scripts 03–05:

| File | Used for |
|---|---|
| `VDAC2_DEG_posVSneg.csv` | the audited, flawed cell-level DEG table (object of the audit) |
| `TCGA_VDAC2_pathway_correlations.csv` | six TCGA-BLCA pathway correlations, re-read with BH/Bonferroni |
| `GSEA_KEGG_results.csv`, `GSEA_Hallmark_results.csv`, `GSEA_GO_BP_results.csv` | re-counted q values |
| `DepMap_VDAC2_codependency.csv` | 23 non-VDAC2 co-dependency estimates |
| `VDAC2_CD8_correlation.csv` | CD8T nuclear fraction per patient |
| `umap_coords.csv` | pre-existing UMAP coordinates, **display only** |

> **Important limitation.** The underlying TCGA-BLCA and DepMap expression
> matrices are NOT included in the delivered project, so the six TCGA
> coefficients and the Chronos distribution could not be recomputed from primary
> data. They are re-read from the result tables with multiplicity correction and
> are treated as ancillary in the manuscript (Methods 2.6, Limitations 4.5).

---

## 4. Reproduce

```bash
python run_all.py --check-only     # verify inputs and environment
python run_all.py                  # ~2-4 min, peak RAM ~3 GB
python verify_release.py           # compare regenerated numbers with the manuscript
```

Execution order is **01 → 02 → 03 → 04 → 06 → 05**. Note that script `06` runs
*before* `05`: it writes the HGNC-remapped 21-gene OXPHOS sensitivity block into
`reanalysis_summary.json`, which `05_figures.py` needs to draw Figure 4B.

| Script | Produces |
|---|---|
| `01_inspect_h5ad.py` | HDF5 structure; proof that `X/data` are integers (raw UMI counts) |
| `02_read_metadata.py` | `obs`/`var` labels, patient / celltype / subtype / batch counts |
| `03_reanalysis.py` | per-nucleus QC metrics, patient pseudobulk, genome-wide Spearman + Welch screens, all-nuclei depth matching |
| `04_followup.py` | epithelial-only depth bias + matching, patient-level confounding diagnostics, 15-gene OXPHOS score, TCGA BH + Fisher z CI |
| `06_oxphos_symbol_sensitivity.py` | HGNC symbol remapping (6 legacy ATP-synthase symbols), 21-gene primary score + bootstrap CI |
| `05_figures.py` | Figures 1–7, 300 dpi PNG + vector PDF, Okabe–Ito palette |
| `verify_release.py` | post-run self-check and `results/release_verification.json` |

All random procedures use **seed 20261105** (`numpy.random.default_rng`).

All paths are resolved by `config.py`; nothing is hardcoded. Optional environment
variables: `VDAC2_ROOT`, `VDAC2_H5AD`, `VDAC2_DATA`, `VDAC2_RESULTS`,
`VDAC2_FIGURES`.

---

## 5. Directory layout

```
code_release/
├── README.md                  this file
├── LICENSE                    MIT
├── CITATION.cff               how to cite this release
├── requirements.txt / environment.yml
├── config.py                  central path configuration
├── run_all.py                 one-command reproduction
├── verify_release.py          post-run self-check
├── ZENODO_METADATA.json       template for a Zenodo deposition
├── MANIFEST.sha256            checksums of input tables and scripts
├── .gitignore
├── scripts/                   six analysis scripts
├── data/                      eight small input tables (h5ad NOT included)
├── results/                   derived tables + reanalysis_summary.json (frozen snapshot)
└── figures/                   Fig1–Fig7, each .png (300 dpi) and .pdf (vector)
```

`results/` and `figures/` contain the **frozen, published versions**. Running
`run_all.py` overwrites them; if you want to keep the originals, copy them first.
`MANIFEST.sha256` covers only inputs and code, so regeneration does not invalidate it.

---

## 6. Key results and where each is computed

| Manuscript value | Source |
|---|---|
| 67,988 nuclei × 33,538 genes; 217,574,056 stored values; `X` = integer UMI counts | `01` / `03`, `results/reanalysis_summary.json → matrix` |
| VDAC2 detected in 12,623 nuclei (18.57%) | `03 → vdac2_detection` |
| Epithelial nUMI median 8,003 vs 4,094; rank-biserial 0.431 | `04 → epithelial_depth_bias` |
| 3,988 up / 5 down → 484 up / 349 down after matching | `04 → epithelial_depth_matching` |
| 11,817 genes with adjusted p = 0 | `03 → original_cell_level` |
| 6,463 / 33,538 genes q<0.05 in patient-level screen (cautionary, not interpreted) | `03 → patient_spearman` |
| VDAC2–OXPHOS rho = 0.559 (21 genes), 0.452 (15-gene sensitivity) | `06 → hgnc_symbol_sensitivity` |
| TCGA rho = 0.697; 6/6 BH significant | `results/TCGA_pathway_cor_BH.csv` |
| GSEA 0/97, 0/34, 0/3,400 at q<0.05 | `04 → gsea_reassessment` |
| DepMap 23 genes, all \|rho\| <= 0.14 | `data/DepMap_VDAC2_codependency.csv` |
| CD8T rho = −0.143, p = 0.495 | `data/VDAC2_CD8_correlation.csv` |

---

## 7. Known limitations of the code itself

- No cell/gene QC filtering, doublet removal, ambient-RNA correction or
  mitochondrial threshold is applied. This is stated in the manuscript.
- Cell-type labels are inherited from GEO `obs` without marker-based validation;
  malignant epithelium is not separated from normal urothelium by inferCNV.
- The UMAP coordinates in `data/umap_coords.csv` come from an earlier pipeline
  built on unnormalised counts; they are used **only for display** and never enter
  any statistical test.
- Per-patient median centring is computed in `04` as a diagnostic but is explicitly
  **NOT** used for inference: subtracting a shared offset from compositional data
  induces spurious correlation among all genes. The JSON carries a `NOTE` saying so.
- Mann–Whitney tests on ~60,000 nuclei underflow to p = 0 in double precision.
  The manuscript reports effect sizes (rank-biserial) and medians instead; no
  p = 0 is ever reported as a valid inference.

---

## 8. Citation and licence

See `CITATION.cff`. Code is released under the **MIT License** (`LICENSE`);
please also cite the original dataset (Gouin et al. 2021) and, where relevant,
the pseudobulk/false-discovery literature (Squair et al. 2021; Murphy & Skene 2022).

When the repository is archived on Zenodo, replace the `doi:` placeholder in the
manuscript's Data Availability Statement and in `CITATION.cff` with the issued DOI.

---

## 9. Contact

Correspondence: Yu Dianjun — dianjun.yu@gmail.com

*Release prepared 2026-11-05. Please open an issue in the repository for
reproducibility problems rather than contacting the journal directly.*
