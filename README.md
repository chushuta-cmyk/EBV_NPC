# EBV_NPC

Supplementary analysis code for the manuscript *Exploratory Plasma EBV DNA Stratification Is Associated with a Myeloid-Inflammatory Transcriptional Signature in Recurrent or Metastatic Nasopharyngeal Carcinoma*.

## Contents

- `supplementary_code/` — main analysis and plotting scripts (`01_reanalysis.R`, `02_survival_analysis.R`, `02b_machine_learning.py`, `03_figures.py`).
- `sequencing/` — auxiliary project scripts (including `GSE266679` single-cell preprocessing/downstream scripts and upstream deconvolution/WGCNA/survival helpers).
- `experiments/` — auxiliary experimental plotting scripts retained for reference.

## Required Inputs (`inputs/`) and Reproducibility Scope

No input datasets, derived matrices, result tables, or figures are stored in this repository. **Downloading the public GEO archives alone is not sufficient to run `supplementary_code/01_reanalysis.R` through `03_figures.py` end-to-end**, because several scripts read upstream derived matrices (deconvolution scores, WGCNA module table, RCC header metadata, and formatted survival input). Place the files below in `inputs/` at the repository root (generated from the corresponding upstream scripts or obtained from the corresponding author upon reasonable request):

| Category | File(s) in `inputs/` | Source / How to Obtain |
|---|---|---|
| **Public GEO downloads** | `GSE224450_RAW.tar`, `GSE224450_series_matrix.txt.gz` | NCBI GEO accession `GSE224450` |
| **Formatted survival table** | `Figure7_survival_input.csv` | Prepared from NCBI GEO accession `GSE102349` (see `sequencing/survival analysis/`) |
| **Upstream derived matrices** | `GSE224450_technical_metadata.csv` | Extracted from raw `GSE224450` RCC file headers |
| **Upstream derived matrices** | `cibersort_results.csv`, `immune_estimate_scores.csv`, `immune_mcpcounter_scores.csv`, `immune_epic_scores.csv`, `immune_quantiseq_scores.csv` | Generated from DESeq2-normalized non-log counts via `sequencing/rna/R/04_immune.R` (or available upon request) |
| **Upstream derived matrices** | `wgcna_n21.csv` | Generated from `n = 21` blind rlog counts via `sequencing/rna/R/07_wgcna.R` (or available upon request) |
| **User-supplied signature matrix** | `LM22.txt` | Obtained under license from the CIBERSORTx portal and placed in `inputs/LM22.txt`, or supplied via an installed `CIBERSORT` R package |
| **Optional static figure panels** | `static_figures/figure3_enrichment_n21.png`, `static_figures/figure4_ppi_n21.png`, `static_figures/supp_fig_s1_n22_audit.png`, `static_figures/supp_fig_s3_wgcna_n21.png` | Precomputed enrichment, PPI, normalization-audit, and WGCNA panels (optional) |

Single-cell reference analyses (`GSE266679`) are organized separately under `sequencing/single-cell/`.

## Usage

From the repository root, run:

```bash
Rscript supplementary_code/01_reanalysis.R .
Rscript supplementary_code/02_survival_analysis.R .
python3 supplementary_code/02b_machine_learning.py .
python3 supplementary_code/03_figures.py .
```

Outputs are written locally to `tables/` and `figures/` (ignored by Git). `supplementary_code/03_figures.py` dynamically generates 5 figures (`Figure1_Workflow.png`, `Figure2_Clinical_Transcriptomics_and_BOR.png`, `Figure3_Robustness_Collinearity_Purity_Batch.png`, `Figure6_Deconvolution_LM22Coverage_and_Purity.png`, `SuppFig_S5_LOOCV_and_NB_Audit.png`) and copies any present panels from `inputs/static_figures/`, printing explicit `[SKIPPED]` notices for any absent optional static panels.

## Requirements

- **R (>= 4.3):** `DESeq2`, `apeglm`, `pROC`, `car`, `survival`, `survminer`, `ggplot2`, `patchwork` (and `CIBERSORT` if not supplying `inputs/LM22.txt`).
- **Python (>= 3.10):** `numpy`, `pandas`, `scikit-learn`, `matplotlib`.

## Contact

Corresponding author: Xiaoming Lyu — xiaomlyu@smu.edu.cn
