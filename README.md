# EBV_NPC

Supplementary analysis code for the manuscript *Exploratory Plasma EBV DNA Stratification Is Associated with a Myeloid-Inflammatory Transcriptional Signature in Recurrent or Metastatic Nasopharyngeal Carcinoma*.

## Contents

- `supplementary_code/` — main analysis and plotting scripts (`01_reanalysis.R`, `02_survival_analysis.R`, `02b_machine_learning.py`, `03_figures.py`).
- `sequencing/` — auxiliary project scripts (`GSE266679` single-cell processing/downstream scripts and upstream deconvolution/WGCNA/survival helpers).
- `experiments/` — auxiliary cytokine and proteomics plotting scripts retained for reference (wet-lab qPCR data and scripts are excluded from the public repository and available from the corresponding author upon reasonable request).

## Required Inputs (`inputs/`) and Reproducibility Scope

No input datasets, derived matrices, result tables, or figures are stored in this repository. **Downloading the public GEO archives alone is not sufficient to run `supplementary_code/01_reanalysis.R` through `03_figures.py` end-to-end**, because several scripts read upstream derived matrices. Place the files below in `inputs/` at the repository root (generated using the upstream/conversion steps below or obtained from the corresponding author upon reasonable request):

| Category | File(s) in `inputs/` | Source / How to Obtain |
|---|---|---|
| **Public GEO downloads** | `GSE224450_RAW.tar`, `GSE224450_series_matrix.txt.gz` | NCBI GEO accession `GSE224450` |
| **Formatted survival table** | `Figure7_survival_input.csv` | Prepared from NCBI GEO `GSE102349` (`GSE102349_NPC_mRNA_processed.txt` merged with survival metadata as in `sequencing/survival analysis/survival_analysis_revised.r`, formatted with columns `description`, `time`, `event_code`, and the 17 survival genes) |
| **Upstream derived metadata** | `GSE224450_technical_metadata.csv` | Extracted from raw `.RCC.gz` file headers inside `GSE224450_RAW.tar` (`accession`, `Date`, `CartridgeID`, `BindingDensity`, `FovCount`, `FovCounted`, etc.) |
| **Upstream deconvolution scores** | `cibersort_results.csv`, `immune_estimate_scores.csv`, `immune_mcpcounter_scores.csv`, `immune_epic_scores.csv`, `immune_quantiseq_scores.csv` | Generated from DESeq2-normalized non-log counts via `sequencing/rna/R/04_immune.R` (`LM22`, 1,000 permutations, quantile normalization disabled) |
| **Derived WGCNA summary (`n = 21`)** | `wgcna_n21.csv` | Generated from `tables/rlog_n21_blind.csv`, `tables/manifest_internal.csv`, and `tables/deseq2_n21_1500.csv` (see **Generating `inputs/wgcna_n21.csv`** below; note that `sequencing/rna/R/07_wgcna.R` targets the `n = 22` workflow and outputs `wgcna_modules.csv` and `wgcna_module_trait.csv`, not `wgcna_n21.csv`) |
| **User-supplied signature matrix** | `LM22.txt` | Obtained under license from the CIBERSORTx portal and placed in `inputs/LM22.txt`, or supplied via an installed `CIBERSORT` R package |
| **Optional static figure panels** | `static_figures/figure3_enrichment_n21.png`, `static_figures/figure4_ppi_n21.png`, `static_figures/supp_fig_s1_n22_audit.png`, `static_figures/supp_fig_s3_wgcna_n21.png` | Precomputed enrichment, PPI, normalization-audit, and WGCNA panels (optional) |

Single-cell reference analyses (`GSE266679`) are organized separately under `sequencing/single-cell/`.

## Generating `inputs/wgcna_n21.csv`

`supplementary_code/02b_machine_learning.py` reads `inputs/wgcna_n21.csv` (columns: `Module`, `Module_ID`, `Color`, `Genes`, `Strict_DEGs`, `Strict_Up`, `Strict_Down`, `r`, `p`, `q`) solely for the multiplicity summary row (`SuppTable_Multiplicity_Audit.csv`). Because `sequencing/rna/R/07_wgcna.R` outputs gene-level (`wgcna_modules.csv`) and trait-level (`wgcna_module_trait.csv`) tables for the `n = 22` pipeline, build `inputs/wgcna_n21.csv` after running `01_reanalysis.R` using the `n = 21` blind-rlog matrix (`tables/rlog_n21_blind.csv`) and strict DEGs (`tables/deseq2_n21_1500.csv`):

```r
library(WGCNA)
rlog21 <- as.matrix(read.csv("tables/rlog_n21_blind.csv", row.names = 1, check.names = FALSE))
man    <- read.csv("tables/manifest_internal.csv", stringsAsFactors = FALSE)
man21  <- man[man$Primary_n21_Included == TRUE, ]
rownames(man21) <- man21$sample
d15    <- read.csv("tables/deseq2_n21_1500.csv", stringsAsFactors = FALSE)

up_genes <- d15$gene[!is.na(d15$padj) & d15$padj < 0.01 & d15$log2FoldChange >  2]
dn_genes <- d15$gene[!is.na(d15$padj) & d15$padj < 0.01 & d15$log2FoldChange < -2]
strict_all <- c(up_genes, dn_genes)

expr_w <- t(rlog21)
good_w <- goodSamplesGenes(expr_w, verbose = 0)
if (!good_w$allOK) expr_w <- expr_w[good_w$goodSamples, good_w$goodGenes, drop = FALSE]

net <- blockwiseModules(
  expr_w, power = 7, networkType = "unsigned", TOMType = "unsigned",
  minModuleSize = 30, mergeCutHeight = 0.25, numericLabels = TRUE,
  pamRespectsDendro = FALSE, saveTOMs = FALSE, verbose = 0
)
mcolors <- labels2colors(net$colors)
trait_w <- data.frame(High_CP = as.numeric(man21[rownames(expr_w), "Group_1500"] == "High_CP"),
                      row.names = rownames(expr_w))
MEs   <- orderMEs(net$MEs)
cor_w <- stats::cor(MEs, trait_w, use = "pairwise.complete.obs")
p_w   <- corPvalueStudent(cor_w, nrow(expr_w))
q_w   <- p.adjust(p_w[, 1], method = "BH")

mod_df <- data.frame(gene = colnames(expr_w), mod_num = net$colors, mod_color = mcolors, stringsAsFactors = FALSE)
w_rows <- do.call(rbind, lapply(seq_len(nrow(cor_w)), function(i) {
  m <- rownames(cor_w)[i]
  num <- as.integer(sub("^ME", "", m))
  sub_g <- mod_df$gene[mod_df$mod_num == num]
  col_nm <- unique(mod_df$mod_color[mod_df$mod_num == num])[1]
  data.frame(
    Module = sprintf("%s (%s)", m, col_nm), Module_ID = m, Color = col_nm,
    Genes = length(sub_g), Strict_DEGs = sum(sub_g %in% strict_all),
    Strict_Up = sum(sub_g %in% up_genes), Strict_Down = sum(sub_g %in% dn_genes),
    r = cor_w[i, 1], p = p_w[i, 1], q = q_w[i], stringsAsFactors = FALSE
  )
}))
write.csv(w_rows, "inputs/wgcna_n21.csv", row.names = FALSE)
```

*(If adapting outputs from a `WGCNA` run formatted like `07_wgcna.R` on `rlog_n21_blind.csv` at fixed `power = 7`, map `wgcna_module_trait.csv` columns `module`, `correlation`, `p_value`, `adjusted_p_value` to `Module_ID`, `r`, `p`, `q`, join module color and gene counts from `wgcna_modules.csv`, and add the `Strict_DEGs`/`Strict_Up`/`Strict_Down` counts from `tables/deseq2_n21_1500.csv`.)*

## Usage

From the repository root, run:

```bash
Rscript supplementary_code/01_reanalysis.R .
Rscript supplementary_code/02_survival_analysis.R .
# Ensure inputs/wgcna_n21.csv is in place (see section above) before 02b:
python3 supplementary_code/02b_machine_learning.py .
python3 supplementary_code/03_figures.py .
```

Outputs are written locally to `tables/` and `figures/` (ignored by Git). `supplementary_code/03_figures.py` dynamically generates 5 figures (`Figure1_Workflow.png`, `Figure2_Clinical_Transcriptomics_and_BOR.png`, `Figure3_Robustness_Collinearity_Purity_Batch.png`, `Figure6_Deconvolution_LM22Coverage_and_Purity.png`, `SuppFig_S5_LOOCV_and_NB_Audit.png`) and copies any present panels from `inputs/static_figures/`, printing explicit `[SKIPPED]` notices for any absent optional static panels.

## Requirements

- **R (>= 4.3):** `DESeq2`, `apeglm`, `pROC`, `car`, `survival`, `survminer`, `ggplot2`, `patchwork`, `WGCNA` (and `CIBERSORT` if not supplying `inputs/LM22.txt`).
- **Python (>= 3.10):** `numpy`, `pandas`, `scikit-learn`, `matplotlib`.

## Contact

Corresponding author: Xiaoming Lyu — xiaomlyu@smu.edu.cn
