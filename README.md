# EBV_NPC

Supplementary analysis code for the manuscript *Exploratory Plasma EBV DNA Stratification Is Associated with a Myeloid-Inflammatory Transcriptional Signature in Recurrent or Metastatic Nasopharyngeal Carcinoma*.

## Contents

- `supplementary_code/` — main analysis and plotting scripts (`01_reanalysis.R`, `02_survival_analysis.R`, `02b_machine_learning.py`, `03_figures.py`).
- `sequencing/`, `experiments/` — earlier project scripts retained for reference.

## Usage

No input datasets, result tables, or figures are stored in this repository. Download the public datasets from GEO (`GSE224450`, `GSE102349`, `GSE266679`), place the required input files in an `inputs/` directory at the repository root (supply `LM22.txt` locally in `inputs/` or install the `CIBERSORT` R package), and run from the repository root:

```bash
Rscript supplementary_code/01_reanalysis.R .
Rscript supplementary_code/02_survival_analysis.R .
python3 supplementary_code/02b_machine_learning.py .
python3 supplementary_code/03_figures.py .
```

Outputs are written locally to `tables/` and `figures/` (ignored by Git).

## Requirements

- **R (>= 4.3):** `DESeq2`, `apeglm`, `pROC`, `car`, `survival`, `survminer`, `ggplot2`, `patchwork` (and `CIBERSORT` if not supplying `inputs/LM22.txt`).
- **Python (>= 3.10):** `numpy`, `pandas`, `scikit-learn`, `matplotlib`.

## Contact

Corresponding author: Xiaoming Lyu — xiaomlyu@smu.edu.cn
