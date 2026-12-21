# NPC43 downstream single-cell analysis

This folder contains the version 3 downstream analysis script.

## Analyses in the script

- Rank cell-state markers with Scanpy's Wilcoxon test and Benjamini–Hochberg correction.
- Run Enrichr with GO Biological Process 2023, KEGG 2021 Human, and Reactome 2022 libraries.
- Test gene–pseudotime associations with Spearman correlation and Benjamini–Hochberg correction.
- Optionally run LIANA rank-aggregate analysis among untreated states with at least 30 cells.
- Summarize cell-state proportions and map bulk/proteomic candidate genes across states.

These are exploratory cell-level summaries. The script states that individual cells are not independent biological replicates and does not treat the cell-level tests as confirmatory treatment inference.

## Inputs and running

The script reads outputs from `run_single_cell_jupyterhub_fixed.py`; it does not rerun QC, normalization, clustering, UMAP, or Palantir. The required `--run-dir` must contain:

- `adata_all_cells_hvg_fixed.h5ad`
- `adata_ut_full_genes_fixed.h5ad`
- `input_validation.json`
- `run_audit.json`

The H5AD files are not included in this code repository. Obtain or regenerate them from `run_single_cell_jupyterhub_fixed.py` using the public `GSE266679` dataset, and write fresh outputs to a new folder:

```bash
python run_npc43_downstream_clean_v3.py \
  --run-dir /path/to/03_full_with_palantir \
  --out-dir /path/to/new_downstream_output \
  --with-liana
```

Enrichr runs by default and uses an online service. `--skip-enrichment` disables it. `--with-liana` enables LIANA.

Reference versions from the original run environment include Python 3.10.20, Scanpy 1.11.5, GSEApy 1.3.1, and LIANA 1.10.0 (`statsmodels` is also imported for multiple-testing correction).
