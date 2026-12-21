# Figure redraw archive

This folder preserves the scripts and saved inputs used to redraw manuscript Figures 3–9. These scripts replot existing results; they do not rerun differential expression, enrichment, deconvolution, pseudotime, or ligand–receptor analysis.

## Files

- `redraw_figures.py` redraws Figures 3–7 and 9 from `source_data/`.
- `redraw_singlecell.py` redraws Figure 8 from saved single-cell coordinates and result tables.
- `source_data/` contains 30 copied source and derived files, including the pseudotime gene tables, cell-state expression tables, PPI edge and node tables, and figure inputs.
- `source_data/provenance.json` records the source package and input roles without machine-specific absolute paths.
- `../single-cell/downstream_v3/` contains the downstream state-marker, Enrichr, pseudotime, and LIANA script.

The two original source manifests contained personal absolute paths. They were not copied; their input roles are summarized in `source_data/provenance.json`.

## Replotting

Run these commands from this folder after installing the packages in `requirements.txt`:

```bash
python redraw_figures.py
python redraw_singlecell.py
```

The first command draws Figures 3–7 and 9 by default. The scripts save PDF and PNG files here. No redraw was run as part of this archive update.

## Scope

The replotting scripts reproduce figure layouts from precomputed tables and do not independently rerun upstream statistical analyses.
