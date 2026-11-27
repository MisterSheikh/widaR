# Changelog

## 1.1.0 - 2026-11-27

- Added an R Markdown notebook (`vignette/widaR_C2C12_vignette.Rmd`) and its rendered HTML, running `widaR.R` step by step on the C2C12 dataset.
- Updated repository checks to cover the notebook and rendered HTML.

## 1.0.0 - 2026-07-25

- First public release of the widaR workflow.
- Consolidated the BAM-to-DAR analysis into one annotated `widaR.R` script.
- Added fixed-window counting for insertions, SNFs and fragments.
- Added global-background filtering, efficiency- or composition-bias TMM
  normalization, optional RUVs or RUVr adjustment, edgeR quasi-likelihood
  testing and directional DAR merging.
- Added an example sample sheet, RLE/PCA/MA diagnostics and run metadata.
