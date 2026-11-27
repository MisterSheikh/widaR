# widaR

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.21579739.svg)](https://doi.org/10.5281/zenodo.21579739)

**Window and Insertion-based Differential Accessibility in R**

widaR is an R workflow for differential accessibility analysis of paired-end
ATAC-seq data. It counts observed Tn5 insertion sites in fixed genomic windows
with `csaw`, filters weak windows against global background, performs
quasi-likelihood differential testing with `edgeR` and merges nearby
significant windows into directional differentially accessible regions (DARs).

The repository intentionally begins with analysis-ready BAM files. Users may
generate those files with their preferred preprocessing workflow. Peak calls
are not required.

## Requirements

- A Unix-like operating system
- Conda
- Paired-end, coordinate-sorted, indexed and ATAC-shifted BAM files
- A genome blacklist BED file
- At least two biological replicates per condition

The release has been validated on x86-64 Linux. ARM support has not yet been
confirmed.

Clone the repository before creating the supplied environment:

```bash
git clone https://github.com/MisterSheikh/widaR.git
cd widaR
conda env create -f environment.yml
conda activate widar
```

## Running widaR

The complete BAM-to-DAR workflow is contained in one annotated script:

```text
widaR.R
```

Make a working copy of the script and sample sheet:

```bash
cp widaR.R my_analysis.R
cp example_samples.tsv my_samples.tsv
```

Edit the `USER SETTINGS` section at the beginning of `my_analysis.R`, then edit
`my_samples.tsv` to provide one BAM path per sample. Set `sample_sheet` in the
script to the corresponding path and run:

```bash
Rscript my_analysis.R
```

Keeping a copy of the edited script with the results provides a direct record
of the settings used for that analysis.

## Worked example notebook

`vignette/widaR_C2C12_vignette.Rmd` demonstrates the C2C12 myoblast
differentiation analysis (GSE195612), with explanations, intermediate results
and diagnostic plots. Open `vignette/widaR_C2C12_vignette.html` in a web
browser to read the example.

To run the notebook, add the rendering packages to the environment and place
the BAM files, their indexes and the mm9 blacklist in `vignette/data/`:

```bash
conda install -n widar -c conda-forge r-rmarkdown pandoc
cd vignette
Rscript -e 'rmarkdown::render("widaR_C2C12_vignette.Rmd")'
```

## Input files

The sample sheet is tab-delimited and contains four columns:

| Column | Meaning |
|---|---|
| `sample_id` | Unique sample name used in outputs |
| `condition` | Biological condition used in the statistical design |
| `replicate` | Replicate label for record keeping; the supplied statistical design uses `condition` |
| `bam` | Path to a coordinate-sorted, indexed, ATAC-shifted BAM |

Relative BAM paths are resolved from the sample-sheet directory. BAMs and the
blacklist must use the same genome assembly and chromosome naming convention.
PCR duplicates should be marked because the template excludes duplicate reads.

## Counting strategies

Set `counting_strategy` in `widaR.R` to:

- `insertions` to count observed shifted 5-prime Tn5 insertion sites
  independently. This is the widaR default.
- `SNFs` to count paired fragments up to 130 bp.
- `fragments` to count paired fragments up to 2000 bp in the csaw workflow.

## Windows, filtering and merging

The supplied settings count adjacent, non-overlapping 50 bp windows because
`window_spacing` equals `window_width`. The initial count filter requires a
minimum count sum across all libraries before a window is returned by
`csaw::windowCounts()`. If the window width is changed, users should consider
scaling this threshold to maintain a comparable nominal count density.

Retained windows must also exceed the estimated global background by the
specified fold change. Significant windows are separated by direction before
merging. `merge_tolerance` specifies the maximum genomic gap that may be
bridged, while `maximum_merged_width` limits the total width of a merged DAR.
With the supplied settings, a gap of up to 50 bp can be bridged.

## Normalization

`normalization_strategy` controls where TMM factors are estimated:

- `efficiency` estimates factors from retained enriched windows. This was used
  for the manuscript benchmark because it most closely matched the peak-based
  TMM workflow being compared.
- `composition` estimates factors from large background bins and applies them
  to the retained windows. This may be preferable when widespread biological
  changes create composition bias.

Neither strategy is universally optimal. Users should consider the expected
biology, inspect the diagnostic plots and evaluate the stability of results.

## Unwanted-variation adjustment

Set `unwanted_variation_method` to:

- `none` for a condition-only edgeR design;
- `RUVs` to estimate unwanted factors from replicate groups;
- `RUVr` to estimate unwanted factors from residuals of an initial
  condition-only edgeR fit.

The supplied RUVs implementation treats samples from the same condition as
replicates and uses all retained windows as empirical control features, matching
the manuscript workflow.

RUVs with `k = 2` was used for the manuscript analyses, but neither RUVs nor
`k = 2` is a universal default. The appropriate method and `k` depend on the
sample size, replicate structure, experimental design and sources of unwanted
variation.

Every returned unwanted factor adds a covariate to the final edgeR design and
normally consumes one residual model degree of freedom. The script reports:

- the requested and returned values of `k`;
- the rank of the biological and final designs;
- the residual degrees of freedom remaining in the final model.

The script stops if the design is rank-deficient or has no residual degrees of
freedom. It does not classify a particular positive value as universally safe
or unsafe.

To assess `k`, run separate copies of the analysis with no RUV adjustment and
with successive values beginning at `k = 1`. Use different output directories
and compare:

- RLE and PCA plots;
- estimated RUV factors and their relationship to biological conditions or
  known batches;
- dispersion estimates, MA plots and p-value behaviour;
- DAR yield, direction and log2-fold-change stability between adjacent values;
- known positive or negative controls and independent biological validation,
  where available.

Choose the smallest value that removes clear unwanted structure while
preserving the expected biological signal. A cleaner PCA plot or a larger
number of significant DARs is not, by itself, evidence that a value of `k` is
appropriate. Known nuisance variables such as a documented batch can generally
be included directly in a statistical design rather than rediscovered through
RUV; extending the supplied two-condition template to a more complex design
requires corresponding changes to the biological design and contrast.

## Outputs

The selected output directory contains:

- all, increased and decreased DARs in BED and TSV format;
- differential statistics for every retained window;
- normalization, RUV, design-rank and region-yield metrics;
- the principal counting, filtering, testing and merging settings used;
- estimated RUV factors when RUVs or RUVr is selected;
- RLE, PCA and MA diagnostic plots;
- R package and session information.

RUV-adjusted pseudo-counts are used only for RLE and PCA diagnostics. The
differential test uses the original counts and includes the estimated factors
as covariates in the edgeR model.

## Citation

For the scientific method and benchmark, cite:

Sheikh AA, Blais A. Improved sensitivity and resolution of ATAC-seq differential DNA accessibility analysis. *bioRxiv*. 2022. <https://doi.org/10.1101/2022.03.16.484118>.

For the software, cite the version used for the analysis. Citation metadata are provided in `CITATION.cff`.

Version 1.0.0 is permanently archived at Zenodo: <https://doi.org/10.5281/zenodo.21579740>. Later releases, starting with 1.1.0 (which adds the worked-example notebook), are archived under the concept DOI below.

The concept DOI <https://doi.org/10.5281/zenodo.21579739> represents all widaR releases.

## Licence

widaR is released under the [MIT License](LICENSE). Third-party R packages
retain their own licences.
