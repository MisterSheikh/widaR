# Release validation

Version 1.0.0 targets Unix-like operating systems and has been validated on
x86-64 Linux. ARM support has not yet been confirmed.

## Automated checks

The automated checks verify:

- required documentation, licence and citation metadata;
- personal absolute paths, private-token text and unresolved placeholders;
- tracked files larger than 25 MiB;
- successful parsing of `widaR.R`;
- the documented normalization and RUV configuration paths;
- explicit window, filter and merge settings;
- required sample-sheet fields and release metadata.

Run the checks from the repository root:

```bash
python3 tests/check_repository.py
Rscript -e 'parse(file="widaR.R")'
```

GitHub Actions repeats these checks on every push and pull request.

## Runtime validation

The consolidated `widaR.R` script completed runtime smoke tests using indexed,
ATAC-shifted BAM subsets from all seven C2C12 samples. The tests exercised:

- insertion counting with RUVs `k = 1`, `2` and `3`;
- insertion counting with RUVr `k = 2`;
- efficiency- and composition-bias TMM normalization;
- insertion counting with no RUV adjustment;
- SNF counting with no RUV adjustment;
- fragment counting with no RUV adjustment.

For the seven-sample, two-condition design, RUVs `k = 1`, `2` and `3` produced
full-rank final designs with four, three and two residual degrees of freedom,
respectively. A separate four-sample test confirmed that `k = 1` ran with one
residual degree of freedom, while `k = 2` stopped with the intended
zero-residual-degree-of-freedom error.

The consolidated script reproduced validated RUVs `k = 2` reference results
across 3074 retained windows. Coordinates were identical, and the largest
numerical differences in differential statistics were below `5e-11`,
consistent with floating-point variation.

All runtime modes produced the expected BED, TSV, session-information and
diagnostic files. RLE, PCA and MA plots were inspected for readable labels,
complete panels and unclipped content. Reduced-region smoke-test thresholds
were used only to exercise the complete runtime path and were not intended for
biological inference.

A fresh Conda environment was created successfully from `environment.yml`.
Final smoke tests in that environment repeated insertion counting with
efficiency TMM plus RUVs, insertion counting with composition TMM plus RUVr,
SNF counting without RUV adjustment and fragment counting without RUV
adjustment. All four runs completed and produced the expected results,
diagnostics and run metadata.

## Worked example

The C2C12 notebook was run across the complete genome using insertion
counting, efficiency TMM and RUVs k = 2. It reproduced the 37891 DARs reported
in the manuscript, with identical genomic coordinates.

## Validation boundary

The repository begins with coordinate-sorted, indexed, ATAC-shifted BAM files.
It does not validate FASTQ preprocessing, alignment or Tn5 shifting. The
validation therefore covers the documented BAM-to-DAR workflow rather than
upstream read preprocessing.
