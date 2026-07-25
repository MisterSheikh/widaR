#!/usr/bin/env Rscript

###############################################################################
# widaR: Window and Insertion-based Differential Accessibility in R
#
# This script starts from coordinate-sorted, indexed and
# ATAC-shifted paired-end BAM files. It counts Tn5 insertions or fragments in
# fixed genomic windows with csaw, filters weak windows against global
# background, performs edgeR quasi-likelihood testing and merges nearby
# significant windows into directional differentially accessible regions
# (DARs).
#
# Read the USER SETTINGS section carefully before running the script. The
# supplied values reproduce important choices from the manuscript workflow,
# but normalization and unwanted-variation settings must be assessed for each
# dataset and experimental design.
###############################################################################

##### USER SETTINGS ############################################################

# A short label used as the prefix for result files.
analysis_name <- "my_widar_analysis"

# Tab-delimited sample sheet. See example_samples.tsv.
sample_sheet <- "example_samples.tsv"

# All outputs are written below this directory.
output_directory <- "results/my_widar_analysis"

# BED file containing regions that should be excluded from the analysis.
# The chromosome names and genome assembly must match the BAM files.
blacklist_bed <- "/path/to/genome-blacklist.bed"

# Chromosomes to analyze. This example is appropriate for mouse mm10/mm39
# chromosome naming; revise it for the genome assembly used in your BAM files.
chromosomes <- paste0("chr", c(1:19, "X", "Y"))

# Counting strategy:
#   "insertions" - count each observed shifted Tn5 insertion independently.
#   "SNFs"       - count paired fragments up to 130 bp.
#   "fragments"  - count paired fragments up to 2000 bp.
counting_strategy <- "insertions"

# Local windows are adjacent when spacing equals width.
window_width <- 50L
window_spacing <- window_width

# Minimum count sum across all libraries required for a window to be returned
# by csaw::windowCounts(). Users may need to adjust this for sequencing depth.
# If window_width is changed, consider scaling this threshold with width to
# maintain a comparable nominal count density.
initial_count_filter <- 50

# Large genomic bins estimate global background. Local windows must exceed
# this background by the specified fold enrichment to be retained.
background_bin_width <- 10000L
background_fold_change <- 5

# TMM normalization strategy:
#   "efficiency"  - estimate factors from retained enriched windows.
#   "composition" - estimate factors from large background bins and apply
#                   them to the retained windows.
#
# Efficiency-bias normalization was used for the manuscript benchmark because
# it most closely matched the peak-based TMM workflow being compared. In some
# datasets, especially when widespread differential accessibility produces a
# composition bias, background-bin normalization may be more appropriate.
normalization_strategy <- "efficiency"

# Unwanted-variation adjustment:
#   "none" - condition-only edgeR design.
#   "RUVs" - estimate unwanted factors from biological replicate groups.
#   "RUVr" - estimate unwanted factors from residuals of an initial edgeR fit.
#
# RUV adjustment is optional and should be used only when supported by the
# dataset and diagnostic review.
unwanted_variation_method <- "RUVs"

# Number of unwanted factors requested from RUVSeq. k = 2 was selected for the
# manuscript analyses after comparing no RUV adjustment with k = 1, 2 and 3.
# It is not a universal recommendation. Larger k values consume additional
# model degrees of freedom and may remove biological signal as well as
# unwanted variation. See README.md for selection guidance.
ruv_k <- 2L

# Biological comparison written using condition names from the sample sheet.
# The left side is the numerator, so positive log2FC indicates greater
# accessibility in "treatment" than "control".
contrast_text <- "treatment-control"

# Window-level significance thresholds used before directional merging.
fdr_threshold <- 0.05
log2fc_threshold <- 1

# Maximum genomic gap between same-direction significant windows that may be
# bridged during merging. With the supplied 50 bp windows, this reproduces the
# manuscript setting and can bridge one intervening 50 bp interval.
merge_tolerance <- window_width

# Maximum width of a merged DAR. Windows are merged separately for increasing
# and decreasing accessibility.
maximum_merged_width <- 5000L

# Robust quasi-likelihood fitting can reduce the influence of outlier windows.
# FALSE matches the main manuscript workflow.
robust_ql_fit <- FALSE

# Number of workers used during BAM counting on a Unix-like operating system.
workers <- 8L

##### END USER SETTINGS ########################################################

##### Package and input checks #################################################

required_packages <- c(
    "BiocParallel",
    "csaw",
    "edgeR",
    "GenomicRanges",
    "KernSmooth",
    "limma",
    "rtracklayer",
    "RUVSeq",
    "SummarizedExperiment"
)
missing_packages <- required_packages[
    !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages)) {
    stop(
        "Missing required R packages: ",
        paste(missing_packages, collapse = ", "),
        "\nCreate the supplied Conda environment before running widaR.",
        call. = FALSE
    )
}

is_positive_integer <- function(value) {
    length(value) == 1L &&
        is.finite(value) &&
        value >= 1 &&
        value == as.integer(value)
}

is_non_negative_integer <- function(value) {
    length(value) == 1L &&
        is.finite(value) &&
        value >= 0 &&
        value == as.integer(value)
}

if (!is_positive_integer(window_width) ||
        !is_positive_integer(window_spacing) ||
        !is_positive_integer(background_bin_width) ||
        !is_positive_integer(maximum_merged_width) ||
        !is_positive_integer(workers)) {
    stop("Window, background, merge-width and worker settings must be positive integers.")
}
if (!is_non_negative_integer(initial_count_filter)) {
    stop("initial_count_filter must be a non-negative integer.", call. = FALSE)
}
if (!is_non_negative_integer(merge_tolerance)) {
    stop("merge_tolerance must be a non-negative integer.", call. = FALSE)
}
if (maximum_merged_width < window_width) {
    stop(
        "maximum_merged_width must be at least as large as window_width.",
        call. = FALSE
    )
}
if (!is.finite(background_fold_change) || background_fold_change <= 1) {
    stop("background_fold_change must be greater than 1.", call. = FALSE)
}
if (!is.finite(fdr_threshold) || fdr_threshold <= 0 || fdr_threshold >= 1) {
    stop("fdr_threshold must be between 0 and 1.", call. = FALSE)
}
if (!is.finite(log2fc_threshold) || log2fc_threshold < 0) {
    stop("log2fc_threshold must be non-negative.", call. = FALSE)
}
if (!is.character(analysis_name) ||
        length(analysis_name) != 1L ||
        !grepl("^[A-Za-z0-9][A-Za-z0-9._-]*$", analysis_name)) {
    stop(
        "analysis_name must contain only letters, numbers, periods, ",
        "underscores and hyphens, and must begin with a letter or number.",
        call. = FALSE
    )
}
if (!is.character(chromosomes) ||
        !length(chromosomes) ||
        anyNA(chromosomes) ||
        any(!nzchar(trimws(chromosomes)))) {
    stop("chromosomes must contain at least one chromosome name.", call. = FALSE)
}

counting_strategy <- tolower(counting_strategy)
if (!counting_strategy %in% c("insertions", "snfs", "fragments")) {
    stop(
        "counting_strategy must be insertions, SNFs or fragments.",
        call. = FALSE
    )
}

normalization_strategy <- tolower(normalization_strategy)
if (!normalization_strategy %in% c("efficiency", "composition")) {
    stop(
        "normalization_strategy must be efficiency or composition.",
        call. = FALSE
    )
}

unwanted_variation_method <- tolower(unwanted_variation_method)
if (!unwanted_variation_method %in% c("none", "ruvs", "ruvr")) {
    stop(
        "unwanted_variation_method must be none, RUVs or RUVr.",
        call. = FALSE
    )
}
if (unwanted_variation_method != "none" && !is_positive_integer(ruv_k)) {
    stop(
        "ruv_k must be a positive integer when RUVs or RUVr is selected.",
        call. = FALSE
    )
}

sample_sheet <- normalizePath(path.expand(sample_sheet), mustWork = TRUE)
blacklist_bed <- normalizePath(path.expand(blacklist_bed), mustWork = TRUE)
output_directory <- path.expand(output_directory)
dir.create(output_directory, recursive = TRUE, showWarnings = FALSE)

samples <- read.delim(
    sample_sheet,
    stringsAsFactors = FALSE,
    check.names = FALSE
)
required_columns <- c("sample_id", "condition", "replicate", "bam")
missing_columns <- setdiff(required_columns, names(samples))
if (length(missing_columns)) {
    stop(
        "Sample sheet is missing columns: ",
        paste(missing_columns, collapse = ", "),
        call. = FALSE
    )
}
missing_values <- vapply(
    samples[required_columns],
    function(column) any(is.na(column) | !nzchar(trimws(as.character(column)))),
    logical(1)
)
if (any(missing_values)) {
    stop(
        "Sample-sheet columns contain missing or empty values: ",
        paste(names(missing_values)[missing_values], collapse = ", "),
        call. = FALSE
    )
}
if (anyDuplicated(samples$sample_id)) {
    stop("sample_id values must be unique.", call. = FALSE)
}
if (length(unique(samples$condition)) < 2L) {
    stop("At least two biological conditions are required.", call. = FALSE)
}
if (any(table(samples$condition) < 2L)) {
    stop(
        "Each condition must contain at least two biological replicates.",
        call. = FALSE
    )
}
condition_labels <- unique(samples$condition)
if (any(make.names(condition_labels) != condition_labels) ||
        anyDuplicated(make.names(condition_labels)) ||
        any(grepl("^W_[0-9]+$", condition_labels))) {
    stop(
        "Condition names must be unique valid R identifiers and must not use ",
        "reserved RUV-factor names such as W_1.",
        call. = FALSE
    )
}

# Resolve relative BAM paths from the sample-sheet directory so the analysis
# folder remains portable.
sample_directory <- dirname(sample_sheet)
samples$bam <- vapply(samples$bam, function(path) {
    expanded <- path.expand(path)
    candidate <- if (grepl("^(/|[A-Za-z]:[/\\\\])", expanded)) {
        expanded
    } else {
        file.path(sample_directory, expanded)
    }
    normalizePath(candidate, mustWork = TRUE)
}, character(1))

missing_indexes <- !vapply(samples$bam, function(bam) {
    file.exists(paste0(bam, ".bai")) ||
        file.exists(sub("\\.bam$", ".bai", bam))
}, logical(1))
if (any(missing_indexes)) {
    stop(
        "Missing BAM indexes for: ",
        paste(samples$sample_id[missing_indexes], collapse = ", "),
        call. = FALSE
    )
}

condition <- factor(samples$condition, levels = unique(samples$condition))
samples$condition <- condition
rownames(samples) <- samples$sample_id

##### Counting parameters ######################################################

blacklist <- rtracklayer::import(blacklist_bed)
common_read_settings <- list(
    discard = blacklist,
    restrict = chromosomes,
    dedup = TRUE,
    minq = NA
)

if (counting_strategy == "insertions") {
    # pe = "none" counts each shifted read end independently. Together with
    # ext = 1 below, this represents accessibility only at observed insertions.
    read_parameters <- do.call(
        csaw::readParam,
        c(common_read_settings, list(pe = "none"))
    )
} else if (counting_strategy == "snfs") {
    read_parameters <- do.call(
        csaw::readParam,
        c(common_read_settings, list(pe = "both", max.frag = 130L))
    )
} else {
    read_parameters <- do.call(
        csaw::readParam,
        c(common_read_settings, list(pe = "both", max.frag = 2000L))
    )
}

if (.Platform$OS.type == "windows" || workers == 1L) {
    parallel_parameters <- BiocParallel::SerialParam(progressbar = TRUE)
} else {
    parallel_parameters <- BiocParallel::MulticoreParam(
        workers = workers,
        progressbar = TRUE,
        exportglobals = FALSE
    )
}

message("Counting ", counting_strategy, " from ", nrow(samples), " BAM files.")

# Background bins estimate average genomic signal for filtering and, when
# requested, composition-bias normalization.
background_counts <- csaw::windowCounts(
    samples$bam,
    width = background_bin_width,
    bin = TRUE,
    param = read_parameters,
    BPPARAM = parallel_parameters
)

# Fixed local windows are the features tested for differential accessibility.
# ext = 1 is essential for insertion counting and harmless for paired-fragment
# counting, where the fragment coordinates are determined by readParam().
window_counts <- csaw::windowCounts(
    samples$bam,
    spacing = window_spacing,
    width = window_width,
    ext = 1,
    shift = 0,
    filter = initial_count_filter,
    bin = FALSE,
    param = read_parameters,
    BPPARAM = parallel_parameters
)
colnames(background_counts) <- samples$sample_id
colnames(window_counts) <- samples$sample_id

##### Global-background filtering and TMM normalization ########################

background_filter <- csaw::filterWindowsGlobal(
    window_counts,
    background = background_counts
)$filter
keep_windows <- background_filter > log2(background_fold_change)
filtered_windows <- window_counts[keep_windows, ]
if (nrow(filtered_windows) == 0L) {
    stop(
        "No windows passed the global-background filter. Review the count and ",
        "background thresholds rather than proceeding to differential testing.",
        call. = FALSE
    )
}

if (normalization_strategy == "efficiency") {
    # Estimate TMM factors from enriched windows. This was used for the
    # manuscript benchmark and targets efficiency-related library differences.
    filtered_windows <- csaw::normFactors(filtered_windows)
} else {
    # Estimate TMM factors from large background bins, then transfer them to
    # the retained windows. This targets composition bias across the genome.
    filtered_windows <- csaw::normFactors(
        background_counts,
        se.out = filtered_windows
    )
}

y <- csaw::asDGEList(filtered_windows)
colnames(y$counts) <- samples$sample_id
rownames(y$samples) <- samples$sample_id
if (is.null(rownames(y$counts))) {
    rownames(y$counts) <- paste0("window_", seq_len(nrow(y$counts)))
}

##### Biological design and optional RUV adjustment ############################

# Each condition receives its own design column. Removing the automatic
# "condition" prefix permits readable contrasts such as treatment-control.
base_design <- model.matrix(~0 + condition, data = samples)
colnames(base_design) <- sub("^condition", "", colnames(base_design))
design <- base_design

requested_k <- if (unwanted_variation_method == "none") 0L else as.integer(ruv_k)
returned_k <- 0L
ruv_factors <- NULL
ruv_normalized_counts <- NULL

if (unwanted_variation_method != "none") {
    if (requested_k >= nrow(samples)) {
        stop(
            "ruv_k must be smaller than the total number of samples.",
            call. = FALSE
        )
    }

    # RUVSeq receives TMM-normalized, integer-like values for estimating W and
    # producing diagnostic pseudo-counts. Differential testing below still
    # uses the original window counts and includes W in the edgeR design.
    normalized_cpm <- edgeR::cpm(
        y,
        normalized.lib.sizes = TRUE,
        log = FALSE
    )
    average_million_reads <- 1e-6 * mean(y$samples$lib.size)
    normalized_integer_counts <- round(
        average_million_reads * normalized_cpm
    )

    if (unwanted_variation_method == "ruvs") {
        # Replicate groups represent samples for which the biological condition
        # is constant. RUVs uses within-group differences to estimate W.
        replicate_groups <- RUVSeq::makeGroups(samples$condition)
        valid_group_sizes <- rowSums(replicate_groups > 0)
        if (!length(valid_group_sizes) || all(valid_group_sizes < 2L)) {
            stop(
                "RUVs requires at least one replicate group containing two or ",
                "more samples.",
                call. = FALSE
            )
        }
        ruv_result <- RUVSeq::RUVs(
            normalized_integer_counts,
            rownames(normalized_integer_counts),
            k = requested_k,
            scIdx = replicate_groups
        )
    } else {
        # RUVr begins with a condition-only edgeR model. Deviance residuals
        # capture variation not represented by the biological design.
        initial_y <- edgeR::estimateDisp(y, base_design)
        initial_fit <- edgeR::glmQLFit(
            initial_y,
            base_design,
            robust = robust_ql_fit
        )
        initial_residuals <- residuals(initial_fit, type = "deviance")
        ruv_result <- RUVSeq::RUVr(
            normalized_integer_counts,
            rownames(normalized_integer_counts),
            k = requested_k,
            residuals = initial_residuals
        )
    }

    ruv_factors <- as.matrix(ruv_result$W)
    returned_k <- ncol(ruv_factors)
    if (returned_k < 1L) {
        stop(
            "RUVSeq did not return any estimable unwanted factors.",
            call. = FALSE
        )
    }
    rownames(ruv_factors) <- samples$sample_id
    colnames(ruv_factors) <- paste0("W_", seq_len(returned_k))

    if (returned_k != requested_k) {
        message(
            "Requested k = ", requested_k, " but RUVSeq returned ",
            returned_k, " estimable factor(s)."
        )
    }

    # Construct the final design from the factors actually returned, not from
    # the requested k. This allows any supported k value and safely handles
    # cases where the RUV decomposition has lower numerical rank.
    design <- cbind(base_design, ruv_factors)
    ruv_normalized_counts <- ruv_result$normalizedCounts
    rownames(ruv_normalized_counts) <- rownames(y$counts)
    colnames(ruv_normalized_counts) <- samples$sample_id
}

base_design_rank <- qr(base_design)$rank
final_design_rank <- qr(design)$rank
residual_degrees_of_freedom <- nrow(samples) - final_design_rank

# A rank-deficient design cannot distinguish all supplied model terms. Zero
# residual degrees of freedom prevents estimation of biological variability.
# Positive residual degrees of freedom are reported but are not classified as
# universally adequate or inadequate; that judgment depends on the dataset.
if (final_design_rank < ncol(design)) {
    stop(
        "The final design is rank-deficient. Reduce ruv_k or revise the ",
        "experimental design.",
        call. = FALSE
    )
}
if (residual_degrees_of_freedom <= 0L) {
    stop(
        "The final design has no residual degrees of freedom. Reduce ruv_k ",
        "or simplify the design.",
        call. = FALSE
    )
}

message(
    "Design summary: ", nrow(samples), " samples; base rank ",
    base_design_rank, "; final rank ", final_design_rank,
    "; residual degrees of freedom ", residual_degrees_of_freedom, "."
)

##### edgeR differential-accessibility testing #################################

if (!is.character(contrast_text) ||
        length(contrast_text) != 1L ||
        !nzchar(contrast_text)) {
    stop("contrast_text must contain one non-empty contrast.", call. = FALSE)
}
contrast <- limma::makeContrasts(
    contrasts = contrast_text,
    levels = design
)

fitted_y <- edgeR::estimateDisp(y, design)
ql_fit <- edgeR::glmQLFit(
    fitted_y,
    design,
    robust = robust_ql_fit
)
ql_test <- edgeR::glmQLFTest(ql_fit, contrast = contrast)
statistics <- edgeR::topTags(
    ql_test,
    adjust.method = "BH",
    n = Inf,
    sort.by = "none"
)$table
statistics$score <- -10 * log10(
    pmax(statistics$FDR, .Machine$double.xmin)
)

window_results <- filtered_windows
SummarizedExperiment::rowData(window_results) <- cbind(
    SummarizedExperiment::rowData(window_results),
    statistics
)

##### Directional window merging ###############################################

significant_up <- subset(
    window_results,
    logFC >= log2fc_threshold & FDR < fdr_threshold
)
significant_down <- subset(
    window_results,
    logFC <= -log2fc_threshold & FDR < fdr_threshold
)

merge_direction <- function(window_object, direction) {
    if (nrow(window_object) == 0L) {
        return(GenomicRanges::GRanges())
    }

    merged <- csaw::mergeResults(
        window_object,
        tab = as.data.frame(SummarizedExperiment::rowData(window_object)),
        tol = merge_tolerance,
        merge.args = list(max.width = maximum_merged_width)
    )
    regions <- merged$regions
    regions$logFC <- merged$best$rep.logFC
    regions$PValue <- merged$best$PValue
    regions$FDR <- merged$best$FDR
    regions$direction <- direction
    regions$score <- pmin(
        1000,
        -10 * log10(pmax(regions$FDR, .Machine$double.xmin))
    )
    names(regions) <- paste0(
        direction,
        "_DAR_",
        seq_along(regions)
    )
    regions
}

increased_dars <- merge_direction(significant_up, "increased")
decreased_dars <- merge_direction(significant_down, "decreased")
all_dars <- sort(c(increased_dars, decreased_dars))

##### Results and diagnostics ##################################################

results_directory <- file.path(output_directory, "results")
qc_directory <- file.path(output_directory, "qc")
dir.create(results_directory, recursive = TRUE, showWarnings = FALSE)
dir.create(qc_directory, recursive = TRUE, showWarnings = FALSE)

export_regions <- function(regions, label) {
    stem <- file.path(
        results_directory,
        paste0(analysis_name, ".", label)
    )
    rtracklayer::export(regions, paste0(stem, ".bed"))
    write.table(
        as.data.frame(regions),
        paste0(stem, ".tsv"),
        sep = "\t",
        quote = FALSE,
        row.names = FALSE
    )
}

export_regions(all_dars, "all_dars")
export_regions(increased_dars, "increased_dars")
export_regions(decreased_dars, "decreased_dars")

window_ranges <- SummarizedExperiment::rowRanges(window_results)
window_table <- data.frame(
    seqnames = as.character(GenomicRanges::seqnames(window_ranges)),
    start = GenomicRanges::start(window_ranges),
    end = GenomicRanges::end(window_ranges),
    strand = as.character(GenomicRanges::strand(window_ranges)),
    as.data.frame(SummarizedExperiment::rowData(window_results)),
    check.names = FALSE
)
write.table(
    window_table,
    gzfile(file.path(
        results_directory,
        paste0(analysis_name, ".window_statistics.tsv.gz")
    )),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

if (!is.null(ruv_factors)) {
    write.table(
        data.frame(
            sample_id = rownames(ruv_factors),
            ruv_factors,
            check.names = FALSE
        ),
        file.path(
            results_directory,
            paste0(analysis_name, ".ruv_factors.tsv")
        ),
        sep = "\t",
        quote = FALSE,
        row.names = FALSE
    )
}

run_summary <- data.frame(
    metric = c(
        "samples",
        "counting_strategy",
        "window_width",
        "window_spacing",
        "initial_count_filter",
        "background_bin_width",
        "background_fold_change",
        "merge_tolerance",
        "maximum_merged_width",
        "fdr_threshold",
        "log2fc_threshold",
        "robust_ql_fit",
        "contrast",
        "counted_windows",
        "retained_windows",
        "significant_up_windows",
        "significant_down_windows",
        "increased_dars",
        "decreased_dars",
        "total_dars",
        "normalization_strategy",
        "unwanted_variation_method",
        "requested_ruv_k",
        "returned_ruv_k",
        "base_design_rank",
        "final_design_rank",
        "residual_degrees_of_freedom"
    ),
    value = c(
        nrow(samples),
        counting_strategy,
        window_width,
        window_spacing,
        initial_count_filter,
        background_bin_width,
        background_fold_change,
        merge_tolerance,
        maximum_merged_width,
        fdr_threshold,
        log2fc_threshold,
        robust_ql_fit,
        contrast_text,
        nrow(window_counts),
        nrow(filtered_windows),
        nrow(significant_up),
        nrow(significant_down),
        length(increased_dars),
        length(decreased_dars),
        length(all_dars),
        normalization_strategy,
        unwanted_variation_method,
        requested_k,
        returned_k,
        base_design_rank,
        final_design_rank,
        residual_degrees_of_freedom
    ),
    stringsAsFactors = FALSE
)
write.table(
    run_summary,
    file.path(results_directory, paste0(analysis_name, ".run_summary.tsv")),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

# RUV-normalized pseudo-counts are used only for RLE and PCA diagnostics.
# The differential test above used the original counts and included the
# returned W factors as covariates in the edgeR design.
if (is.null(ruv_normalized_counts)) {
    qc_log_expression <- edgeR::cpm(
        fitted_y,
        normalized.lib.sizes = TRUE,
        log = TRUE,
        prior.count = 2
    )
} else {
    qc_log_expression <- log2(ruv_normalized_counts + 1)
}

normalization_name <- paste0(
    toupper(substr(normalization_strategy, 1, 1)),
    substr(normalization_strategy, 2, nchar(normalization_strategy))
)
normalization_label <- if (unwanted_variation_method == "none") {
    paste(normalization_name, "TMM")
} else {
    ruv_name <- c(ruvs = "RUVs", ruvr = "RUVr")[
        unwanted_variation_method
    ]
    paste0(
        normalization_name,
        " TMM + ",
        ruv_name,
        " k=",
        returned_k
    )
}

png(
    file.path(qc_directory, paste0(analysis_name, ".RLE.png")),
    width = 1800,
    height = 1200,
    res = 180
)
rle_values <- sweep(
    qc_log_expression,
    1,
    apply(qc_log_expression, 1, median),
    "-"
)
boxplot(
    as.data.frame(rle_values),
    las = 2,
    outline = FALSE,
    ylab = "Relative log expression",
    main = paste("RLE:", normalization_label)
)
abline(h = 0, lty = 2)
dev.off()

png(
    file.path(qc_directory, paste0(analysis_name, ".PCA.png")),
    width = 1800,
    height = 1200,
    res = 180
)
pca <- prcomp(t(qc_log_expression), center = TRUE, scale. = FALSE)
variance <- 100 * pca$sdev^2 / sum(pca$sdev^2)
plot(
    pca$x[, 1],
    pca$x[, 2],
    pch = 19,
    col = as.integer(samples$condition),
    xlim = extendrange(pca$x[, 1], f = 0.12),
    ylim = extendrange(pca$x[, 2], f = 0.18),
    xlab = sprintf("PC1 (%.1f%%)", variance[1]),
    ylab = sprintf("PC2 (%.1f%%)", variance[2]),
    main = paste("PCA:", normalization_label)
)
text(
    pca$x[, 1],
    pca$x[, 2],
    labels = samples$sample_id,
    pos = 3,
    cex = 0.7
)
legend(
    "topright",
    legend = levels(samples$condition),
    col = seq_along(levels(samples$condition)),
    pch = 19,
    bty = "n"
)
dev.off()

png(
    file.path(qc_directory, paste0(analysis_name, ".MA.png")),
    width = 1800,
    height = 1200,
    res = 180
)
with(statistics, {
    smoothScatter(
        logCPM,
        logFC,
        xlab = "logCPM",
        ylab = "log2 fold change",
        main = "Differential-accessibility MA plot"
    )
    significant <- FDR < fdr_threshold & abs(logFC) >= log2fc_threshold
    points(logCPM[significant], logFC[significant], pch = 16, cex = 0.35)
    abline(h = c(-log2fc_threshold, log2fc_threshold), lty = 2)
})
dev.off()

capture.output(
    sessionInfo(),
    file = file.path(
        results_directory,
        paste0(analysis_name, ".sessionInfo.txt")
    )
)

message(
    "widaR complete: ", length(all_dars), " DARs written to ",
    normalizePath(results_directory, mustWork = TRUE)
)
