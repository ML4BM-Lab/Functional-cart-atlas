#!/usr/bin/env Rscript

# Minimal runtime check for the Rocinante R image.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) {
  stop("Usage: roci-r.R /path/to/Atlas_DEMO.h5ad", call. = FALSE)
}

demo_path <- normalizePath(args[[1L]], mustWork = TRUE)
expected_r <- "4.5.1"
expected_python <- "3.12.3"
actual_r <- as.character(getRversion())
if (!identical(actual_r, expected_r)) {
  stop(sprintf("Expected R %s, found R %s", expected_r, actual_r), call. = FALSE)
}

packages <- c(
  "AUCell",
  "BiocParallel",
  "Cairo",
  "EnrichmentBrowser",
  "GSEABase",
  "SMFilter",
  "SingleCellExperiment",
  "coin",
  "cowplot",
  "dplyr",
  "dreamlet",
  "edgeR",
  "ggplot2",
  "ggsignif",
  "kableExtra",
  "patchwork",
  "reshape2",
  "reticulate",
  "rjson",
  "scater",
  "scattermore",
  "see",
  "statmod",
  "tidyverse",
  "variancePartition",
  "zellkonverter",
  "zenith"
)
for (package in packages) {
  if (!requireNamespace(package, quietly = TRUE)) {
    stop(sprintf("Required package is unavailable: %s", package), call. = FALSE)
  }
}

json_value <- rjson::fromJSON('{"functional":true,"count":2}')
if (!isTRUE(json_value$functional) || !identical(as.integer(json_value$count), 2L)) {
  stop("rjson did not parse the synthetic JSON payload", call. = FALSE)
}

counts <- matrix(
  c(1L, 0L, 3L, 2L, 4L, 1L, 2L, 3L, 1L, 1L, 2L, 4L),
  nrow = 3L,
  dimnames = list(paste0("gene", 1:3), paste0("cell", 1:4))
)
sce <- SingleCellExperiment::SingleCellExperiment(assays = list(counts = counts))
sce <- scater::logNormCounts(sce)
if (!"logcounts" %in% SummarizedExperiment::assayNames(sce)) {
  stop("scater did not create a logcounts assay", call. = FALSE)
}

dge <- edgeR::DGEList(counts = counts)
dge <- edgeR::calcNormFactors(dge)
if (!all(is.finite(dge$samples$norm.factors))) {
  stop("edgeR returned invalid normalization factors", call. = FALSE)
}

set.seed(2504L)
da_counts <- matrix(
  stats::rpois(50L * 12L, lambda = 8),
  nrow = 50L,
  dimnames = list(paste0("gene", 1:50), paste0("sample", 1:12))
)
group <- factor(rep(c("control", "treated"), each = 6L))
design <- stats::model.matrix(~group)
da_dge <- edgeR::DGEList(counts = da_counts)
da_dge <- edgeR::calcNormFactors(da_dge)
da_dge <- edgeR::estimateDisp(da_dge, design)
robust_fit <- edgeR::glmQLFit(da_dge, design, robust = TRUE)
robust_test <- edgeR::glmQLFTest(robust_fit, coef = 2L)
robust_table <- edgeR::topTags(robust_test, n = Inf)$table
if (nrow(robust_table) != nrow(da_counts) || any(!is.finite(robust_table$PValue))) {
  stop("edgeR robust quasi-likelihood path returned invalid results", call. = FALSE)
}

anndata <- reticulate::import("anndata")
python_version <- reticulate::py_eval(
  "__import__('platform').python_version()",
  convert = TRUE
)
if (!identical(python_version, expected_python)) {
  stop(
    sprintf("Expected reticulate Python %s, found %s", expected_python, python_version),
    call. = FALSE
  )
}
script_path <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[[1L]])
smoke_dir <- dirname(normalizePath(script_path))
source(file.path(smoke_dir, "demo-helpers.R"))
demo_sce <- read_demo_sce(demo_path, smoke_dir)
demo_shape <- rev(dim(demo_sce))
output_dir <- Sys.getenv("SMOKE_OUTPUT_DIR", file.path(tempdir(), "cart-atlas-smoke"))
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
run_dreamlet_example(demo_sce, output_dir)
run_aucell_example(demo_sce, dirname(dirname(smoke_dir)), output_dir)

versions <- vapply(
  packages,
  function(package) as.character(utils::packageVersion(package)),
  character(1L)
)
cat(
  "PASS roci-r",
  sprintf("R=%s", actual_r),
  sprintf("reticulate_python=%s", python_version),
  sprintf("demo_shape=(%s)", paste(demo_shape, collapse = ", ")),
  paste(sprintf("%s=%s", names(versions), versions), collapse = " "),
  "\n"
)
