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
repo_dir <- dirname(dirname(smoke_dir))
output_dir <- Sys.getenv("SMOKE_OUTPUT_DIR", file.path(tempdir(), "cart-atlas-smoke"))
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

check_table_10_exact_ci <- function(repo_dir, output_dir) {
  expected_versions <- c(exact2x2 = "1.7.0", exactci = "1.4-5", ssanv = "1.1",
                         testthat = "3.2.3")
  for (package in names(expected_versions)) {
    actual <- utils::packageDescription(package, fields = "Version")
    if (!identical(actual, expected_versions[[package]])) {
      stop(sprintf("Expected %s %s, found %s", package, expected_versions[[package]], actual),
           call. = FALSE)
    }
  }

  project_dir <- tempfile("table-10-")
  data_dir <- file.path(project_dir, "Resultados_Figuras", "Data")
  dir.create(data_dir, recursive = TRUE)
  on.exit(unlink(project_dir, recursive = TRUE), add = TRUE)
  writeLines(
    c("IACs,Severe ICANS,Mild ICANS", "IAC Yes,13,3", "IAC No,5,7"),
    file.path(data_dir, "Supplementary_Table_10_Fisher_2x2.csv")
  )

  script <- file.path(repo_dir, "Article", "3_Plotting", "3.6_Supplementary",
                      "3.6.10_Supplementary_Tables", "Supplementary_Table_10_Exact_CI.R")
  status <- system2(file.path(R.home("bin"), "Rscript"),
                    c("--vanilla", shQuote(script), "--project-dir", shQuote(project_dir)))
  if (status != 0L) {
    stop(sprintf("Table 10 exact CI script failed with exit status %d", status), call. = FALSE)
  }

  csv_path <- file.path(data_dir, "Supplementary_Table_10_Exact_CI.csv")
  result <- utils::read.csv(csv_path, check.names = FALSE, colClasses = "character", fill = FALSE)
  estimates <- c(Odds_Ratio = 91 / 15, P_Value = 0.04966764737931785,
                 OR_Exact_CI_Low = 1.0045, OR_Exact_CI_High = 35.3006)
  expected_columns <- c(names(estimates), "CI_Method", "Confidence_Level",
                        "Multiplicity_Adjustment", "Exact2x2_Version")
  if (nrow(result) != 1L || !identical(names(result), expected_columns)) {
    stop("Table 10 exact CI output must have one row and the expected eight columns", call. = FALSE)
  }

  observed <- suppressWarnings(as.numeric(unlist(result[names(estimates)], use.names = FALSE)))
  if (any(!is.finite(observed)) || any(abs(observed - estimates) > c(1e-10, 1e-10, 1e-4, 1e-4))) {
    stop(sprintf("Unexpected Table 10 OR, p-value or CI: %s", paste(observed, collapse = ", ")),
         call. = FALSE)
  }
  if (!identical(result$CI_Method, "Two-sided Fisher exact test inversion (minlike)") ||
      !identical(result$Confidence_Level, "0.95") ||
      !identical(result$Multiplicity_Adjustment, "None") ||
      !identical(result$Exact2x2_Version, expected_versions[["exact2x2"]])) {
    stop("Unexpected Table 10 exact CI method, confidence level, adjustment or package version",
         call. = FALSE)
  }
  if (!file.copy(csv_path, file.path(output_dir, "table-10-exact-ci.csv"), overwrite = TRUE)) {
    stop("Could not save the validated Table 10 exact CI result", call. = FALSE)
  }
  cat(sprintf("PASS Table 10 exact CI OR=%.12g p=%.12g minlike_95_CI=[%.6g,%.6g]\n",
              observed[1L], observed[2L], observed[3L], observed[4L]))
}

check_table_10_exact_ci(repo_dir, output_dir)
source(file.path(smoke_dir, "demo-helpers.R"))
demo_sce <- read_demo_sce(demo_path, smoke_dir)
demo_shape <- rev(dim(demo_sce))
run_dreamlet_example(demo_sce, output_dir)
run_aucell_example(demo_sce, repo_dir, output_dir)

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
