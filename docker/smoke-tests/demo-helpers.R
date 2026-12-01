# Shared readers and worked examples for the count-preserving demo.

read_demo_sce <- function(demo_path, smoke_dir) {
  contract <- reticulate::import_from_path("demo_contract", path = smoke_dir)
  # R Matrix stores sparse values as doubles. Convert the already validated int32
  # values exactly in memory; never reinterpret normalized X as original counts.
  # Automatic conversion also supports zellkonverter 1.4.0 in Margaret.
  demo <- contract$read_demo_for_r(demo_path)
  # X is normalized expression; the original counts layer must remain a separate assay.
  sce <- zellkonverter::AnnData2SCE(
    demo, X_name = "logcounts", uns = FALSE, obsm = FALSE, obsp = FALSE
  )
  shape <- demo$shape
  if (inherits(shape, "python.builtin.object")) shape <- reticulate::py_to_r(shape)
  if (!identical(rev(dim(sce)), as.integer(unlist(shape, use.names = FALSE)))) {
    stop("AnnData2SCE changed the demo matrix dimensions")
  }
  if (!all(c("counts", "logcounts") %in% SummarizedExperiment::assayNames(sce))) {
    stop("AnnData2SCE did not preserve the distinct count and normalized assays")
  }
  counts <- SummarizedExperiment::assay(sce, "counts")
  if (!inherits(counts, "sparseMatrix") || any(!is.finite(counts@x)) ||
      any(counts@x < 0) || any(counts@x != floor(counts@x))) {
    stop("Converted demo counts are not a valid sparse original count matrix")
  }
  sce
}

run_dreamlet_example <- function(sce, output_dir) {
  example <- sce[, sce$demo_role_dreamlet]
  example$Time_Point_Ranges <- factor(as.character(example$Time_Point_Ranges),
                                    levels = c("Infusion_Product", "<2_weeks"))
  example$Norm_Patient_Name <- factor(as.character(example$Norm_Patient_Name))
  if (ncol(example) != 600L || nlevels(example$Norm_Patient_Name) != 10L) {
    stop("Dreamlet requires the original ten paired biological replicates")
  }
  bp <- BiocParallel::SerialParam(progressbar = FALSE)
  pb <- dreamlet::aggregateToPseudoBulk(
    example, assay = "counts", cluster_id = "manual_celltype_annotation_high",
    sample_id = "Product_norm", BPPARAM = bp, verbose = FALSE
  )
  if (ncol(pb) != 20L || length(SummarizedExperiment::assayNames(pb)) != 1L) {
    stop("Dreamlet pseudobulk dimensions are incorrect")
  }
  # Select the 300 genes with the highest total counts, breaking ties by gene name.
  expression <- Matrix::rowSums(SummarizedExperiment::assay(pb, 1L))
  genes <- order(-expression, rownames(pb))[seq_len(300L)]
  pb <- pb[genes, ]
  form <- ~ Time_Point_Ranges + (1 | Norm_Patient_Name)
  design <- model.matrix(~ Time_Point_Ranges, as.data.frame(SummarizedExperiment::colData(pb)))
  if (qr(design)$rank != ncol(design)) stop("Dreamlet fixed-effect design is not identifiable")
  processed <- dreamlet::processAssays(
    pb, form, min.cells = 20, min.samples = 10, BPPARAM = bp, quiet = TRUE
  )
  fit <- dreamlet::dreamlet(processed, form, BPPARAM = bp, quiet = TRUE)
  details <- as.data.frame(dreamlet::details(fit))
  if (nrow(details) != 1L || any(details$n_errors != 0L) || any(details$error_initial)) {
    stop("Dreamlet reported failed genes or an initial fitting error")
  }
  coefficients <- dreamlet::coefNames(fit)
  coefficient <- grep("^Time_Point_Ranges", coefficients, value = TRUE)
  if (length(coefficient) != 1L || any(details$formDropsTerms)) {
    stop("Dreamlet dropped terms from the intended paired model")
  }
  results <- as.data.frame(dreamlet::topTable(fit, coef = coefficient, number = Inf))
  required <- c("logFC", "t", "P.Value", "adj.P.Val")
  if (nrow(results) < 100L || !all(required %in% names(results)) ||
      any(!is.finite(as.matrix(results[, required]))) ||
      any(results$P.Value < 0 | results$P.Value > 1) ||
      any(results$adj.P.Val < 0 | results$adj.P.Val > 1)) {
    stop("Dreamlet returned invalid or empty differential-expression results")
  }
  utils::write.csv(results, file.path(output_dir, "dreamlet-results.csv"), row.names = FALSE)
  utils::write.csv(details, file.path(output_dir, "dreamlet-details.csv"), row.names = FALSE)
  cat(sprintf("PASS dreamlet patients=10 samples=20 cells=600 genes=%d coefficient=%s\n",
              nrow(results), coefficient))
}

run_aucell_example <- function(sce, repo_dir, output_dir) {
  # Read the literal gene set from the project without executing the full analysis.
  original <- file.path(repo_dir, "Article/3_Plotting/3.7_Additional_Scripts/AUCell_CD8_IL10_CR.R")
  expressions <- parse(original)
  signature <- Filter(function(x) is.call(x) && identical(x[[1L]], as.name("<-")) &&
                        identical(x[[2L]], as.name("genes_IL10")), as.list(expressions))
  if (length(signature) != 1L || !identical(signature[[1L]][[3L]][[1L]], as.name("c"))) {
    stop("Cannot locate the original literal IL10 signature")
  }
  genes_il10 <- unlist(as.list(signature[[1L]][[3L]])[-1L], use.names = FALSE)
  if (length(genes_il10) != 45L || !all(genes_il10 %in% rownames(sce))) {
    stop("Demo does not retain the complete original IL10 gene set")
  }
  signatures <- utils::read.csv(file.path(repo_dir, "Article/Input/Firmas_Atlas.csv"),
                                sep = ";", check.names = FALSE, fileEncoding = "UTF-8-BOM")
  proliferation <- unique(stats::na.omit(signatures$Genes_Prolif))
  proliferation <- proliferation[nzchar(proliferation)]
  set.seed(2504)
  selected <- unlist(lapply(c("CR", "NR"), function(response) {
    index <- which(sce$demo_role_aucell & as.character(sce$Max_Response) == response)
    # Balance cells across all six independent samples rather than letting one dominate.
    groups <- split(index, as.character(sce$Product_norm[index]))
    quota <- rep(21L, length(groups))
    quota[seq_len(128L - sum(quota))] <- quota[seq_len(128L - sum(quota))] + 1L
    unlist(Map(function(x, n) sample(x, n), groups, quota), use.names = FALSE)
  }), use.names = FALSE)
  counts <- SummarizedExperiment::assay(sce, "counts")[, selected, drop = FALSE]
  # Keep the original IL10 analysis's >=50-count noise filter on this worked subset.
  totals <- Matrix::rowSums(counts[genes_il10, , drop = FALSE])
  gene_sets <- list(IL10_Signature = genes_il10[totals >= 50],
                    Proliferation = intersect(proliferation, rownames(counts)))
  if (any(lengths(gene_sets) < 5L)) stop("Insufficient expressed genes in the AUCell signatures")
  bp <- BiocParallel::SerialParam(progressbar = FALSE)
  set.seed(2504)
  rankings <- AUCell::AUCell_buildRankings(counts, plotStats = FALSE, BPPARAM = bp)
  auc <- AUCell::AUCell_calcAUC(gene_sets, rankings, aucMaxRank = ceiling(nrow(counts) * 0.05))
  values <- AUCell::getAUC(auc)
  if (!identical(dim(values), c(2L, 256L)) ||
      !identical(colnames(values), colnames(counts)) || any(!is.finite(values)) ||
      any(values < 0 | values > 1) || any(apply(values, 1L, stats::sd) == 0)) {
    stop("AUCell returned invalid, misaligned or constant enrichment scores")
  }
  # Repeating the seeded ranking detects accidental nondeterminism in this small example.
  set.seed(2504)
  repeat_rankings <- AUCell::AUCell_buildRankings(counts, plotStats = FALSE, BPPARAM = bp)
  repeat_auc <- AUCell::AUCell_calcAUC(gene_sets, repeat_rankings,
                                     aucMaxRank = ceiling(nrow(counts) * 0.05))
  if (!isTRUE(all.equal(values, AUCell::getAUC(repeat_auc), tolerance = 1e-12))) {
    stop("Seeded AUCell calculation is not reproducible")
  }
  utils::write.csv(t(values), file.path(output_dir, "aucell-scores.csv"))
  cat(sprintf("PASS AUCell cells=256 samples=12 genes=%d IL10_genes=%d proliferation_genes=%d\n",
              nrow(counts), length(gene_sets$IL10_Signature), length(gene_sets$Proliferation)))
}
