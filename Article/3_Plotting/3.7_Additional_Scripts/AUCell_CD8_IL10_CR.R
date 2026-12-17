###############################################################################
###############################################################################

# Program: AUCell_CD8_IL10_CR.R
# Author: Sergio Cámara Peña
# Date: 20/03/2025
# Version: FINAL
# Additional info: This script generates the CR and NR outputs in one AUCell run.
# Machine: Rocinante

###############################################################################
###############################################################################

## Command-line and environment path configuration

.path_script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
.path_script_dir <- if (length(.path_script_arg) > 0) {
    dirname(normalizePath(sub("^--file=", "", .path_script_arg[[1]]), mustWork = FALSE))
} else {
    getwd()
}
.find_article_dir <- function(path) {
    current <- normalizePath(path, mustWork = FALSE)
    repeat {
        if (basename(current) == "Article") {
            return(current)
        }
        article_child <- file.path(current, "Article")
        if (dir.exists(article_child)) {
            return(normalizePath(article_child, mustWork = FALSE))
        }
        parent <- dirname(current)
        if (identical(parent, current)) {
            return(normalizePath(path, mustWork = FALSE))
        }
        current <- parent
    }
}
.article_dir <- .find_article_dir(.path_script_dir)
.path_args <- if (interactive()) character() else commandArgs(trailingOnly = TRUE)
.get_path_arg <- function(option, environment, fallback) {
    equals_prefix <- paste0(option, "=")
    equals_match <- grep(paste0("^", equals_prefix), .path_args, value = TRUE)
    if (length(equals_match) > 0) {
        return(sub(paste0("^", equals_prefix), "", equals_match[[1]]))
    }
    option_index <- match(option, .path_args)
    if (!is.na(option_index)) {
        if (option_index == length(.path_args)) {
            stop(paste("Missing value for", option), call. = FALSE)
        }
        return(.path_args[[option_index + 1]])
    }
    environment_value <- Sys.getenv(environment, unset = "")
    if (nzchar(environment_value)) {
        return(environment_value)
    }
    fallback
}
if (!interactive() && any(.path_args %in% c("-h", "--help"))) {
    cat("Path options:\n")
    cat("  --project-dir DIR   Project root (env: CART_ATLAS_PROJECT_DIR; default: Article directory)\n")
    cat("  --python-path FILE  Python executable for reticulate (env: CART_ATLAS_PYTHON; default: python3 on PATH)\n")
    quit(status = 0)
}
project_dir <- normalizePath(
    .get_path_arg("--project-dir", "CART_ATLAS_PROJECT_DIR", .article_dir),
    mustWork = FALSE
)
if (!dir.exists(project_dir)) {
    stop(
        paste(
            "Project directory does not exist:", project_dir,
            "- set --project-dir or CART_ATLAS_PROJECT_DIR"
        ),
        call. = FALSE
    )
}
python_path <- .get_path_arg("--python-path", "CART_ATLAS_PYTHON", Sys.which("python3"))
if (!nzchar(python_path) || !file.exists(python_path)) {
    stop(
        paste(
            "Python executable does not exist:", python_path,
            "- set --python-path or CART_ATLAS_PYTHON"
        ),
        call. = FALSE
    )
}

.input_path <- function(directory, ...) {
    path <- file.path(directory, ...)
    if (file.exists(path) || dir.exists(path)) {
        return(path)
    }

    atlas_filenames <- c(
        "Python_scVI_adata_big_V4_state4.h5ad",
        "Python_scVI_adata_big_V4_state4_Normalized.h5ad",
        "Atlas_integ_scArches_FINAL_V5.h5ad"
    )
    atlas_directories <- c(
        file.path(project_dir, "Input"),
        file.path(project_dir, "Resultados", "Joined_datasets", "Raw_Atlas")
    )
    if (basename(path) %in% atlas_filenames && directory %in% atlas_directories) {
        alternate_paths <- file.path(
            atlas_directories[atlas_directories != directory],
            basename(path)
        )
        for (alternate_path in alternate_paths) {
            if (file.exists(alternate_path)) {
                return(alternate_path)
            }
        }
        checked_paths <- c(path, alternate_paths)
        stop(
            paste(
                "Required atlas input file does not exist. Checked:",
                paste(checked_paths, collapse = ", ")
            ),
            call. = FALSE
        )
    }

    stop(paste("Required input path does not exist:", path), call. = FALSE)
}
.output_path <- function(directory, ...) {
    path <- file.path(directory, ...)
    dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
    path
}

##### Import libraries #####
library(AUCell)
library(ggplot2)
library(reticulate)
use_python(python_path)

##### Read X from the backed atlas in its original cell and gene order #####
path <- file.path(project_dir, "Input")
file <- .input_path(path, "Python_scVI_adata_big_V4_state4.h5ad")
atlas <- reticulate::import("anndata", convert = FALSE)$read_h5ad(file, backed = "r")
obs <- reticulate::py_to_r(atlas$obs)
cell_types <- c("CD4 central memory", "CD4 effector memory", "CD8 cytotoxic",
                "CD8 effector memory", "Proliferative T cells", "Regulatory T cells")
keep <- with(obs, Antigen %in% "Blood" & Time_Point_Ranges %in% "Infusion_Product" &
  STATUS %in% "DISEASE" & Stimulated %in% "NO" & Max_Response %in% c("CR", "NR") &
  manual_celltype_annotation_high %in% cell_types)
rows <- reticulate::import("numpy", convert = FALSE)$array(keep)
all_genes <- reticulate::import_builtins(convert = FALSE)$slice(NULL)
view <- reticulate::py_get_item(atlas, reticulate::tuple(rows, all_genes))
counts_csc <- view$X$transpose()$tocsc()
invisible(counts_csc$sort_indices())
counts <- reticulate::py_to_r(counts_csc)
features <- unlist(reticulate::py_to_r(view$var_names$tolist()), use.names = FALSE)
cells <- unlist(reticulate::py_to_r(view$obs_names$tolist()), use.names = FALSE)
atlas$file$close()
rm(counts_csc, view, atlas)

metadata <- obs[keep, ]
stopifnot(identical(rownames(metadata), cells), !anyDuplicated(cells),
          !anyDuplicated(features))
dimnames(counts) <- list(features, cells)
rm(obs)

##### Filter the IL10 pathway genes across both responses #####
genes_IL10 <- c(
  "TNFRSF1B", "TNFRSF1A", "PTGS2", "CXCL2", "ICAM1", "TIMP1", "CCL22", "FCER2",
  "TYK2", "CSF3", "CCL2", "IL10RA", "IL12B", "CD86", "IL1A", "CCL20", "IL1R2",
  "IL1R1", "CD80", "CCR2", "IL1B", "LIF", "IL6", "IL10", "IL1RN", "IL18", "CCR5",
  "JAK1", "CXCL1", "CCR1", "CSF2", "STAT3", "IL12A", "CXCL10", "PTAFR", "CXCL8",
  "FPR1", "CCL19", "CSF1", "TNF", "IL10RB", "CCL5", "CCL4", "CCL3L1", "CCL3"
)

genes_present <- intersect(genes_IL10, rownames(counts))
total_counts <- Matrix::rowSums(counts[genes_present, , drop = FALSE])
signature <- genes_present[total_counts >= 50]
auc_max_rank <- 2437L
stopifnot(length(signature) == 39L, nrow(counts) >= auc_max_rank)
message("AUCell: ", ncol(counts), " cells, ", length(signature),
        " signature genes, aucMaxRank = ", auc_max_rank)
message("Signature: ", paste(signature, collapse = ", "))

##### Calculate AUCell in consecutive blocks of the mixed-response matrix #####
# Keep the atlas order and the block-specific seeds for reproducible ranking ties.
cell_index <- seq_len(ncol(counts))
blocks <- split(cell_index, ceiling(cell_index / 2048L))
workers <- as.integer(Sys.getenv("ATLAS_AUC_WORKERS", "8"))
stopifnot(!is.na(workers), workers >= 1L)

score_block <- function(i) {
  set.seed(2504L + i - 1L)
  result <- AUCell_run(counts[, blocks[[i]], drop = FALSE], list(IL10_Signature = signature),
                        aucMaxRank = auc_max_rank, normAUC = TRUE, keepZeroesAsNA = FALSE,
                        BPPARAM = BiocParallel::SerialParam())
  message("Completed AUC block ", i, " of ", length(blocks))
  result
}
block_auc <- parallel::mclapply(seq_along(blocks), score_block, mc.cores = workers,
                                mc.preschedule = FALSE, mc.set.seed = FALSE)
failed <- !vapply(block_auc, inherits, logical(1), what = "aucellResults")
if (any(failed)) {
  stop("AUCell block ", which(failed)[1], " failed: ", block_auc[[which(failed)[1]]])
}
all_auc <- do.call(cbind, block_auc)
scores <- getAUC(all_auc)
stopifnot(identical(colnames(scores), cells), all(is.finite(scores)),
          all(scores >= 0 & scores <= 1))

##### Save the original per-response outputs #####
for (response in c("CR", "NR")) {
  group <- metadata$Max_Response == response
  cells_AUC <- all_auc[, group, drop = FALSE]
  auc_long <- data.frame(
    Cell = cells[group],
    Cell_Type = factor(metadata$manual_celltype_annotation_high[group], levels = cell_types),
    Pathway = factor("AUC_IL10_Signature"),
    AUC = as.numeric(scores[1, group]),
    Response = metadata$Max_Response[group],
    Study = metadata$orig_ident[group],
    Norm_Patient_Name = metadata$Norm_Patient_Name[group],
    Product_norm = metadata$Product_norm[group],
    Atlas_Order = cell_index[group]
  )

  .current_dir <- file.path(project_dir, "Resultados", paste0("AUCell_CD8_IL10_", response))
  save(cells_AUC, file = .output_path(.current_dir, "cells_AUC.RData"))
  saveRDS(auc_long, .output_path(.current_dir, paste0("auc_long_", response, ".RDS")))

  cairo_pdf(.output_path(.current_dir, "AUC_violin_CD8_IL10_comparison.pdf"), width = 12, height = 10)
  print(ggplot(auc_long, aes(x = Cell_Type, y = AUC, fill = Cell_Type)) +
    geom_violin() +
    scale_fill_brewer(palette = "Pastel1") +
    stat_summary(
      fun.data = "mean_sdl", fun.args = list(mult = 1),
      geom = "pointrange", color = "black"
    ) +
    theme_bw() +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, size = 14),
      axis.text.y = element_text(size = 14),
      axis.title.x = element_text(size = 16),
      axis.title.y = element_text(size = 16),
      plot.title = element_text(size = 18, face = "bold"),
      strip.text.x = element_text(size = 14),
      panel.grid = element_blank(),
      legend.position = "none"
    ) +
    labs(x = "Cell Type", y = "AUC", title = ""))
  dev.off()
}

##### END OF SCRIPT #####
