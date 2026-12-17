###############################################################################
###############################################################################

# Program: Supplementary_S7E.R
# Date: 19/11/2026
# Version: FINAL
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
    cat("  --recompute         Ignore the AUCell cache and rebuild it from raw X counts\n")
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
python_path <- .get_path_arg("--python-path", "CART_ATLAS_PYTHON", Sys.getenv("RETICULATE_PYTHON", Sys.which("python3")))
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
    if (file.exists(path)) {
        return(path)
    }
    stop(paste("Required input path does not exist:", path), call. = FALSE)
}
.output_path <- function(directory, ...) {
    path <- file.path(directory, ...)
    dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
    path
}

##### Import libraries #####
library(tidyverse)
library(AUCell)
library(BiocParallel)
library(Matrix)
library(SingleCellExperiment)
library(zellkonverter)
library(reticulate)
library(Cairo)

##### Set random seed #####
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
set.seed(2504)

##### Load Deng IAC signature #####
signature_genes <- c(
    "LILRB4", "PLA2G7", "CYBB", "CHI3L1", "INHBA", "PTAFR", "SERPING1", "FCGR2B",
    "CDA", "ADAMDEC1", "MNDA", "IL1B", "PLBD1", "LILRB2", "GGT5", "TGM2", "MMP14",
    "C1QA", "C1QB", "SDC2", "IGSF6", "CHIT1", "SLC1A3", "A2M", "TGFBI", "SERPINA1",
    "CLEC7A", "SIRPA", "CCL2", "CXCL9", "EREG", "TFEC", "EPB41L3", "MMP9", "SLC15A3",
    "ARRDC4", "LTBR", "PDLIM4", "ABCA1", "FCGR2A", "CCL24", "TNFAIP6", "CSTA", "CCL18",
    "LRP1", "CLEC4A", "OSCAR", "ZNF385A", "HCK", "S100A9", "LILRB1", "FGR", "SYK",
    "IL13RA1", "PILRA", "SLC7A7", "ADM", "KYNU", "MAFB", "PVRL2", "C15orf48", "MS4A7",
    "AK8", "FBP1", "SLAMF8", "HLX", "APOE", "SPI1", "QPCT", "TMEM176B", "TNS3",
    "SERPINE1", "CXCL3", "TMEM176A", "TNFAIP2", "CLEC12A", "MGST1", "IDO1", "CSF2RA",
    "RAB13", "SLC43A2", "ANKRD22", "GPNMB", "LILRB3", "SPP1", "TYROBP", "RBM47",
    "CRABP2", "LYZ", "CXCL10", "CST3", "FCER1G", "CD68", "NCF1", "CYP1B1", "ACP5",
    "CDKN1A", "SOD2", "HLA-DQA1", "CTSB", "CTSD", "HLA-DRB5", "HLA-DRA", "CD63",
    "HLA-DRB1", "CSTB", "TXN", "FTH1", "FTL"
)

stopifnot(length(signature_genes) == 109, !anyDuplicated(signature_genes))

##### AUCell cache configuration #####
.current_dir <- file.path(project_dir, "Resultados_Figuras", "Suplementarias", "AUCell_Deng_IAC")
auc_file <- file.path(.current_dir, "Deng_IAC_AUCell_Scores_Per_Cell.rds")
input_relative_paths <- file.path(
    c("Input", "Resultados/Joined_datasets/Raw_Atlas"),
    "Python_scVI_adata_big_V4_state4.h5ad"
)
input_paths <- file.path(project_dir, input_relative_paths)
input_index <- which(file.exists(input_paths))[1]
if (is.na(input_index)) {
    stop("Required atlas input file does not exist: ", paste(input_paths, collapse = ", "))
}
input_relative_path <- input_relative_paths[input_index]
input_file <- input_paths[input_index]

input_fingerprint <- function(relative_path) {
    info <- file.info(file.path(project_dir, relative_path))
    list(
        path = relative_path,
        bytes = as.numeric(info$size),
        modified = as.numeric(info$mtime),
        changed = as.numeric(info$ctime)
    )
}
save_auc_cache <- function(cache, path) {
    dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
    temporary_cache <- tempfile(pattern = ".Deng_IAC_AUCell_", tmpdir = dirname(path))
    saveRDS(cache, temporary_cache)
    if (!file.rename(temporary_cache, path)) {
        unlink(temporary_cache)
        stop("Cannot install the validated AUCell cache: ", path)
    }
}
score_packages <- c("AUCell", "BiocParallel", "Matrix", "DelayedArray", "DelayedMatrixStats", "matrixStats")
auc_parameters <- list(
    cache_version = 1L,
    scoring_protocol = "raw_X_all_cells_all_genes_AUCell_v1",
    source = input_fingerprint(input_relative_path),
    signature = signature_genes,
    aliases = c(PVRL2 = "NECTIN2"),
    min_total_counts = 50,
    auc_fraction = 0.05,
    normAUC = TRUE,
    keepZeroesAsNA = FALSE,
    expression_source = "X",
    cell_scope = "all_atlas_cells",
    seed = 2504L,
    block_size = 8000L,
    workers = 16L,
    R_version = as.character(getRversion()),
    RNG_kind = RNGkind(),
    package_versions = vapply(score_packages, function(package) as.character(packageVersion(package)), character(1))
)

##### Validate AUCell cache #####
valid_auc_cache <- function(cache, parameters) {
    tryCatch({
        if (!is.list(cache) || !identical(cache$parameters, parameters)) return(FALSE)
        if (!is.null(cache$verified_sources)) return(FALSE)
        data <- cache$scores
        scoring <- cache$scoring
        genes <- scoring$gene_universe
        audit <- scoring$gene_audit
        required <- c("Cell", "Norm_Patient_Name", "Product_norm",
                      "manual_celltype_annotation_high", "STATUS", "Time_Point_Ranges", "AUC")
        if (!is.data.frame(data) || !all(required %in% names(data))) return(FALSE)
        if (!is.character(genes) || !length(genes) || anyDuplicated(genes)) return(FALSE)
        if (!is.data.frame(audit) || !identical(audit$Provided_Gene, parameters$signature)) return(FALSE)
        mapped <- parameters$signature
        for (alias in names(parameters$aliases)) {
            if (!alias %in% genes && parameters$aliases[[alias]] %in% genes) {
                mapped[mapped == alias] <- parameters$aliases[[alias]]
            }
        }
        if (!identical(audit$Atlas_Gene, mapped)) return(FALSE)
        if (!identical(audit$Present, mapped %in% genes)) return(FALSE)
        if (any(!is.finite(audit$Total_Counts[audit$Present]))) return(FALSE)
        expected_used <- mapped[audit$Present & !is.na(audit$Total_Counts) &
                                audit$Total_Counts >= parameters$min_total_counts]
        if (!length(expected_used) || anyDuplicated(expected_used)) return(FALSE)
        if (!identical(scoring$genes_used, expected_used)) return(FALSE)
        if (!identical(scoring$aucMaxRank, ceiling(parameters$auc_fraction * length(genes)))) return(FALSE)
        if (!isTRUE(scoring$raw_counts_check$passed)) return(FALSE)
        if (!identical(scoring$expression_source, parameters$expression_source)) return(FALSE)
        if (!identical(nrow(data), scoring$n_cells) || !nrow(data)) return(FALSE)
        if (anyNA(data[, setdiff(required, "Time_Point_Ranges"), drop = FALSE])) return(FALSE)
        if (anyDuplicated(data$Cell) || !all(is.finite(data$AUC))) return(FALSE)
        if (!all(data$AUC >= 0 & data$AUC <= 1)) return(FALSE)
        if (!is.character(cache$input_md5) || !grepl("^[[:xdigit:]]{32}$", cache$input_md5)) return(FALSE)
        TRUE
    }, error = function(error) FALSE)
}

cache <- NULL
cache_read_error <- NULL
source_difference <- NULL
recompute_auc <- "--recompute" %in% .path_args
if (file.exists(auc_file) && !recompute_auc) {
    cache <- tryCatch(readRDS(auc_file), error = function(error) {
        cache_read_error <<- conditionMessage(error)
        NULL
    })
}
use_cached_auc <- valid_auc_cache(cache, auc_parameters)

##### Verify input identity #####
if (!use_cached_auc && !recompute_auc && is.list(cache) && is.list(cache$parameters)) {
    candidate_cache <- cache
    candidate_cache$parameters$source <- auc_parameters$source
    candidate_cache$verified_sources <- NULL
    if (valid_auc_cache(candidate_cache, auc_parameters)) {
        if (identical(cache$parameters$source$bytes, auc_parameters$source$bytes)) {
            message("Atlas input metadata differs; verifying content before reusing cached scores.")
            current_md5 <- unname(tools::md5sum(input_file))
            if (identical(current_md5, cache$input_md5) &&
                identical(input_fingerprint(input_relative_path), auc_parameters$source)) {
                cache <- candidate_cache
                use_cached_auc <- valid_auc_cache(cache, auc_parameters)
                if (use_cached_auc) {
                    save_auc_cache(cache, auc_file)
                    message("Atlas verified; project-relative cache metadata saved and AUC scores reused.")
                }
            } else {
                source_difference <- "the input MD5 differs or the file changed during verification"
            }
        } else {
            source_difference <- "the atlas file size differs"
        }
    }
    rm(candidate_cache)
}

##### Load data and calculate AUCell #####
if (!use_cached_auc) {
    if (recompute_auc) {
        message("AUCell recalculation requested with --recompute.")
    } else if (!file.exists(auc_file)) {
        message("No AUCell cache found; calculating from the atlas.")
    } else if (!is.null(cache_read_error)) {
        message("Cannot read AUCell cache (", cache_read_error, "); recalculating.")
    } else if (!is.null(source_difference)) {
        message("AUCell input changed: ", source_difference, "; recalculating.")
    } else if (is.list(cache) && is.list(cache$parameters)) {
        cached_parameters <- cache$parameters
        expected_parameters <- auc_parameters
        cached_parameters$source <- NULL
        expected_parameters$source <- NULL
        differences <- all.equal(cached_parameters, expected_parameters)
        if (!isTRUE(differences)) {
            message("AUCell scoring parameters differ: ", paste(differences, collapse = "; "), "; recalculating.")
        } else {
            message("AUCell cache failed score, gene or provenance validation; recalculating.")
        }
    } else {
        message("AUCell cache has an unsupported format or no provenance; recalculating.")
    }
    use_python(python_path, required = TRUE)
    anndata <- reticulate::import("anndata")
    adata <- anndata$read_h5ad(input_file)

    sce <- AnnData2SCE(adata, "counts", uns = FALSE, obsm = FALSE, obsp = FALSE)
    exprMatrix <- as(assay(sce, "counts"), "dgCMatrix")
    metadata <- as.data.frame(colData(sce))
    metadata_columns <- c(
        "Norm_Patient_Name", "Product_norm", "manual_celltype_annotation_high",
        "STATUS", "Antigen", "Time_Point", "Time_Point_Ranges", "orig_ident"
    )
    auc_df <- metadata[, intersect(metadata_columns, names(metadata)), drop = FALSE]
    auc_df$Cell <- colnames(sce)
    rm(adata, sce, metadata)
    invisible(gc())

    ##### Validate raw counts #####
    count_min <- Inf
    count_max <- -Inf
    nonfinite <- negative <- fractional <- 0
    count_starts <- seq.int(1L, length(exprMatrix@x), by = 10000000L)
    for (first in count_starts) {
        last <- min(first + 10000000L - 1L, length(exprMatrix@x))
        values <- exprMatrix@x[first:last]
        finite <- is.finite(values)
        nonfinite <- nonfinite + sum(!finite)
        negative <- negative + sum(values[finite] < 0)
        fractional <- fractional + sum(values[finite] != floor(values[finite]))
        if (any(finite)) {
            count_min <- min(count_min, min(values[finite]))
            count_max <- max(count_max, max(values[finite]))
        }
    }
    raw_counts_check <- list(
        passed = nonfinite == 0 && negative == 0 && fractional == 0,
        stored_values_checked = length(exprMatrix@x),
        nonfinite_values = nonfinite,
        negative_values = negative,
        fractional_values = fractional,
        minimum_stored_value = count_min,
        maximum_stored_value = count_max,
        cell_library_size_summary = summary(Matrix::colSums(exprMatrix))
    )
    rm(values, finite)
    if (!raw_counts_check$passed) {
        stop("X is not compatible with raw counts: found nonfinite, negative or fractional values.")
    }
    print(raw_counts_check)

    ##### Filter signature genes #####
    genes_Deng <- auc_parameters$signature
    for (alias in names(auc_parameters$aliases)) {
        if (!alias %in% rownames(exprMatrix) && auc_parameters$aliases[[alias]] %in% rownames(exprMatrix)) {
            genes_Deng[genes_Deng == alias] <- auc_parameters$aliases[[alias]]
        }
    }
    gene_audit <- data.frame(
        Provided_Gene = signature_genes,
        Atlas_Gene = genes_Deng,
        Present = genes_Deng %in% rownames(exprMatrix),
        Total_Counts = NA_real_,
        stringsAsFactors = FALSE
    )
    gene_audit$Total_Counts[gene_audit$Present] <- Matrix::rowSums(
        exprMatrix[genes_Deng[gene_audit$Present], , drop = FALSE]
    )
    gene_audit$Used <- gene_audit$Present & !is.na(gene_audit$Total_Counts) &
                      gene_audit$Total_Counts >= auc_parameters$min_total_counts
    filtered_genes <- gene_audit$Atlas_Gene[gene_audit$Used]
    if (!length(filtered_genes) || anyDuplicated(filtered_genes)) {
        stop("No valid, unique signature genes pass the expression filter.")
    }
    Gene_Sets_Merged <- list(Deng_IAC_Signature = filtered_genes)
    print(paste("Signature genes used:", length(filtered_genes), "of", length(signature_genes)))

    aucMaxRank <- ceiling(auc_parameters$auc_fraction * nrow(exprMatrix))
    block_starts <- seq.int(1L, ncol(exprMatrix), by = auc_parameters$block_size)
    auc_df$AUC <- NA_real_
    for (block_number in seq_along(block_starts)) {
        first <- block_starts[block_number]
        last <- min(first + auc_parameters$block_size - 1L, ncol(exprMatrix))
        block_seed <- auc_parameters$seed + block_number - 1L
        set.seed(block_seed)
        cells_rankings <- AUCell_buildRankings(
            exprMatrix[, first:last, drop = FALSE],
            BPPARAM = BiocParallel::MulticoreParam(auc_parameters$workers, RNGseed = block_seed),
            keepZeroesAsNA = auc_parameters$keepZeroesAsNA,
            plotStats = FALSE,
            verbose = FALSE
        )
        cells_AUC <- AUCell_calcAUC(
            Gene_Sets_Merged,
            cells_rankings,
            aucMaxRank = aucMaxRank,
            normAUC = auc_parameters$normAUC,
            verbose = FALSE
        )
        stopifnot(identical(colnames(getAUC(cells_AUC)), auc_df$Cell[first:last]))
        auc_df$AUC[first:last] <- as.numeric(getAUC(cells_AUC)["Deng_IAC_Signature", ])
        rm(cells_rankings, cells_AUC)
        invisible(gc())
        message("AUCell block ", block_number, "/", length(block_starts))
    }
    scoring <- list(
        expression_source = auc_parameters$expression_source,
        n_cells = nrow(auc_df),
        gene_universe = rownames(exprMatrix),
        gene_audit = gene_audit,
        genes_used = filtered_genes,
        aucMaxRank = aucMaxRank,
        raw_counts_check = raw_counts_check
    )
    rm(exprMatrix)
    invisible(gc())
    if (!identical(input_fingerprint(input_relative_path), auc_parameters$source)) {
        stop("The atlas input changed during scoring; no cache has been saved.")
    }
    cache <- list(
        parameters = auc_parameters,
        input_md5 = unname(tools::md5sum(input_file)),
        created_UTC = format(Sys.time(), tz = "UTC", usetz = TRUE),
        scoring = scoring,
        scores = auc_df
    )
    if (!identical(input_fingerprint(input_relative_path), auc_parameters$source) ||
        !valid_auc_cache(cache, auc_parameters)) {
        stop("AUCell cache failed validation and has not been saved.")
    }

    ##### Save AUCell cache #####
    save_auc_cache(cache, auc_file)
    message("Saved validated AUCell cache: ", auc_file)
} else {
    auc_df <- cache$scores
    message("Using validated AUCell cache; the atlas expression matrix was not loaded.")
}
stopifnot(
    !anyDuplicated(auc_df$Cell),
    all(is.finite(auc_df$AUC)),
    all(auc_df$AUC >= 0 & auc_df$AUC <= 1)
)

##### Define the three groups #####
iac_cells <- (
    auc_df$manual_celltype_annotation_high == "Monocyte-like T cells" &
    auc_df$STATUS == "DISEASE"
)
if (anyNA(iac_cells) || anyNA(auc_df$Time_Point_Ranges[iac_cells])) {
    stop("Missing IAC annotation, disease status or time-point metadata.")
}

auc_df$Group <- "Rest_of_Atlas"
auc_df$Group[iac_cells & auc_df$Time_Point_Ranges == "Infusion_Product"] <- "IACs_IP"
auc_df$Group[iac_cells & auc_df$Time_Point_Ranges != "Infusion_Product"] <- "IACs_Post"
auc_df$Group <- factor(auc_df$Group, levels = c("IACs_IP", "IACs_Post", "Rest_of_Atlas"))
if (any(table(auc_df$Group) == 0)) {
    stop("One of the comparison groups is empty.")
}
print(table(auc_df$Group))

##### Group summary #####
print(auc_df %>%
    group_by(Group) %>%
    summarise(
        N_cells = n(),
        Mean_AUC = mean(AUC),
        Median_AUC = median(AUC),
        .groups = "drop"
    ))

##### Plot and save PDF #####
group_counts <- table(auc_df$Group)
group_labels <- c(
    IACs_IP = paste0("IACs\nInfusion product\nn = ", format(group_counts[["IACs_IP"]], big.mark = ",")),
    IACs_Post = paste0("IACs\nPost-infusion\nn = ", format(group_counts[["IACs_Post"]], big.mark = ",")),
    Rest_of_Atlas = paste0("Rest of atlas\nn = ", format(group_counts[["Rest_of_Atlas"]], big.mark = ","))
)
max_auc <- max(auc_df$AUC)
.current_dir <- file.path(project_dir, "Resultados_Figuras", "Suplementarias")

p <- ggplot(auc_df, aes(x = Group, y = AUC)) +
    geom_violin(aes(fill = Group), scale = "width", trim = TRUE, alpha = 0.6, color = NA) +
    stat_summary(
        fun.data = "mean_sdl", fun.args = list(mult = 1),
        geom = "pointrange", color = "black"
    ) +
    scale_fill_manual(
        values = c("IACs_IP" = "#fdae61", "IACs_Post" = "#2c7bb6", "Rest_of_Atlas" = "#bdbdbd")
    ) +
    scale_x_discrete(labels = group_labels) +
    coord_cartesian(ylim = c(0, max_auc * 1.42)) +
    theme_bw() +
    theme(
        axis.text.x = element_text(size = 14),
        axis.text.y = element_text(size = 14),
        axis.title.y = element_text(size = 16),
        panel.grid = element_blank(),
        legend.position = "none"
    ) +
    labs(
        x = NULL,
        y = "AUC Deng IAC signature",
        title = NULL,
        subtitle = NULL,
        caption = NULL
    )

cairo_pdf(.output_path(.current_dir, "S7E_Deng_IAC_AUCell_Violins.pdf"), width = 8, height = 6)
print(p)
dev.off()

################################
######## END OF SCRIPT #########
################################
