###############################################################################
###############################################################################

# Program: Supplementary_Table_09.R
# Author: Sergio Cámara Peña
# Date: 04/12/2024
# Version: FINAL
# Additional info: Run Dreamlet_CD8_short_anytime_CR.R first to generate Dreamlet_CD8_Fig3h_joint.rds.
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

.generated_input_paths <- c(
    file.path(project_dir, "Resultados", "CD8_Short_Anytime_CR", "Dreamlet_CD8_Fig3h_joint.rds")
)

.input_path <- function(directory, ...) {
    path <- file.path(directory, ...)
    if (file.exists(path) || dir.exists(path)) {
        return(path)
    }
    if (path %in% .generated_input_paths) {
        input_path <- file.path(project_dir, "Input", basename(path))
        if (file.exists(input_path)) {
            return(input_path)
        }
        stop(
            paste("Required generated input file does not exist. Checked:", paste(c(path, input_path), collapse = ", ")),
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
library(tidyverse)
library(cowplot)
library(patchwork)
library(dreamlet)
library(SingleCellExperiment)
library(zenith)
library(zellkonverter)
library(kableExtra)
library(scattermore)
library(EnrichmentBrowser)
library(GSEABase)
library(Cairo)
library(SMFilter)

library(reticulate)
use_python(python_path)
anndata <- reticulate::import("anndata")

.current_dir <- file.path(.article_dir, "3_Plotting", "Functions")
source(.input_path(.current_dir, "add_NTotalGenes.R"))

set.seed(2504)

##### Read files #####
.current_dir <- file.path(project_dir, "Resultados", "CD8_Short_Anytime_CR")
joint <- readRDS(.input_path(.current_dir, "Dreamlet_CD8_Fig3h_joint.rds"))
stopifnot(length(joint$gene_collections) == 5L,
    joint$interaction_contrast %in% coefNames(joint$fit))

# Use the gene-level time-by-response interaction from the same joint fit.
all_routes <- dplyr::bind_rows(lapply(names(joint$gene_collections), function(collection) {
    result <- zenith_gsa(joint$fit, joint$gene_collections[[collection]],
        coefs = joint$interaction_contrast, n_genes_min = 20)
    dplyr::mutate(result, library = collection)
}))
all_routes <- all_routes %>%
    dplyr::rename(FDR_collection = FDR, p_two_sided = PValue) %>%
    dplyr::mutate(FDR_global = p.adjust(p_two_sided, method = "BH"),
        n_routes_global = sum(is.finite(p_two_sided)))

# Select the panel only after adjusting across all five collections.
selected_routes <- data.frame(
    program = c("OXPHOS", "Wnt", "TGF-beta receptor regulation"),
    library = c("Custom", "WikiPathway_2023_Human", "GO_Biological_Process_2023"),
    Geneset = c("Oxidative Phosphorylation", "ER224_Wnt_Signaling_Pathway_WP363",
        "ER4809_Regulation_Of_Transforming_Growth_Factor_Beta_Receptor_Signaling_Pathway_(GO0017015)"),
    previous_atlas_direction = c("Down", "Up", "Up")
)
results <- selected_routes %>%
    dplyr::left_join(all_routes, by = c("library", "Geneset")) %>%
    dplyr::mutate(p_one_sided = dplyr::if_else(previous_atlas_direction == "Down", p.less, p.greater),
        sig = dplyr::case_when(
            is.na(FDR_global) ~ NA_character_,
            FDR_global <= 0.001 ~ "***",
            FDR_global <= 0.01 ~ "**",
            FDR_global <= 0.05 ~ "*",
            TRUE ~ "ns"
        ))
print(results)
write.csv(results, .output_path(.current_dir, "Supplementary_Table_9.csv"), row.names = FALSE)

################################
######## END OF SCRIPT #########
################################
