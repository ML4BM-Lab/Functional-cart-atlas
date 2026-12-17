###############################################################################
###############################################################################

# Program: 3H.R
# Author: Sergio Cámara Peña
# Date: 04/12/2024
# Version: FINAL
# Additional info: Run Supplementary_Table_10.R first to generate the interaction estimates.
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

.generated_input_paths <- c(
    file.path(project_dir, "Resultados", "CD8_Short_Anytime_CR", "Supplementary_Table_10.csv")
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
            paste("Required generated input file does not exist. Checked:",
                  paste(c(path, input_path), collapse = ", "),
                  "- run Supplementary_Table_10.R to generate the interaction table."),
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

set.seed(2504)

##### Read files #####
.current_dir <- file.path(project_dir, "Resultados", "CD8_Short_Anytime_CR")
Final_result <- read.csv(.input_path(.current_dir, "Supplementary_Table_10.csv")) # Interaction results for Fig. 3h
estimate_columns <- c("delta", "se", "FDR_global")
required_columns <- c("program", "coef", estimate_columns)
expected_programs <- c("OXPHOS", "Wnt", "TGF-beta receptor regulation")
interaction_contrast <- "Time_Point_RangesEarly:Response_GroupNRPR"
if (!all(required_columns %in% names(Final_result)) ||
    nrow(Final_result) != length(expected_programs) ||
    !setequal(Final_result$program, expected_programs) ||
    anyNA(Final_result$coef) || !all(Final_result$coef == interaction_contrast) ||
    !all(vapply(Final_result[estimate_columns], function(x) is.numeric(x) && all(is.finite(x)), logical(1)))) {
    stop("Expected one complete interaction result per Fig. 3h pathway. Run Supplementary_Table_10.R.",
        call. = FALSE)
}
Final_result

# Use delta, se and FDR_global from this table for the interaction panel in GraphPad Prism.

################################
######## END OF SCRIPT #########
################################