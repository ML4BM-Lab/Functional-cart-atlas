###############################################################################
###############################################################################

# Program: Supplementary_Table_10_Exact_CI.R
# Date: 02/12/2026
# Version: FINAL
# Additional info: Run Supplementary_Table_10.py first to generate Supplementary_Table_10_Fisher_2x2.csv.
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

##### Import libraries #####
library(exact2x2)

##### Read and validate the exported Fisher table #####
data_dir <- file.path(project_dir, "Resultados_Figuras", "Data")
input_path <- file.path(data_dir, "Supplementary_Table_10_Fisher_2x2.csv")
if (!file.exists(input_path)) {
    stop(
        paste("Required input file does not exist:", input_path, "- run Supplementary_Table_10.py first"),
        call. = FALSE
    )
}

input <- read.csv(
    input_path, check.names = FALSE, row.names = NULL, colClasses = "character", fill = FALSE
)
if (!identical(names(input), c("IACs", "Severe ICANS", "Mild ICANS")) ||
    !identical(input$IACs, c("IAC Yes", "IAC No"))) {
    stop(
        "Expected columns IACs, Severe ICANS, Mild ICANS and rows IAC Yes, IAC No in that order.",
        call. = FALSE
    )
}

counts <- as.matrix(input[-1L])
rownames(counts) <- input$IACs
suppressWarnings(storage.mode(counts) <- "double")
if (any(!is.finite(counts)) || any(counts < 0 | counts != trunc(counts))) {
    stop("Fisher table counts must be finite non-negative integers.", call. = FALSE)
}
if (any(rowSums(counts) == 0) || any(colSums(counts) == 0)) {
    stop("Fisher table row and column totals must be positive.", call. = FALSE)
}

##### Calculate the two-sided Fisher test and matching exact confidence interval #####
sample_or <- (counts[1L, 1L] * counts[2L, 2L]) / (counts[1L, 2L] * counts[2L, 1L])
result <- exact2x2::fisher.exact(
    counts,
    or = 1,
    alternative = "two.sided",
    tsmethod = "minlike",
    conf.int = TRUE,
    conf.level = 0.95
)

##### Write the exact confidence interval and method #####
# Keep enough digits for the numeric results to round-trip through CSV.
output <- data.frame(
    Odds_Ratio = sprintf("%.17g", sample_or),
    P_Value = sprintf("%.17g", result$p.value),
    OR_Exact_CI_Low = sprintf("%.17g", result$conf.int[[1L]]),
    OR_Exact_CI_High = sprintf("%.17g", result$conf.int[[2L]]),
    CI_Method = "Two-sided Fisher exact test inversion (minlike)",
    Confidence_Level = attr(result$conf.int, "conf.level"),
    Multiplicity_Adjustment = "None",
    Exact2x2_Version = as.character(packageVersion("exact2x2"))
)
write.csv(output, file.path(data_dir, "Supplementary_Table_10_Exact_CI.csv"), row.names = FALSE)

##### END OF SCRIPT #####
