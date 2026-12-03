###############################################################################
###############################################################################

# Program: Supplementary_Table_10_Exact_CI.R
# Date: 02/12/2026
# Version: FINAL
# Additional info: Run Supplementary_Table_10.py first with the same project directory.
# This script writes the global and study results and removes the temporary study counts.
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
    if (nzchar(environment)) {
        environment_value <- Sys.getenv(environment, unset = "")
        if (nzchar(environment_value)) {
            return(environment_value)
        }
    }
    fallback
}
if (!interactive() && any(.path_args %in% c("-h", "--help"))) {
    cat("Path options:\n")
    cat("  --project-dir DIR   Project root (env: CART_ATLAS_PROJECT_DIR; default: Article directory)\n")
    cat("  --study-counts FILE Override the default path for temporary study counts\n")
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

repository_dir <- dirname(.article_dir)
is_repository_path <- function(path) {
    identical(path, repository_dir) || startsWith(path, paste0(repository_dir, .Platform$file.sep))
}
study_counts_path <- .get_path_arg("--study-counts", "", "")
if (!nzchar(study_counts_path)) {
    if (is_repository_path(project_dir)) {
        project_key <- digest::digest(enc2utf8(project_dir), algo = "sha256", serialize = FALSE)
        study_counts_path <- file.path(
            dirname(repository_dir), paste0(".Supplementary_Table_10_Study_Counts-", project_key, ".csv")
        )
    } else {
        study_counts_path <- file.path(project_dir, ".Supplementary_Table_10_Study_Counts.csv")
    }
}
study_counts_path <- path.expand(study_counts_path)
if (!file_test("-f", study_counts_path)) {
    stop(
        paste("Required study counts file does not exist:", study_counts_path,
              "- run Supplementary_Table_10.py first with the same project directory"),
        call. = FALSE
    )
}
study_counts_path <- normalizePath(study_counts_path, mustWork = TRUE)
if (is_repository_path(study_counts_path)) {
    stop("Temporary study counts must be outside the repository.", call. = FALSE)
}

##### Import libraries #####
library(exact2x2)

read_fisher_csv <- function(path) {
    read.csv(path, check.names = FALSE, row.names = NULL, colClasses = "character", fill = FALSE)
}

parse_counts <- function(input) {
    counts <- as.matrix(input)
    suppressWarnings(storage.mode(counts) <- "double")
    if (any(!is.finite(counts)) || any(counts < 0 | counts != trunc(counts))) {
        stop("Fisher table counts must be finite non-negative integers.", call. = FALSE)
    }
    counts
}

calculate_fisher <- function(counts) {
    status <- "Estimable"
    if (any(rowSums(counts) == 0)) {
        status <- "Not estimable - no variation in IAC status"
    } else if (any(colSums(counts) == 0)) {
        status <- "Not estimable - no variation in ICANS severity"
    }
    if (status == "Estimable") {
        sample_or <- (counts[1L, 1L] * counts[2L, 2L]) / (counts[1L, 2L] * counts[2L, 1L])
        result <- exact2x2::fisher.exact(
            counts,
            or = 1,
            alternative = "two.sided",
            tsmethod = "minlike",
            conf.int = TRUE,
            conf.level = 0.95
        )
        estimates <- c(sample_or, result$p.value, result$conf.int)
    } else {
        # A zero margin fixes the only possible table, so its two-sided p-value is 1.
        estimates <- c(NA_real_, 1, NA_real_, NA_real_)
    }
    # Keep enough digits for the numeric results to round-trip through CSV.
    formatted <- sprintf("%.17g", estimates)
    formatted[is.na(estimates)] <- NA_character_
    data.frame(
        Odds_Ratio = formatted[[1L]],
        P_Value = formatted[[2L]],
        OR_Exact_CI_Low = formatted[[3L]],
        OR_Exact_CI_High = formatted[[4L]],
        CI_Method = "Two-sided Fisher exact test inversion (minlike)",
        Confidence_Level = 0.95,
        Multiplicity_Adjustment = "None",
        Exact2x2_Version = as.character(packageVersion("exact2x2")),
        OR_CI_Status = status
    )
}

##### Read and validate the exported Fisher table #####
data_dir <- file.path(project_dir, "Resultados_Figuras", "Data")
input_path <- file.path(data_dir, "Supplementary_Table_10_Fisher_2x2.csv")
if (!file.exists(input_path)) {
    stop(
        paste("Required input file does not exist:", input_path, "- run Supplementary_Table_10.py first"),
        call. = FALSE
    )
}

input <- read_fisher_csv(input_path)
if (!identical(names(input), c("IACs", "Severe ICANS", "Mild ICANS")) ||
    !identical(input$IACs, c("IAC Yes", "IAC No"))) {
    stop(
        "Expected columns IACs, Severe ICANS, Mild ICANS and rows IAC Yes, IAC No in that order.",
        call. = FALSE
    )
}

counts <- parse_counts(input[-1L])
rownames(counts) <- input$IACs
if (any(rowSums(counts) == 0) || any(colSums(counts) == 0)) {
    stop("Fisher table row and column totals must be positive.", call. = FALSE)
}

##### Read and validate the exported study counts #####
study_input <- read_fisher_csv(study_counts_path)
count_columns <- c(
    "IAC_Yes_ICANS_3_4", "IAC_Yes_ICANS_1_2",
    "IAC_No_ICANS_3_4", "IAC_No_ICANS_1_2"
)
if (!identical(names(study_input), c("Study_ID", count_columns)) || nrow(study_input) == 0L) {
    stop("Expected one row per study with Study_ID and the four Fisher counts.", call. = FALSE)
}
study_ids <- study_input$Study_ID
if (anyNA(study_ids) || any(!nzchar(study_ids) | trimws(study_ids) != study_ids) ||
    anyDuplicated(study_ids)) {
    stop("Study identifiers must be non-empty and unique.", call. = FALSE)
}
study_counts <- parse_counts(study_input[count_columns])
n_patients <- rowSums(study_counts)
if (any(n_patients == 0) || any(colSums(study_counts) != as.vector(t(counts)))) {
    stop("Study counts must be non-empty and sum to the global Fisher table.", call. = FALSE)
}

##### Apply the same exact method to the global and study counts #####
output <- calculate_fisher(counts)
output$OR_CI_Status <- NULL
estimates <- lapply(seq_len(nrow(study_counts)), function(i) {
    calculate_fisher(matrix(study_counts[i, ], nrow = 2L, byrow = TRUE))
})
study_estimates <- do.call(rbind, estimates)
names(study_estimates)[names(study_estimates) == "P_Value"] <- "P_Value_Unadjusted"
study_output <- cbind(
    Study_ID = study_ids, N_Patients = n_patients, as.data.frame(study_counts), study_estimates
)

##### Write the exact confidence intervals and methods #####
write.csv(output, file.path(data_dir, "Supplementary_Table_10_Exact_CI.csv"), row.names = FALSE)
write.csv(
    study_output,
    file.path(data_dir, "Supplementary_Table_10_Study_Stratified.csv"),
    row.names = FALSE
)
if (unlink(study_counts_path, expand = FALSE) != 0L || file.exists(study_counts_path)) {
    stop(paste("Could not remove temporary study counts:", study_counts_path), call. = FALSE)
}

##### END OF SCRIPT #####
