###############################################################################
###############################################################################

# Program: 03_Analyse_ICANS_Imputations.R
# Author: Sergio Cámara Peña
# Version: FINAL
# Additional info: Requires mice and the RDS from 02_Impute_ICANS.R, or an
# existing compatible RDS, and the global CSV from Supplementary_Table_12_Exact_CI.R.
# Machine: Rocinante

###############################################################################
###############################################################################

## Command-line and environment path configuration

.path_script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
.script_dir <- if (length(.path_script_arg) > 0) {
  dirname(normalizePath(sub("^--file=", "", .path_script_arg[[1]]), mustWork = TRUE))
} else {
  getwd()
}

.find_article_dir <- function(path) {
  current <- normalizePath(path, mustWork = TRUE)
  repeat {
    if (basename(current) == "Article") {
      return(current)
    }
    article_child <- file.path(current, "Article")
    if (dir.exists(article_child)) {
      return(normalizePath(article_child, mustWork = TRUE))
    }
    parent <- dirname(current)
    if (identical(parent, current)) {
      return(path)
    }
    current <- parent
  }
}

.parse_path_args <- function(args, allowed) {
  options <- list()
  while (length(args) > 0L) {
    flag <- sub("=.*$", "", args[[1L]])
    if (!flag %in% allowed) {
      stop("Unknown argument: ", flag, call. = FALSE)
    }
    if (grepl("=", args[[1L]], fixed = TRUE)) {
      value <- sub("^[^=]+=", "", args[[1L]])
      args <- args[-1L]
    } else {
      if (length(args) < 2L || startsWith(args[[2L]], "--")) {
        stop("Missing value for ", flag, call. = FALSE)
      }
      value <- args[[2L]]
      args <- args[-c(1L, 2L)]
    }
    if (!nzchar(value)) {
      stop("Missing value for ", flag, call. = FALSE)
    }
    options[[flag]] <- value
  }
  options
}

.path_args <- if (interactive()) character() else commandArgs(trailingOnly = TRUE)
if (any(.path_args %in% c("-h", "--help"))) {
  cat("Usage: Rscript 03_Analyse_ICANS_Imputations.R [options]\n")
  cat("  --project-dir DIR    Project root (env: CART_ATLAS_PROJECT_DIR; default: Article directory)\n")
  cat("  --output-dir DIR     Default: PROJECT_DIR/Resultados_Figuras/Data/Supplementary_Note_2\n")
  cat("  --imputations FILE   Default: OUTPUT_DIR/MI_imputation_models.RDS\n")
  cat("  --table12-ci FILE    Default: PROJECT_DIR/Resultados_Figuras/Data/Supplementary_Table_12_Exact_CI.csv\n")
  quit(status = 0)
}
.options <- .parse_path_args(
  .path_args, c("--project-dir", "--output-dir", "--imputations", "--table12-ci")
)
project_dir <- .options[["--project-dir"]]
if (is.null(project_dir)) {
  project_dir <- Sys.getenv("CART_ATLAS_PROJECT_DIR", unset = "")
  if (!nzchar(project_dir)) {
    project_dir <- .find_article_dir(.script_dir)
  }
}
project_dir <- path.expand(project_dir)
if (!dir.exists(project_dir)) {
  stop("Project directory does not exist: ", project_dir, call. = FALSE)
}
project_dir <- normalizePath(project_dir, mustWork = TRUE)

output_dir <- .options[["--output-dir"]]
if (is.null(output_dir)) {
  output_dir <- file.path(project_dir, "Resultados_Figuras", "Data", "Supplementary_Note_2")
}
output_dir <- path.expand(output_dir)

imputation_file <- .options[["--imputations"]]
if (is.null(imputation_file)) {
  imputation_file <- file.path(output_dir, "MI_imputation_models.RDS")
}
reference_file <- .options[["--table12-ci"]]
if (is.null(reference_file)) {
  reference_candidates <- file.path(
    c(file.path(project_dir, "Resultados_Figuras", "Data"), file.path(project_dir, "Input")),
    "Supplementary_Table_12_Exact_CI.csv"
  )
} else {
  reference_candidates <- path.expand(reference_file)
}
imputation_file <- path.expand(imputation_file)
available <- reference_candidates[file_test("-f", reference_candidates)]
output_file <- file.path(output_dir, "Supplementary_Note_2_ICANS_Sensitivity_Results.csv")
if (!file_test("-f", imputation_file)) {
  stop("Imputation RDS does not exist: ", imputation_file,
       " - run 02_Impute_ICANS.R or set --imputations.", call. = FALSE)
}
if (!length(available)) {
  stop("Table 12 reference CSV does not exist. Checked: ", paste(reference_candidates, collapse = ", "),
       " - run Supplementary_Table_12_Exact_CI.R or set --table12-ci.", call. = FALSE)
}
reference_file <- available[[1]]
if (file.exists(output_file)) {
  stop("Output file already exists: ", output_file, call. = FALSE)
}

##### Read the global complete-case result from Supplementary Table 12 #####
reference <- read.csv(reference_file, stringsAsFactors = FALSE)
estimate_columns <- c("Odds_Ratio", "P_Value", "OR_Exact_CI_Low", "OR_Exact_CI_High")
reference_columns <- c(
  estimate_columns, "CI_Method", "Confidence_Level", "Multiplicity_Adjustment",
  "Exact2x2_Version"
)
if (nrow(reference) != 1L || !all(reference_columns %in% names(reference))) {
  stop("The Table 12 reference must contain one global result and its method metadata.")
}
if (
  anyNA(reference[reference_columns]) ||
  !all(vapply(reference[estimate_columns], is.numeric, logical(1))) ||
  any(!is.finite(unlist(reference[estimate_columns], use.names = FALSE))) ||
  reference$Odds_Ratio <= 0 ||
  reference$P_Value < 0 || reference$P_Value > 1 ||
  reference$OR_Exact_CI_Low <= 0 || reference$OR_Exact_CI_Low > reference$OR_Exact_CI_High ||
  reference$CI_Method != "Two-sided Fisher exact test inversion (minlike)" ||
  reference$Confidence_Level != 0.95 || reference$Multiplicity_Adjustment != "None" ||
  !nzchar(reference$Exact2x2_Version)
) {
  stop("The Table 12 reference must contain a valid 95% minlike interval and an unadjusted P value.")
}

complete_case <- data.frame(
  Analysis = "Original complete-case Supplementary Table 12",
  Extrapolative = FALSE,
  N_imputations = NA_integer_,
  Regression_N_min = NA_integer_,
  Regression_N_max = NA_integer_,
  Dfcom = NA_real_,
  Pooled_df = NA_real_,
  Odds_ratio = reference$Odds_Ratio,
  Pooled_log_OR_SE = NA_real_,
  CI_95_lower = reference$OR_Exact_CI_Low,
  CI_95_upper = reference$OR_Exact_CI_High,
  CI_method = reference$CI_Method,
  P_value_unadjusted = reference$P_Value,
  P_value_method = "Two-sided Fisher exact test",
  Multiplicity_adjustment = reference$Multiplicity_Adjustment,
  Exact2x2_version = reference$Exact2x2_Version
)

##### Load the completed imputations #####
suppressPackageStartupMessages(library(mice))
cat("Analysis software: R", as.character(getRversion()),
    "| mice", as.character(getNamespaceVersion("mice")),
    "| broom", as.character(getNamespaceVersion("broom")), "\n")

analysis_object <- readRDS(imputation_file)
models <- analysis_object$models
m <- analysis_object$m
icans_levels <- analysis_object$icans_levels
if (
  !identical(names(models), c("scenario_1", "scenario_2")) || !isTRUE(m == 50L) ||
  !identical(icans_levels, c("0", "1-2", "3-4")) ||
  !isTRUE(analysis_object$maxit == 20L) || !isTRUE(analysis_object$seed == 2504L)
) {
  stop("The RDS does not match the two ICANS imputation scenarios and settings.")
}

##### Fit the severe ICANS regression in each completed dataset #####
analyse_scenario <- function(model_information) {
  scenario <- model_information$scenario
  imputation <- model_information$imputation
  patient_data <- model_information$patient_data
  original_icans <- as.character(patient_data$ICANS_Grade_Range)
  observed_index <- !is.na(original_icans)
  if (!inherits(imputation, "mids") || !isTRUE(imputation$m == m)) {
    stop("Expected ", m, " completed datasets for ", scenario, ".")
  }

  if (length(model_information$warnings) > 0L) {
    cat(scenario, "- imputation warnings:", paste(model_information$warnings, collapse = " | "), "\n")
  }
  if (!is.null(imputation$loggedEvents) && nrow(imputation$loggedEvents) > 0L) {
    cat(scenario, "- imputation events:\n")
    print(imputation$loggedEvents)
  }

  fitted_models <- vector("list", m)
  for (imputation_number in seq_len(m)) {
    completed_data <- complete(imputation, imputation_number)
    completed_icans <- as.character(completed_data$ICANS_Grade_Range)
    if (nrow(completed_data) != nrow(patient_data)) {
      stop("A completed dataset has the wrong number of patients.")
    }
    if (!identical(completed_icans[observed_index], original_icans[observed_index])) {
      stop("An observed ICANS value changed during imputation.")
    }
    if (anyNA(completed_icans) || any(!completed_icans %in% icans_levels)) {
      stop("A completed dataset has a missing or unexpected ICANS category.")
    }

    # Grade 0 is excluded from the comparison of grades 3-4 versus 1-2.
    regression_index <- completed_icans %in% c("1-2", "3-4")
    regression_data <- data.frame(
      Severe_ICANS = as.integer(completed_icans[regression_index] == "3-4"),
      IAC_presence = factor(
        completed_data$IAC_presence[regression_index],
        levels = c("No", "Yes")
      )
    )
    if (
      anyNA(regression_data$IAC_presence) ||
      length(unique(regression_data$Severe_ICANS)) != 2L ||
      nlevels(droplevels(regression_data$IAC_presence)) != 2L
    ) {
      stop("A regression has invalid IAC values or lacks variation in ICANS or IAC presence.")
    }

    glm_warnings <- character(0)
    fitted_model <- withCallingHandlers(
      glm(Severe_ICANS ~ IAC_presence, data = regression_data, family = binomial()),
      warning = function(w) {
        glm_warnings <<- c(glm_warnings, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    )
    if (length(glm_warnings) > 0L) {
      warning(
        scenario, " - imputation ", imputation_number, ": ",
        paste(glm_warnings, collapse = " | "), call. = FALSE, immediate. = TRUE
      )
    }

    coefficients <- coef(fitted_model)
    if (!fitted_model$converged || any(!is.finite(coefficients))) {
      stop("Invalid logistic regression for ", scenario, ", imputation ", imputation_number, ".")
    }
    if (any(abs(coefficients) > 20) ||
        any(grepl("0 or 1 occurred|separation", glm_warnings))) {
      warning(
        "Possible separation for ", scenario, ", imputation ", imputation_number, ".",
        call. = FALSE, immediate. = TRUE
      )
    }
    fitted_models[[imputation_number]] <- fitted_model
  }

  ##### Pool the regression coefficients with Rubin's rules #####
  # Eligibility can vary across imputations. Use the smallest residual degrees
  # of freedom across the completed-data fits for the Barnard-Rubin adjustment.
  residual_df <- vapply(fitted_models, df.residual, numeric(1L))
  if (any(!is.finite(residual_df)) || any(residual_df < 1)) {
    stop("Invalid residual degrees of freedom for ", scenario, ".")
  }
  dfcom <- min(residual_df)
  pooled_table <- summary(pool(as.mira(fitted_models), dfcom = dfcom), conf.int = TRUE)
  term <- pooled_table[pooled_table$term == "IAC_presenceYes", ]
  if (nrow(term) != 1L || any(!is.finite(c(
    term$estimate, term$std.error, term$df, term[["2.5 %"]], term[["97.5 %"]], term$p.value
  )))) {
    stop("Invalid pooled IAC-presence result for ", scenario, ".")
  }

  n <- vapply(fitted_models, nobs, numeric(1L))
  data.frame(
    Analysis = scenario,
    Extrapolative = model_information$extrapolative,
    N_imputations = m,
    Regression_N_min = min(n),
    Regression_N_max = max(n),
    Dfcom = dfcom,
    Pooled_df = term$df,
    Odds_ratio = exp(term$estimate),
    Pooled_log_OR_SE = term$std.error,
    CI_95_lower = exp(term[["2.5 %"]]),
    CI_95_upper = exp(term[["97.5 %"]]),
    CI_method = "Approximate Rubin pooled t interval with Barnard-Rubin degrees of freedom",
    P_value_unadjusted = term$p.value,
    P_value_method = "Two-sided pooled Wald t test",
    Multiplicity_adjustment = "None",
    Exact2x2_version = NA_character_
  )
}

##### Save the complete-case and pooled results #####
results <- do.call(rbind, c(list(complete_case), unname(lapply(models, analyse_scenario))))
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
write.csv(results, output_file, row.names = FALSE, na = "")
print(results[c("Analysis", "Dfcom", "Odds_ratio", "CI_95_lower", "CI_95_upper",
                "P_value_unadjusted")], row.names = FALSE)
cat("ICANS sensitivity results:", output_file, "\n")
