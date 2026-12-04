###############################################################################
###############################################################################

# Program: 02_Impute_ICANS.R
# Author: Sergio Cámara Peña
# Version: FINAL
# Additional info: Run 01_Prepare_ICANS_Data.py first. Requires mice 3.19.0
# and MASS for ordinal imputation. Run 03_Analyse_ICANS_Imputations.R next.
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
  cat("Usage: Rscript 02_Impute_ICANS.R [--project-dir DIR] [--output-dir DIR]\n")
  cat("  --project-dir DIR  Project root (env: CART_ATLAS_PROJECT_DIR; default: Article directory)\n")
  cat("  --output-dir DIR   Patient input and RDS output directory\n")
  cat("                     Default: PROJECT_DIR/Resultados_Figuras/Data/Supplementary_Note_2\n")
  quit(status = 0)
}
.options <- .parse_path_args(.path_args, c("--project-dir", "--output-dir"))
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
input_file <- file.path(output_dir, "IAC_ICANS_data_for_multiple_imputation.csv")
output_file <- file.path(output_dir, "MI_imputation_models.RDS")
if (!file_test("-f", input_file)) {
  stop("Patient input does not exist: ", input_file, " - run 01_Prepare_ICANS_Data.py first.",
       call. = FALSE)
}
if (file.exists(output_file)) {
  stop("Output file already exists: ", output_file, call. = FALSE)
}

##### Import libraries and set imputation parameters #####
suppressPackageStartupMessages(library(mice))

m <- 50
maxit <- 20
seed <- 2504
icans_levels <- c("0", "1-2", "3-4")

set.seed(seed)

##### Read and validate patient-level data #####
patient_data <- read.csv(
  input_file,
  stringsAsFactors = FALSE,
  na.strings = c("", "NA")
)

predictor_columns <- c("IAC_presence", "Study", "Age_Group", "Sex", "CoStim")
required_columns <- c("Norm_Patient_Name", "ICANS_Grade_Range", predictor_columns)
missing_columns <- setdiff(required_columns, names(patient_data))
if (length(missing_columns) > 0L) {
  stop("Missing patient input columns: ", paste(missing_columns, collapse = ", "))
}
if (nrow(patient_data) != 88 || anyNA(patient_data$Norm_Patient_Name) ||
    anyDuplicated(patient_data$Norm_Patient_Name)) {
  stop("The input must contain 88 unique patients with non-missing IDs.")
}

# Check labels before factor conversion can turn unexpected values into NA.
icans_values <- as.character(patient_data$ICANS_Grade_Range)
unexpected_icans <- setdiff(icans_values[!is.na(icans_values)], icans_levels)
if (length(unexpected_icans) > 0L) {
  stop("Unexpected ICANS categories: ", paste(unexpected_icans, collapse = ", "))
}
patient_data$ICANS_Grade_Range <- ordered(icans_values, levels = icans_levels)
patient_data$IAC_presence <- factor(patient_data$IAC_presence, levels = c("No", "Yes"))
patient_data$Age_Group <- factor(patient_data$Age_Group, levels = c("<40", "40-60", ">60"))
patient_data$Sex <- factor(patient_data$Sex)
patient_data$CoStim <- factor(patient_data$CoStim)

if (anyNA(patient_data[predictor_columns])) {
  stop("The imputation predictors must not contain missing or invalid values.")
}
if (sum(is.na(patient_data$ICANS_Grade_Range)) != 43) {
  stop("The input must contain 43 missing ICANS values.")
}

##### Define the two missingness scenarios #####
# Scenario 1 excludes Haradvala and imputes the 14 intermittent missing values.
scenario_1 <- patient_data[patient_data$Study != "Haradvala_et_al", ]
scenario_1$Study_Group <- factor(
  ifelse(
    scenario_1$Study == "Li_X_Cancer_Cell_letter_et_al",
    "Li_X_Cancer_Cell_letter_et_al",
    "Other"
  ),
  levels = c("Other", "Li_X_Cancer_Cell_letter_et_al")
)

# Scenario 2 includes all patients. Haradvala has no observed ICANS data.
# The full-cohort predictions extrapolate across studies.
scenario_2 <- patient_data

if (nrow(scenario_1) != 59 || sum(is.na(scenario_1$ICANS_Grade_Range)) != 14) {
  stop("Scenario 1 must contain 59 patients and 14 missing ICANS values.")
}
if (nrow(scenario_2) != 88 || sum(is.na(scenario_2$ICANS_Grade_Range)) != 43) {
  stop("Scenario 2 must contain 88 patients and 43 missing ICANS values.")
}

##### Fit the ordinal imputation models #####
run_imputation <- function(data, predictors, scenario, extrapolative) {
  mice_data <- data[c("ICANS_Grade_Range", predictors)]
  method <- setNames(rep("", ncol(mice_data)), names(mice_data))
  method["ICANS_Grade_Range"] <- "polr"

  predictor_matrix <- matrix(
    0,
    ncol(mice_data),
    ncol(mice_data),
    dimnames = list(names(mice_data), names(mice_data))
  )
  predictor_matrix["ICANS_Grade_Range", predictors] <- 1

  # Only missing ICANS values are imputed.
  where <- is.na(mice_data)
  where[, names(mice_data) != "ICANS_Grade_Range"] <- FALSE

  mice_warnings <- character(0)
  imputation <- withCallingHandlers(
    mice(
      mice_data,
      m = m,
      maxit = maxit,
      method = method,
      predictorMatrix = predictor_matrix,
      where = where,
      seed = seed,
      printFlag = FALSE,
      remove.constant = FALSE,
      remove.collinear = FALSE,
      polr.to.loggedEvents = TRUE
    ),
    warning = function(w) {
      mice_warnings <<- c(mice_warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )

  list(
    imputation = imputation,
    patient_data = data,
    predictors = predictors,
    scenario = scenario,
    extrapolative = extrapolative,
    warnings = unique(mice_warnings)
  )
}

models <- list(
  scenario_1 = run_imputation(
    scenario_1,
    c("IAC_presence", "Age_Group", "Sex", "CoStim", "Study_Group"),
    "Intermittent missingness",
    FALSE
  ),
  scenario_2 = run_imputation(
    scenario_2,
    c("IAC_presence", "Age_Group", "Sex", "CoStim"),
    "Full-cohort extrapolative analysis",
    TRUE
  )
)

##### Save the imputation objects #####
packages <- c("mice", "MASS", "nnet")
analysis_object <- list(
  models = models,
  m = m,
  maxit = maxit,
  seed = seed,
  icans_levels = icans_levels,
  package_versions = data.frame(
    Package = c("R", packages),
    Version = c(
      as.character(getRversion()),
      vapply(packages, function(package) as.character(packageVersion(package)), character(1))
    ),
    row.names = NULL
  )
)

saveRDS(analysis_object, output_file)
print(analysis_object$package_versions, row.names = FALSE)
cat("Imputation objects:", output_file, "\n")
