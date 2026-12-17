###############################################################################
###############################################################################

# Program: Supplementary_Table_07.R
# Author: Sergio Cámara Peña
# Date: 04/06/2025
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
library(tidyverse)
library(reticulate)
use_python(python_path)

##### Read metadata and IL10 counts from the backed atlas #####
path <- file.path(project_dir, "Input")
file <- .input_path(path, "Python_scVI_adata_big_V4_state4.h5ad")
atlas <- reticulate::import("anndata", convert = FALSE)$read_h5ad(file, backed = "r")
obs <- reticulate::py_to_r(atlas$obs)
keep <- with(obs, Antigen %in% "Blood" & Time_Point_Ranges %in% "Infusion_Product" &
  !is.na(Stimulated) & Stimulated != "YES" & STATUS %in% "DISEASE" &
  !is.na(Anytime_CR) & Max_Response %in% c("CR", "NR"))

rows <- reticulate::import("numpy", convert = FALSE)$array(keep)
genes <- reticulate::py_to_r(atlas$var_names$tolist())
stopifnot(sum(genes == "IL10") == 1L)
view <- reticulate::py_get_item(atlas, reticulate::tuple(rows, "IL10"))
il10_counts <- as.numeric(reticulate::py_to_r(view$X$toarray()))
atlas$file$close()
stopifnot(all(is.finite(il10_counts)), all(il10_counts >= 0),
          all(il10_counts == floor(il10_counts)))

##### Pool infusion products by patient and subtype #####
cells <- obs[keep, ] %>%
  transmute(Norm_Patient_Name, Study = orig_ident,
            Response = factor(Max_Response, levels = c("CR", "NR")),
            Cell_Type = manual_celltype_annotation_high,
            IL10_Positive = il10_counts > 0)

patients <- distinct(cells, Norm_Patient_Name, Study, Response)
stopifnot(!anyNA(patients), !anyDuplicated(patients$Norm_Patient_Name))

subtype_counts <- cells %>%
  filter(!is.na(Cell_Type)) %>%
  group_by(Norm_Patient_Name, Cell_Type) %>%
  summarise(Cells = n(), IL10_Positive_Cells = sum(IL10_Positive), .groups = "drop")

patient_counts <- crossing(patients, Cell_Type = sort(unique(subtype_counts$Cell_Type))) %>%
  left_join(subtype_counts, by = c("Norm_Patient_Name", "Cell_Type")) %>%
  mutate(Cells = coalesce(Cells, 0L),
         IL10_Positive_Cells = coalesce(IL10_Positive_Cells, 0L),
         IL10_Positive_Percent = if_else(Cells > 0L, 100 * IL10_Positive_Cells / Cells, NA_real_))

##### Fit the patient-level contrast in studies with both responses #####
fit_subtype <- function(data) {
  model_data <- data %>%
    filter(Cells > 0L) %>%
    group_by(Study) %>%
    filter(n_distinct(Response) == 2L) %>%
    ungroup() %>%
    droplevels()
  result <- tibble(N_NR = sum(model_data$Response == "NR"),
                   N_CR = sum(model_data$Response == "CR"),
                   `NR - CR (percentage points)` = NA_real_, `P value` = NA_real_)
  if (nrow(model_data) == 0L) {
    return(result)
  }

  # A single study contributes only an intercept.
  formula <- if (n_distinct(model_data$Study) > 1L) {
    IL10_Positive_Percent ~ Response + Study
  } else {
    IL10_Positive_Percent ~ Response
  }
  fit <- lm(formula, data = model_data)
  estimate <- coef(fit)[["ResponseNR"]]
  result$`NR - CR (percentage points)` <- estimate
  if (df.residual(fit) > 0L && all(hatvalues(fit) < 1 - sqrt(.Machine$double.eps))) {
    se <- sqrt(sandwich::vcovHC(fit, type = "HC3")["ResponseNR", "ResponseNR"])
    if (is.finite(se) && se > 0) {
      result$`P value` <- 2 * pt(-abs(estimate / se), df = df.residual(fit))
    }
  }
  result
}

results <- patient_counts %>%
  group_by(Cell_Type) %>%
  group_modify(~ fit_subtype(.x)) %>%
  ungroup()
print(results, n = Inf)

.current_dir <- file.path(project_dir, "Resultados_Figuras", "Data")
write.csv(patient_counts, .output_path(.current_dir, "Figure_2G_Percentages.csv"), row.names = FALSE)
write.csv(results, .output_path(.current_dir, "Supplementary_Table_7.csv"), row.names = FALSE)

##### END OF SCRIPT #####
