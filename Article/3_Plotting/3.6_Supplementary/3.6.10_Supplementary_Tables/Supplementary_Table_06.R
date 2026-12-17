###############################################################################
###############################################################################

# Program: Supplementary_Table_06.R
# Author: Sergio Cámara Peña
# Date: 04/06/2025
# Version: FINAL
# Additional info: Run AUCell_CD8_IL10_CR.R or AUCell_CD8_IL10_NR.R first to generate both auc_long RDS files.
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
.input_path <- function(directory, ...) {
    path <- file.path(directory, ...)
    if (file_test("-f", path)) {
        return(path)
    }
    alternate <- file.path(project_dir, "Input", basename(path))
    if (file_test("-f", alternate)) {
        return(alternate)
    }
    stop("Required input file does not exist. Checked: ", path, ", ", alternate, call. = FALSE)
}
.output_path <- function(directory, ...) {
    path <- file.path(directory, ...)
    dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
    path
}

##### Import libraries #####
library(dplyr)
library(lmerTest)

##### Read the per-cell scores in their original atlas order #####
.current_dir <- file.path(project_dir, "Resultados", "AUCell_CD8_IL10_NR")
auc_long_NR <- readRDS(.input_path(.current_dir, "auc_long_NR.RDS"))

.current_dir <- file.path(project_dir, "Resultados", "AUCell_CD8_IL10_CR")
auc_long_CR <- readRDS(.input_path(.current_dir, "auc_long_CR.RDS"))

required <- c("Cell", "Cell_Type", "AUC", "Response", "Study", "Norm_Patient_Name", "Atlas_Order")
if (!all(required %in% intersect(names(auc_long_NR), names(auc_long_CR)))) {
  stop("Run either AUCell_CD8_IL10 producer to regenerate the scores and patient metadata.")
}
# Match the 15 significant digits in the validated per-cell export.
auc_combined <- bind_rows(auc_long_NR, auc_long_CR) %>%
  arrange(Atlas_Order) %>%
  mutate(AUC = type.convert(sprintf("%.15g", AUC), as.is = TRUE),
         Response = factor(Response, levels = c("CR", "NR")),
         Study = as.character(Study), Norm_Patient_Name = as.character(Norm_Patient_Name))
stopifnot(!anyDuplicated(auc_combined$Cell), !anyNA(auc_combined[required]),
          identical(auc_combined$Atlas_Order, seq_len(nrow(auc_combined))))
patients <- distinct(auc_combined, Norm_Patient_Name, Study, Response)
stopifnot(!anyDuplicated(patients$Norm_Patient_Name))

# Keep the patients in studies with both responses within each subtype.
auc_eligible <- auc_combined %>%
  group_by(Cell_Type, Study) %>%
  filter(n_distinct(Response) == 2L) %>%
  ungroup()

##### Fit the mixed model once per subtype #####
fit_subtype <- function(data) {
  fit <- lmer(AUC ~ Response + Study + (1 | Norm_Patient_Name), data = data, REML = TRUE,
              control = lme4::lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 100000)))
  response <- coef(summary(fit, ddf = "Satterthwaite"))["ResponseNR", ]
  patients <- distinct(data, Norm_Patient_Name, Response)
  tibble(
    N_NR = sum(patients$Response == "NR"),
    N_CR = sum(patients$Response == "CR"),
    NR_median = median(data$AUC[data$Response == "NR"]),
    CR_median = median(data$AUC[data$Response == "CR"]),
    `NR - CR (AUC)` = unname(response["Estimate"]),
    `P value` = unname(response["Pr(>|t|)"]),
    SE = unname(response["Std. Error"]),
    df = unname(response["df"])
  )
}

model_results <- auc_eligible %>%
  group_by(Cell_Type) %>%
  group_modify(~ fit_subtype(.x)) %>%
  ungroup()
table_6 <- select(model_results, -SE, -df)
print(table_6, n = Inf)

.current_dir <- file.path(project_dir, "Resultados_Figuras", "Data")
write.csv(table_6, .output_path(.current_dir, "Supplementary_Table_6.csv"), row.names = FALSE)
saveRDS(auc_eligible, .output_path(.current_dir, "Supplementary_Table_6_AUC.RDS"))

##### END OF SCRIPT #####
