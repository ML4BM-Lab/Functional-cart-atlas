###############################################################################
###############################################################################

# Program: 2G.R
# Author: Sergio Cámara Peña
# Date: 23/09/2025
# Version: FINAL
# Additional info: Run Supplementary_Table_07.R first to generate Figure_2G_Percentages.csv.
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
library(tidyverse)

##### Read the patient percentages used for Supplementary Table 7 #####
.current_dir <- file.path(project_dir, "Resultados_Figuras", "Data")
patient_counts <- read.csv(.input_path(.current_dir, "Figure_2G_Percentages.csv"))
cd8 <- patient_counts %>%
  filter(Cell_Type == "CD8 cytotoxic", Cells > 0L) %>%
  group_by(Study) %>%
  filter(n_distinct(Response) == 2L) %>%
  ungroup() %>%
  mutate(Response = factor(Response, levels = c("CR", "NR")))

##### Plot one point per patient and the group means #####
group_summary <- cd8 %>%
  group_by(Response) %>%
  summarise(Patients = n(), Mean = mean(IL10_Positive_Percent), .groups = "drop")
response_labels <- setNames(
  sprintf("%s (n = %d)", group_summary$Response, group_summary$Patients),
  group_summary$Response
)

panel <- ggplot(cd8, aes(Response, IL10_Positive_Percent)) +
  geom_point(aes(colour = Response), size = 1.65,
             position = position_jitter(width = 0.16, height = 0, seed = 2504)) +
  geom_point(data = group_summary, aes(Response, Mean),
             inherit.aes = FALSE, shape = 23, size = 3, stroke = 0.7, fill = "white") +
  scale_colour_manual(values = c(CR = "#006400", NR = "#fc8d62"), guide = "none") +
  scale_x_discrete(labels = response_labels) +
  labs(x = NULL, y = "IL-10+ CD8 cytotoxic cells (%)") +
  theme_classic(base_size = 11) +
  theme(legend.position = "none")

.current_dir <- file.path(project_dir, "Figuras", "Figura_2")
cairo_pdf(.output_path(.current_dir, "Figura_2G.pdf"), width = 3.5, height = 3.3)
print(panel)
dev.off()

##### END OF SCRIPT #####
