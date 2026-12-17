###############################################################################
###############################################################################

# Program: Supplementary_S4E.R
# Author: Nuria Planell - Sergio Cámara Peña
# Date: 30/09/2025
# Version: FINAL
# Additional info: Run IP_Composition_Patient_Analysis.py first with the same --project-dir.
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
    cat("  --contrasts-csv FILE   Linear contrast CSV (env: CART_ATLAS_ED4E_CSV)\n")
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

.output_path <- function(directory, ...) {
    path <- file.path(directory, ...)
    dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
    path
}

## Load libraries

library(dplyr)
library(ggplot2)
library(readr)

## Read the adjusted contrasts

data_dir <- file.path(project_dir, "Resultados_Figuras", "Data")
contrast_path <- .get_path_arg(
  "--contrasts-csv",
  "CART_ATLAS_ED4E_CSV",
  ""
)
if (nzchar(contrast_path)) {
  candidates <- path.expand(contrast_path)
} else {
  candidates <- file.path(c(data_dir, file.path(project_dir, "Input")), "IP_Composition_Linear_Contrasts.csv")
}
available <- candidates[file_test("-f", candidates)]
if (!length(available)) {
  stop("Required input file does not exist. Checked: ", paste(candidates, collapse = ", "), call. = FALSE)
}
contrasts <- read_csv(available[[1]], show_col_types = FALSE)

## Prepare the contrasts for plotting

# List the cell types from bottom to top.
desired_order <- c(
  "Regulatory T cells",
  "CD8 memory",
  "CD8 effector memory",
  "CD4 central memory",
  "CD4 effector memory",
  "CD8 cytotoxic"
)
contrast_ids <- c(
  "CR - NR | F | >60" = "wo", "CR - NR | F | 40-60" = "wy",
  "CR - NR | M | >60" = "mo", "CR - NR | M | 40-60" = "my"
)
contrast_colors <- c(mo = "#1f77b4", my = "#7ec8d2", wo = "#e31a1c", wy = "#fbb4b9")
contrast_labels <- c(
  wo = "Women (>60 years old)", wy = "Women (40-60 years old)",
  mo = "Men (>60 years old)", my = "Men (40-60 years old)"
)

data_to_plot <- contrasts %>%
  filter(family == "ED4e", contrast %in% names(contrast_ids), cell_type %in% desired_order) %>%
  mutate(
    cell_type = factor(cell_type, levels = desired_order),
    Contrast = unname(contrast_ids[contrast]),
    Sex = factor(if_else(Contrast %in% c("wo", "wy"), "Women", "Men"), levels = c("Women", "Men")),
    position = as.integer(cell_type) + if_else(Contrast %in% c("wo", "mo"), 0.14, -0.14)
  )
stopifnot(
  nrow(data_to_plot) == length(desired_order) * length(contrast_ids),
  !anyDuplicated(data_to_plot[c("cell_type", "Contrast")]),
  all(is.finite(data_to_plot$estimate_pp)),
  all(data_to_plot$ci95_lower_pp <= data_to_plot$estimate_pp),
  all(data_to_plot$estimate_pp <= data_to_plot$ci95_upper_pp)
)

## Plot the adjusted response contrasts

# Plot both sexes on the same x scale.
x_limit <- ceiling(max(abs(c(data_to_plot$ci95_lower_pp, data_to_plot$ci95_upper_pp))) / 5) * 5
panel <- ggplot(data_to_plot, aes(x = estimate_pp, y = position, color = Contrast)) +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.6) +
  geom_errorbarh(aes(xmin = ci95_lower_pp, xmax = ci95_upper_pp), height = 0.11, linewidth = 0.8) +
  geom_point(size = 3) +
  facet_wrap(~Sex, nrow = 1) +
  scale_color_manual(values = contrast_colors, breaks = names(contrast_labels), labels = contrast_labels) +
  scale_y_continuous(breaks = seq_along(desired_order), labels = desired_order, minor_breaks = NULL) +
  coord_cartesian(xlim = c(-x_limit, x_limit), ylim = c(0.5, length(desired_order) + 0.5)) +
  theme_minimal() +
  xlab("Adjusted difference (CR - NR, percentage points)") +
  ylab("") +
  labs(color = NULL) +
  theme(
    axis.text.x = element_text(size = 13),
    axis.text.y = element_text(size = 14, hjust = 1),
    axis.title.x = element_text(size = 15),
    strip.text = element_text(size = 15),
    legend.position = "bottom",
    legend.text = element_text(size = 11),
    panel.spacing = grid::unit(1.2, "lines")
  ) +
  guides(color = guide_legend(nrow = 2, byrow = FALSE))

## Save Supplementary Fig. S4E

figures_dir <- file.path(project_dir, "Resultados_Figuras", "Suplementarias")
cairo_pdf(.output_path(figures_dir, "S4E_Patient_CR_vs_NR.pdf"), width = 10, height = 6)
print(panel)
invisible(dev.off())

##### END OF SCRIPT #####
