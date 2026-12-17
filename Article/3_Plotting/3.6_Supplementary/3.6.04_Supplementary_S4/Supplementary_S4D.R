###############################################################################
###############################################################################

# Program: Supplementary_S4D.R
# Author: Sergio Cámara Peña
# Date: 04/06/2025
# Version: FINAL
# Additional info: Run Supplementary_Table_06.R first to generate the model results and eligible AUC scores.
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
library(ggplot2)
library(see)

##### Read the AUC scores and statistics used for Supplementary Table 6 #####
.current_dir <- file.path(project_dir, "Resultados_Figuras", "Data")
auc_eligible <- readRDS(.input_path(.current_dir, "Supplementary_Table_6_AUC.RDS"))
table_6 <- read.csv(.input_path(.current_dir, "Supplementary_Table_6.csv"), check.names = FALSE)

# Keep the cell types included in the figure.
cell_types <- c("CD4 central memory", "CD4 effector memory", "CD8 cytotoxic", "CD8 effector memory", "Proliferative T cells", "Regulatory T cells")
auc_combined <- subset(auc_eligible, Cell_Type %in% cell_types)
auc_combined$Cell_Type <- factor(auc_combined$Cell_Type, levels = cell_types)
auc_combined$Group <- auc_combined$Response
significant_cd8 <- subset(table_6, Cell_Type == "CD8 cytotoxic" & `P value` < 0.05)

# Save plot as PDF
.current_dir <- file.path(project_dir, "Figuras", "Suplementarias")
cairo_pdf(.output_path(.current_dir, "S4D.pdf"), width = 12, height = 10)

panel <- ggplot(auc_combined, aes(x = Cell_Type, y = AUC, fill = Group)) +
  geom_violinhalf(
    data = subset(auc_combined, Group == "NR"),
    alpha = 0.6, color = NA
  ) +
  geom_violinhalf(
    data = subset(auc_combined, Group == "CR"),
    alpha = 0.6, color = NA, flip = TRUE
  ) +
  stat_summary(
    fun.data = "mean_sdl", fun.args = list(mult = 1),
    geom = "pointrange", position = position_dodge(width = 0.6),
    color = "black"
  ) +
  scale_fill_manual(
    values = c("CR" = "#006400", "NR" = "#fc8d62")
  ) +
  geom_text(data = significant_cd8, aes(x = Cell_Type), y = 0.255,
            label = "*P < 0.05", inherit.aes = FALSE) +
  coord_cartesian(ylim = c(0, 0.27)) +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 14),
    axis.text.y = element_text(size = 14),
    axis.title.x = element_text(size = 16),
    axis.title.y = element_text(size = 16),
    plot.title = element_text(size = 18, face = "bold"),
    strip.text.x = element_text(size = 14),
    panel.grid = element_blank(),
    legend.position = "right"
  ) +
  labs(x = "Cell Type", y = "AUC", title = "", fill = "Response")

print(panel)
dev.off()

################################
######## END OF SCRIPT #########
################################