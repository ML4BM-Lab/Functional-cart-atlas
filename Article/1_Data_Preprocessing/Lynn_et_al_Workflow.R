###############################################################################
###############################################################################

# Program: Lynn_et_al_Workflow.R
# Author: Sergio Cámara Peña
# Date: 2023
# Version: FINAL
# Machine: Margaret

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
    if (!file.exists(path) && !dir.exists(path)) {
        stop(paste("Required input path does not exist:", path), call. = FALSE)
    }
    path
}
.output_path <- function(directory, ...) {
    path <- file.path(directory, ...)
    dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
    path
}

##### Load required libraries #####
library(DropletUtils)
library(tidyverse)
library(Seurat)
library(SeuratDisk)
library(DoubletFinder)
library(cowplot)
library(scales)
library(patchwork)

##### Set seed #####
set.seed(2504)


##### Load data from CellRanger #####
## CD19 vs GD2 experiment
.current_dir <- file.path(project_dir, "Resultados", "Lynn_et_al", "Count_Matrices", "Cell_Ranger", "CD19_vs_GD2_exp")
Patient_list_CD19_vs_GD2 <- paste0("Exp1_", gsub("run_", "", gsub("_Lynn_et_al", "", dir(path = .current_dir)[dir(path = .current_dir) %>% grep(pattern = "run_")])))
Patient_list_CD19_vs_GD2

Seurat_list_Lynn_CD19_vs_GD2 <- list()
for (contador in Patient_list_CD19_vs_GD2) {
    cell_ranger_dir_CD19_vs_GD2 <- file.path(.current_dir, paste0("run_", gsub("^Exp\\d+_", "", contador), "_Lynn_et_al"), "outs", "filtered_feature_bc_matrix")
    cell_ranger_data_CD19_vs_GD2 <- Read10X(data.dir = cell_ranger_dir_CD19_vs_GD2)
    Seurat_list_Lynn_CD19_vs_GD2[[contador]] <- CreateSeuratObject(counts = cell_ranger_data_CD19_vs_GD2, project = "Lynn_et_al", min.features = 200, min.cells = 3)
    Seurat_list_Lynn_CD19_vs_GD2[[contador]]$Product <- paste0("Exp1_", contador)
    Seurat_list_Lynn_CD19_vs_GD2[[contador]] <- RenameCells(Seurat_list_Lynn_CD19_vs_GD2[[contador]], new.names = gsub("-1", "", colnames(Seurat_list_Lynn_CD19_vs_GD2[[contador]])))
    print(Seurat_list_Lynn_CD19_vs_GD2[[contador]])
    print(paste0(contador, " DONE"))
}

rm(contador, cell_ranger_dir_CD19_vs_GD2, cell_ranger_data_CD19_vs_GD2, Patient_list_CD19_vs_GD2)

## Control vs JUN experiment - Note: There are CAR- in JUN vs Control experiment
.current_dir <- file.path(project_dir, "Resultados", "Lynn_et_al", "Count_Matrices", "Cell_Ranger", "Control_vs_JUN")
Patient_list_Control_vs_JUN <- paste0("Exp2_", gsub("run_", "", gsub("_Lynn_et_al", "", dir(path = .current_dir)[dir(path = .current_dir) %>% grep(pattern = "run_")])))
Patient_list_Control_vs_JUN

Seurat_list_Lynn_Control_vs_JUN <- list()
for (contador in Patient_list_Control_vs_JUN) {
    cell_ranger_dir_Control_vs_JUN <- file.path(.current_dir, paste0("run_", gsub("^Exp\\d+_", "", contador), "_Lynn_et_al"), "outs", "filtered_feature_bc_matrix")
    cell_ranger_data_Control_vs_JUN <- Read10X(data.dir = cell_ranger_dir_Control_vs_JUN)
    Seurat_list_Lynn_Control_vs_JUN[[contador]] <- CreateSeuratObject(counts = cell_ranger_data_Control_vs_JUN, project = "Lynn_et_al", min.features = 200, min.cells = 3)
    Seurat_list_Lynn_Control_vs_JUN[[contador]]$Product <- paste0("Exp2_", contador)
    Seurat_list_Lynn_Control_vs_JUN[[contador]] <- RenameCells(Seurat_list_Lynn_Control_vs_JUN[[contador]], new.names = gsub("-1", "", colnames(Seurat_list_Lynn_Control_vs_JUN[[contador]])))
    print(Seurat_list_Lynn_Control_vs_JUN[[contador]])
    print(paste0(contador, " DONE"))
}

rm(contador, cell_ranger_dir_Control_vs_JUN, cell_ranger_data_Control_vs_JUN, Patient_list_Control_vs_JUN)

Seurat_list_Lynn <- c(Seurat_list_Lynn_CD19_vs_GD2, Seurat_list_Lynn_Control_vs_JUN)
Patient_list <- names(Seurat_list_Lynn)

rm(KSeurat_list_Lynn_CD19_vs_GD2, Seurat_list_Lynn_Control_vs_JUN)


##### Quality control #####

### Add more metadata: novelty score and mito ratio
for (contador in seq_along(Seurat_list_Lynn)) {
    Seurat_list_Lynn[[contador]]$log10GenesPerUMI <- log10(Seurat_list_Lynn[[contador]]$nFeature_RNA) / log10(Seurat_list_Lynn[[contador]]$nCount_RNA)

    Seurat_list_Lynn[[contador]]$mitoRatio <- (PercentageFeatureSet(object = Seurat_list_Lynn[[contador]], pattern = "^MT-")) / 100

    Seurat_list_Lynn[[contador]]$log10GenesPerUMI <- log10(Seurat_list_Lynn[[contador]]$nFeature_RNA) / log10(Seurat_list_Lynn[[contador]]$nCount_RNA)
}
rm(contador)

### Pre-filter
minCov <- 1000 # if a sample has a good coverage, then it doesn't set a lower thresold for nCount.
countLOW <- list()
countHIGH <- list()
featureLOW <- list()
featureHIGH <- list()

if (exists("Pre_filter")) {
    print("Prefiltering DONE")
} else {
    for (contador in seq_along(Seurat_list_Lynn)) {
        if (min(Seurat_list_Lynn[[contador]]$nCount_RNA) >= minCov) {
            countLOW[[contador]] <- min(Seurat_list_Lynn[[contador]]$nCount_RNA)
        } else {
            countLOW[[contador]] <- quantile(Seurat_list_Lynn[[contador]]$nCount_RNA, prob = 0.01)
        }
        countHIGH[[contador]] <- quantile(Seurat_list_Lynn[[contador]]$nCount_RNA, prob = 0.99)
        featureLOW[[contador]] <- quantile(Seurat_list_Lynn[[contador]]$nFeature_RNA, prob = 0.01)
        featureHIGH[[contador]] <- quantile(Seurat_list_Lynn[[contador]]$nFeature_RNA, prob = 0.99)

        ## subset
        Seurat_list_Lynn[[contador]] <- subset(Seurat_list_Lynn[[contador]], subset = (nFeature_RNA > featureLOW[[contador]]) &
            (nFeature_RNA < featureHIGH[[contador]]) & (nCount_RNA > countLOW[[contador]]) & (nCount_RNA < countHIGH[[contador]]) & (mitoRatio < 0.20))
    }
    Pre_filter <- "DONE"
}
rm(minCov)

### Group all Products in a single metadata table
merged_metadata_df <- list()
for (cont in seq_along(Seurat_list_Lynn)) {
    merged_metadata_df[[cont]] <- Seurat_list_Lynn[[cont]]@meta.data
}
rm(cont)
merged_metadata_df <- bind_rows(merged_metadata_df)

### Exploratory analysis
# Values
# Order: Exp1_CD19, Exp1_GD2, Exp2_Control, Exp2_JUN

Min_feat <- c(1600, 1800, 900, 900)
Min_counts <- c(5000, 5000, 2000, 1750)
Max_counts <- c(26000, 32000, 18000, 24000)
Max_mito_ratio <- c(0.09, 0.09, 0.09, 0.09)

colores <- hue_pal()(length(Seurat_list_Lynn))

# Visualize the number of cell counts per sample
pdf(.output_path(project_dir, "Resultados", "Lynn_et_al", "Plots", "Exploratory_analysis", "Pre_QC_Ncells.pdf"))
merged_metadata_df %>%
    ggplot(aes(x = Product, fill = Product)) +
    geom_bar() +
    geom_text(stat = "count", aes(label = after_stat(count)), vjust = -0.5, size = 4) +
    theme_classic() +
    theme(
        axis.title.x = element_blank(),
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank()
    ) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
    ggtitle("Number of Cells pre-QC")
dev.off()

# Transformation into single cell experiment + Knee plots representation
counter <- 0
sce_Seurat_list_Lynn <- list()
metadata_bcrank <- list()
pdf(.output_path(project_dir, "Resultados", "Lynn_et_al", "Plots", "Exploratory_analysis", "Pre_QC_Knee_plots.pdf"))
for (i in Patient_list) {
    counter <- counter + 1
    sce_Seurat_list_Lynn[[i]] <- as.SingleCellExperiment(Seurat_list_Lynn[[i]])
    bcrank <- DropletUtils::barcodeRanks(counts(sce_Seurat_list_Lynn[[i]]))

    uniq <- !duplicated(bcrank$rank) # Only showing unique points for plotting speed.

    plot(bcrank$rank[uniq], bcrank$total[uniq], log = "xy", xlab = "Rank", ylab = "Total UMI count", main = paste0(i), cex.lab = 1.2)
    abline(h = metadata(bcrank)$inflection, col = "darkgreen", lty = 2)
    abline(h = metadata(bcrank)$knee, col = "dodgerblue", lty = 2)
    abline(h = Max_counts[counter], col = "red", lty = 2)
    abline(h = Min_counts[counter], col = "darkorchid1", lty = 2)
    legend("bottomleft", legend = c("Inflection", "Knee", "Doublets_estim", "My_thresh"), col = c("darkgreen", "dodgerblue", "red", "darkorchid1"), lty = 2, cex = 1.2)

    metadata_bcrank[[i]] <- metadata(bcrank)
    print(i)
}
dev.off()
rm(i, bcrank, uniq, counter)


# Visualize the number UMIs/transcripts per cell
pdf(.output_path(project_dir, "Resultados", "Lynn_et_al", "Plots", "Exploratory_analysis", "Pre_QC_UMIs_per_cell.pdf"))
merged_metadata_df %>%
    ggplot(aes(color = Product, x = nCount_RNA, fill = Product)) +
    geom_density(alpha = 0.2) +
    scale_x_log10() +
    theme_classic() +
    ylab("Cell density") +

    # Adjust thresholds per dataset
    geom_vline(xintercept = Min_counts[1], col = colores[1], alpha = 0.6, linetype = "dotted") +
    geom_vline(xintercept = Max_counts[1], col = colores[1], alpha = 0.6, linetype = "dotted") +
    geom_vline(xintercept = Min_counts[2], col = colores[2], alpha = 0.6, linetype = "dotted") +
    geom_vline(xintercept = Max_counts[2], col = colores[2], alpha = 0.6, linetype = "dotted") +
    geom_vline(xintercept = Min_counts[3], col = colores[3], alpha = 0.6, linetype = "dotted") +
    geom_vline(xintercept = Max_counts[3], col = colores[3], alpha = 0.6, linetype = "dotted") +
    geom_vline(xintercept = Min_counts[4], col = colores[4], alpha = 0.6, linetype = "dotted") +
    geom_vline(xintercept = Max_counts[4], col = colores[4], alpha = 0.6, linetype = "dotted") +
    ggtitle("Number UMIs/transcripts per cell")
dev.off()

# Visualize the distribution of genes detected per cell
pdf(.output_path(project_dir, "Resultados", "Lynn_et_al", "Plots", "Exploratory_analysis", "Pre_QC_Genes_per_cell.pdf"))
merged_metadata_df %>%
    ggplot(aes(color = Product, x = nFeature_RNA, fill = Product)) +
    geom_density(alpha = 0.2) +
    theme_classic() +
    scale_x_log10() +

    # Adjust thresholds per dataset
    geom_vline(xintercept = Min_feat[1], col = colores[1], alpha = 0.6, linetype = "dotted") +
    geom_vline(xintercept = Min_feat[2], col = colores[2], alpha = 0.6, linetype = "dotted") +
    geom_vline(xintercept = Min_feat[3], col = colores[3], alpha = 0.6, linetype = "dotted") +
    geom_vline(xintercept = Min_feat[4], col = colores[4], alpha = 0.6, linetype = "dotted") +
    ggtitle("Genes per cell")
dev.off()

# Visualize the distribution of mitochondrial gene expression detected per cell
pdf(.output_path(project_dir, "Resultados", "Lynn_et_al", "Plots", "Exploratory_analysis", "Pre_QC_Mito_ratio_per_cell.pdf"))
merged_metadata_df %>%
    ggplot(aes(color = Product, x = mitoRatio, fill = Product)) +
    geom_density(alpha = 0.2) +
    scale_x_log10() +
    theme_classic() +

    # Adjust thresholds per dataset
    geom_vline(xintercept = Max_mito_ratio[1], col = colores[1], alpha = 0.6, linetype = "dotted") +
    geom_vline(xintercept = Max_mito_ratio[2], col = colores[2], alpha = 0.6, linetype = "dotted") +
    geom_vline(xintercept = Max_mito_ratio[3], col = colores[3], alpha = 0.6, linetype = "dotted") +
    geom_vline(xintercept = Max_mito_ratio[4], col = colores[4], alpha = 0.6, linetype = "dotted") +
    ggtitle("Mitochondrial ratio per cell")
dev.off()

# Visualize the distribution of complexity per cell
pdf(.output_path(project_dir, "Resultados", "Lynn_et_al", "Plots", "Exploratory_analysis", "Pre_QC_Complexity_per_cell.pdf"))
merged_metadata_df %>%
    ggplot(aes(color = Product, x = log10GenesPerUMI, fill = Product)) +
    geom_density(alpha = 0.2) +
    theme_classic() +
    ggtitle("Complexity per cell")
dev.off()

# Violin plots
p_Vln <- list()
for (cont in seq_along(Seurat_list_Lynn)) {
    p_Vln[[cont]] <- VlnPlot(Seurat_list_Lynn[[cont]], features = c("nCount_RNA", "nFeature_RNA", "mitoRatio"), col = colores[cont], group.by = "Product", pt.size = 0)
}
pdf(.output_path(project_dir, "Resultados", "Lynn_et_al", "Plots", "Exploratory_analysis", "Pre_QC_Vln_plots.pdf"))
p_Vln
dev.off()

rm(cont, p_Vln)

# nGenes vs nUMI graph (Visualize the correlation between genes detected and number of UMIs and determine whether strong presence of cells with low numbers of genes/UMIs)
p1 <- list()
for (i in seq_along(Seurat_list_Lynn)) {
    p1[[i]] <- ggplot(data = Seurat_list_Lynn[[i]]@meta.data, aes(x = nCount_RNA, y = nFeature_RNA, color = mitoRatio)) +
        geom_point(size = 0.7) +
        scale_color_gradientn(colors = c("black", "blue", "green2", "red", "yellow")) +
        stat_smooth(method = lm) +
        scale_x_log10() +
        scale_y_log10() +
        theme_classic() +
        ggtitle(paste0(Patient_list[i])) +
        geom_vline(xintercept = Min_counts[i], col = "black") +
        geom_vline(xintercept = Max_counts[i], col = "black") +
        geom_hline(yintercept = Min_feat[i], col = "black")
}
pdf(.output_path(project_dir, "Resultados", "Lynn_et_al", "Plots", "Exploratory_analysis", "Pre_QC_nGenes_vs_nUMI.pdf"))
p1
dev.off()

rm(i, p1)

# mitoRatio vs nUMI graph
p1 <- list()
for (i in seq_along(Seurat_list_Lynn)) {
    p1[[i]] <- ggplot(data = Seurat_list_Lynn[[i]]@meta.data, aes(x = nCount_RNA, y = mitoRatio)) +
        geom_point(size = 0.7) +
        theme_classic() +
        ggtitle(paste0(Patient_list[i]))
}
pdf(.output_path(project_dir, "Resultados", "Lynn_et_al", "Plots", "Exploratory_analysis", "Pre_QC_mitoRatio_vs_nUMI.pdf"))
p1
dev.off()

rm(i, p1)

### Subset samples by determined quality control thresholds
for (i in seq_along(Seurat_list_Lynn)) {
    Seurat_list_Lynn[[i]] <- subset(Seurat_list_Lynn[[i]],
        subset = (nFeature_RNA > Min_feat[i]) &
            (nCount_RNA > Min_counts[i]) &
            (nCount_RNA < Max_counts[i]) &
            (mitoRatio < Max_mito_ratio[i])
    )
}
rm(i)

### Calculate Doublets
# https://github.com/chris-mcginnis-ucsf/DoubletFinder
# https://nbisweden.github.io/workshop-scRNAseq/labs/compiled/seurat/seurat_01_qc.html#Predict_doublets

Seurat_doublets_finder <- Seurat_list_Lynn

sweep_res_list_Lynn <- list()
sweep_stats_list_Lynn <- list()
bcmvn_list_Lynn <- list()
pK <- list()
BCmetric <- list()
pK_choose <- list()
nExp <- list()
per_doubl <- c(0.008, 0.008, 0.056, 0.09) # Calculated looking at 10X table

# pK Identification (no ground-truth)
for (i in seq_along(Seurat_doublets_finder)) {
    Seurat_doublets_finder[[i]] <- NormalizeData(Seurat_doublets_finder[[i]])
    Seurat_doublets_finder[[i]] <- FindVariableFeatures(Seurat_doublets_finder[[i]], selection.method = "vst", nfeatures = 2000)
    Seurat_doublets_finder[[i]] <- ScaleData(Seurat_doublets_finder[[i]])
    Seurat_doublets_finder[[i]] <- RunPCA(Seurat_doublets_finder[[i]], npcs = 20)
    Seurat_doublets_finder[[i]] <- RunUMAP(Seurat_doublets_finder[[i]], dims = 1:10)
    nExp[[i]] <- round(ncol(Seurat_doublets_finder[[i]]) * per_doubl[i])

    sweep_res_list_Lynn[[i]] <- paramSweep_v3(Seurat_doublets_finder[[i]], PCs = 1:10, sct = FALSE, num.cores = 12)
    sweep_stats_list_Lynn[[i]] <- summarizeSweep(sweep_res_list_Lynn[[i]], GT = FALSE)
    bcmvn_list_Lynn[[i]] <- find.pK(sweep_stats_list_Lynn[[i]])
    dev.off()

    pK[[i]] <- as.numeric(as.character(bcmvn_list_Lynn[[i]]$pK))
    BCmetric[[i]] <- bcmvn_list_Lynn[[i]]$BCmetric
    pK_choose[[i]] <- as.numeric(pK[[i]][which(BCmetric[[i]] %in% max(BCmetric[[i]]))])
    print(pK_choose[[i]])
}

rm(i)

# Plot data
h1 <- list()
for (i in seq_along(Seurat_doublets_finder)) {
    df <- data.frame(x = pK[[i]], y = BCmetric[[i]])
    h1[[i]] <- ggplot(df, aes(x = x, y = y)) +
        geom_point(shape = 16, size = 3, color = "blue") +
        geom_line(color = "blue", lty = 1) +
        geom_vline(xintercept = pK_choose[[i]], color = "red", linetype = 2, size = 1) +
        geom_text(aes_(x = pK_choose[[i]], y = max(BCmetric[[i]]), label = as.character(pK_choose[[i]])),
            hjust = 1.2, vjust = -0.2, color = "red", size = 6
        ) +

        # Set theme and labels
        theme_minimal() +
        labs(title = "The BCmvn distributions", x = "pK", y = "BCmetric") +

        # Adjust axis limits and text size
        scale_x_continuous(limits = c(min(as.numeric(pK[[i]])), max(as.numeric(pK[[i]])))) +
        theme(
            axis.text = element_text(size = 12),
            axis.title = element_text(size = 14),
            plot.title = element_text(size = 16, face = "bold")
        )
}

pdf(.output_path(project_dir, "Resultados", "Lynn_et_al", "Plots", "Exploratory_analysis", "Doublet_Finder_pK_calculation.pdf"))
h1
dev.off()
rm(i, h1)

# Doublets prediction
h2 <- list()
DF_name <- list()
for (i in seq_along(Seurat_doublets_finder)) {
    Seurat_doublets_finder[[i]] <- doubletFinder_v3(Seurat_doublets_finder[[i]], pN = 0.25, pK = pK_choose[[i]], nExp = nExp[[i]], PCs = 1:10)
    # name of the DF prediction can change, so extract the correct column name.
    DF_name[[i]] <- colnames(Seurat_doublets_finder[[i]]@meta.data)[grepl("DF.classification", colnames(Seurat_doublets_finder[[i]]@meta.data))]
    h2[[i]] <- cowplot::plot_grid(
        nrow = 2, DimPlot(Seurat_doublets_finder[[i]], group.by = DF_name[[i]]) + NoAxes() + ggtitle(paste0(Patient_list[i])),
        VlnPlot(Seurat_doublets_finder[[i]], features = "nFeature_RNA", group.by = DF_name[[i]], pt.size = 0.1)
    )
}

pdf(.output_path(project_dir, "Resultados", "Lynn_et_al", "Plots", "Exploratory_analysis", "Doublet_Finder_Classification.pdf"))
h2
dev.off()
rm(i, h2)

# Remove all predicted doublets from our data.
for (i in seq_along(Seurat_doublets_finder)) {
    print(Seurat_doublets_finder[[i]])

    Sys.sleep(2)

    Singlets <- rownames(Seurat_doublets_finder[[i]]@meta.data)[Seurat_doublets_finder[[i]]@meta.data[, DF_name[[i]]] == "Singlet"]
    print(length(Singlets))

    Sys.sleep(2)

    Seurat_list_Lynn[[i]] <- subset(Seurat_list_Lynn[[i]], cells = Singlets)
    print(Seurat_list_Lynn[[i]])

    Sys.sleep(2)

    print(paste0(Patient_list[i], " DONE"))
    cat(paste0("----------------------------------------------------------------------------\n"))
}

### Re-doing of exploratory analysis graphs after QC
# Group again all Products in a single metadata table
merged_metadata_df <- list()
for (cont in seq_along(Seurat_list_Lynn)) {
    merged_metadata_df[[cont]] <- Seurat_list_Lynn[[cont]]@meta.data
}
rm(cont)
merged_metadata_df <- bind_rows(merged_metadata_df)

# Visualize the number of cell counts per sample
pdf(.output_path(project_dir, "Resultados", "Lynn_et_al", "Plots", "Exploratory_analysis", "Post_QC_Ncells.pdf"))
    merged_metadata_df %>%
    ggplot(aes(x = Product, fill = Product)) +
    geom_bar() +
    geom_text(stat = "count", aes(label = after_stat(count)), vjust = -0.5, size = 4) +
    theme_classic() +
    theme(
        axis.title.x = element_blank(),
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank()
    ) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
    ggtitle("Number of Cells post-QC")
dev.off()

# Visualize the number UMIs/transcripts per cell
pdf(.output_path(project_dir, "Resultados", "Lynn_et_al", "Plots", "Exploratory_analysis", "Post_QC_UMIs_per_cell.pdf"))
merged_metadata_df %>%
    ggplot(aes(color = Product, x = nCount_RNA, fill = Product)) +
    geom_density(alpha = 0.2) +
    scale_x_log10() +
    theme_classic() +
    ylab("Cell density") +
    ggtitle("Number UMIs/transcripts per cell post-QC")
dev.off()

# Visualize the distribution of genes detected per cell
pdf(.output_path(project_dir, "Resultados", "Lynn_et_al", "Plots", "Exploratory_analysis", "Post_QC_Genes_per_cell.pdf"))
merged_metadata_df %>%
    ggplot(aes(color = Product, x = nFeature_RNA, fill = Product)) +
    geom_density(alpha = 0.2) +
    theme_classic() +
    scale_x_log10() +
    ggtitle("Genes per cell post-QC")
dev.off()

# Visualize the distribution of mitochondrial gene expression detected per cell
pdf(.output_path(project_dir, "Resultados", "Lynn_et_al", "Plots", "Exploratory_analysis", "Post_QC_Mito_ratio_per_cell.pdf"))
merged_metadata_df %>%
    ggplot(aes(color = Product, x = mitoRatio, fill = Product)) +
    geom_density(alpha = 0.2) +
    scale_x_log10() +
    theme_classic() +
    ggtitle("Mitochondrial ratio per cell post-QC")
dev.off()

# Violin plots
p_Vln <- list()
for (cont in seq_along(Seurat_list_Lynn)) {
    p_Vln[[cont]] <- VlnPlot(Seurat_list_Lynn[[cont]], features = c("nCount_RNA", "nFeature_RNA", "mitoRatio"), col = colores[cont], group.by = "Product", pt.size = 0)
}
pdf(.output_path(project_dir, "Resultados", "Lynn_et_al", "Plots", "Exploratory_analysis", "Post_QC_Vln_plots.pdf"))
p_Vln
dev.off()

rm(cont, p_Vln)

# nGenes vs nUMI graph (Visualize the correlation between genes detected and number of UMIs and determine whether strong presence of cells with low numbers of genes/UMIs)
p1 <- list()
for (i in seq_along(Seurat_list_Lynn)) {
    p1[[i]] <- ggplot(data = Seurat_list_Lynn[[i]]@meta.data, aes(x = nCount_RNA, y = nFeature_RNA, color = mitoRatio, grou)) +
        geom_point(size = 0.7) +
        scale_color_gradientn(colors = c("black", "blue", "green2", "red", "yellow")) +
        stat_smooth(method = lm) +
        scale_x_log10() +
        scale_y_log10() +
        theme_classic() +
        ggtitle(paste0(Patient_list[i]))
}
pdf(.output_path(project_dir, "Resultados", "Lynn_et_al", "Plots", "Exploratory_analysis", "Post_QC_nGenes_vs_nUMI.pdf"))
p1
dev.off()

rm(i, p1)

.current_dir <- file.path(project_dir, "Resultados", "Lynn_et_al", "RDS")
saveRDS(Seurat_list_Lynn, file = .output_path(.current_dir, "PostQC_CellRanger_Lynn_RDS.rds"))


##### Normalization #####

# rm(list = ls())
.current_dir <- file.path(project_dir, "Resultados", "Lynn_et_al", "RDS")
Seurat_list_Lynn <- readRDS(.input_path(.current_dir, "PostQC_CellRanger_Lynn_RDS.rds"))
cycle_path <- file.path(project_dir, "Codigo", "Gene_Markers_Info", "cycle.rda")
if (!file.exists(cycle_path)) {
    cycle_path <- .input_path(project_dir, "Input", "cycle.rda")
}

load(cycle_path)

for (i in seq_along(Seurat_list_Lynn)) {
    Seurat_list_Lynn[[i]] <- NormalizeData(Seurat_list_Lynn[[i]])

    # Score cells for cell cycle
    Seurat_list_Lynn[[i]] <- CellCycleScoring(Seurat_list_Lynn[[i]],
        g2m.features = g2m_genes,
        s.features = s_genes)

    Seurat_list_Lynn[[i]] <- FindVariableFeatures(Seurat_list_Lynn[[i]],
        selection.method = "vst",
        nfeatures = 2000)

    Seurat_list_Lynn[[i]] <- ScaleData(Seurat_list_Lynn[[i]])

}
rm(i)

saveRDS(Seurat_list_Lynn, file = .output_path(.current_dir, "Normalized_CellRanger_Lynn_RDS.rds"))


##### Merge ---- Worst case scenario #####
.current_dir <- file.path(project_dir, "Resultados", "Lynn_et_al", "RDS")
Seurat_list_Lynn <- readRDS(.input_path(.current_dir, "Normalized_CellRanger_Lynn_RDS.rds"))

Seurat_list_Lynn_2 <- merge(x = Seurat_list_Lynn[[1]], y = c(Seurat_list_Lynn[[2]], Seurat_list_Lynn[[3]], Seurat_list_Lynn[[4]]))

Seurat_list_Lynn <- Seurat_list_Lynn_2
rm(Seurat_list_Lynn_2)

Seurat_list_Lynn <- FindVariableFeatures(Seurat_list_Lynn,
    selection.method = "vst",
    nfeatures = 2000
)

Seurat_list_Lynn <- ScaleData(Seurat_list_Lynn)

# Run PCA
Seurat_list_Lynn <- RunPCA(object = Seurat_list_Lynn, reduction.name = "pca_wo_integ")

# ElbowPlot(Seurat_list_Lynn, ndims = 50, reduction = "pca_wo_integ")
# dev.off()

# Run UMAP
Seurat_list_Lynn <- RunUMAP(Seurat_list_Lynn,
    dims = 1:25,
    reduction = "pca_wo_integ",
    reduction.name = "umap_wo_integ"
)

# Plot UMAP
pdf(.output_path(project_dir, "Resultados", "Lynn_et_al", "Plots", "Worst_case_scenario", "WO_integ_Seurat.pdf"))
DimPlot(Seurat_list_Lynn,
    group.by = "Product",
    reduction = "umap_wo_integ"
)
dev.off()

# Quality control metrics
p <- FeaturePlot(Seurat_list_Lynn,
    reduction = "umap_wo_integ",
    features = c("nCount_RNA", "nFeature_RNA", "log10GenesPerUMI", "mitoRatio"),
    order = TRUE
)

pdf(.output_path(project_dir, "Resultados", "Lynn_et_al", "Plots", "Worst_case_scenario", "QC_metrics_WO_integ_Seurat.pdf"))
p + plot_annotation(title = paste0(Seurat_list_Lynn@meta.data$orig.ident %>% unique()), theme = theme(plot.title = element_text(size = 16)))
dev.off()

rm(p)

##### END OF SCRIPT #####