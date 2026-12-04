###############################################################################
###############################################################################

# Program: 2.4_Subclustering_V4_CD8.py
# Author: Sergio Cámara Peña
# Date: 16/02/2024
# Version: FINAL
# Machine: Margaret

###############################################################################
###############################################################################

# %% Command-line and environment path configuration

import argparse
import os
import sys
from pathlib import Path

_SCRIPT_DIR = Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()
_ARTICLE_DIR = next(
    (candidate for candidate in (_SCRIPT_DIR, *_SCRIPT_DIR.parents) if candidate.name == "Article"),
    _SCRIPT_DIR / "Article" if (_SCRIPT_DIR / "Article").is_dir() else _SCRIPT_DIR,
)
_path_parser = argparse.ArgumentParser()
_path_parser.add_argument(
    "--project-dir",
    default=os.environ.get("CART_ATLAS_PROJECT_DIR", str(_ARTICLE_DIR)),
    help="Root containing the repository-relative data, results, figure, model, and metadata subdirectories.",
)
_path_args, _unknown_path_args = _path_parser.parse_known_args()
project_dir = Path(_path_args.project_dir).expanduser().resolve()
if not project_dir.is_dir():
    raise FileNotFoundError(
        f"Project directory does not exist: {project_dir}. "
        "Set --project-dir or CART_ATLAS_PROJECT_DIR."
    )

_generated_input_paths = {
    project_dir / "Resultados" / "Joined_datasets" / "Integration" / "Subclustering_V4" / "adata_CD8.h5ad",
}

def _require_path(path):
    if not path.exists():
        raise FileNotFoundError(f"Required input path does not exist: {path}")
    return path


def _input_path(directory, filename):
    path = directory / filename
    if path.exists():
        return path
    if path in _generated_input_paths:
        input_path = project_dir / "Input" / path.name
        if input_path.exists():
            return input_path
        raise FileNotFoundError(
            "Required generated input file does not exist. Checked: "
            + ", ".join(str(candidate) for candidate in (path, input_path))
        )
    raise FileNotFoundError(f"Required input path does not exist: {path}")


def _output_path(directory, filename):
    directory.mkdir(parents=True, exist_ok=True)
    return directory / filename

functions_dir = _require_path(_ARTICLE_DIR / "2_Integration_and_Annotation" / "Functions")
sys.path.insert(0, str(functions_dir))

# %% Load all the needed libraries
import scanpy as sc
import os
import random
from scanpy_cluster_proportions import get_cluster_proportions, plot_cluster_proportions
import seaborn as sns
import pandas as pd
import gseapy

# %% Switches
Save_h5ad = True

# %% Set a random seed
random.seed(2504)

# %% Load data
if Save_h5ad:
    _current_dir = Path(project_dir / 'Resultados' / 'Joined_datasets' / 'Integration' / 'Subclustering_V4')
    adata_CD8 = sc.read_h5ad(_input_path(_current_dir, "adata_CD8.h5ad"))

# %% Calculate neighbours and leiden resolutions
if Save_h5ad:
    sc.pp.neighbors(adata_CD8, use_rep="X_scVI")
    sc.tl.leiden(adata_CD8, key_added="leiden_Sub_Res_0.3", resolution=0.3)
    sc.tl.leiden(adata_CD8, key_added="leiden_Sub_Res_0.4", resolution=0.4)
    sc.tl.leiden(adata_CD8, key_added="leiden_Sub_Res_0.5", resolution=0.5)
    sc.tl.leiden(adata_CD8, key_added="leiden_Sub_Res_0.6", resolution=0.6)
    sc.tl.leiden(adata_CD8, key_added="leiden_Sub_Res_0.7", resolution=0.7)

# %% Save/Load adata object to state 1 h5ad
########################################################################
#
# State 1 Load/Save
# 
######################################################################## 
if Save_h5ad:
    _current_dir = Path(project_dir / 'Resultados' / 'Joined_datasets' / 'Integration' / 'Subclustering_V4')
    adata_CD8.write(_output_path(_current_dir, "adata_CD8_state1.h5ad"))
    print("Correctly saved")
else:
    _current_dir = Path(project_dir / 'Resultados' / 'Joined_datasets' / 'Integration' / 'Subclustering_V4')
    adata_CD8 = sc.read_h5ad(_input_path(_current_dir, "adata_CD8_state1.h5ad"))
    print("Correctly loaded")

# %% Check which resolution to choose for subclustering using Clustree
if False:
    import invoke
    _current_dir = Path(project_dir / 'Codigo' / 'Codigo_datasets_atlas' / 'Datasets_Integration' / 'Tests_labs')
    if not _current_dir.is_dir():
        raise FileNotFoundError(f"Required input directory does not exist: {_current_dir}")
    sys.path.insert(0, str(_current_dir))
    CLUSTREE_SCRIPT = _input_path(_current_dir, "Leiden_resol_lab_clustree_function.R")
    ADATA_PATH = _require_path(project_dir / 'Resultados' / 'Joined_datasets' / 'Integration' / 'Subclustering_V4' / 'adata_CD8_state1.h5ad')
    CLUSTREE_OUT = project_dir / 'Resultados' / 'Joined_datasets' / 'Integration' / 'Subclustering_V4' / 'Clustree_res' / 'clustree_CD8.png'
    Carrera = invoke.run(f"Rscript {CLUSTREE_SCRIPT} {ADATA_PATH} {CLUSTREE_OUT}")

# Downstream CD8 plots use Leiden resolution 0.5, selected using the clustree graph.

# %% Clustering Plots --- CD8 subclustering UMAP
_current_dir = Path(project_dir / 'Resultados' / 'Joined_datasets' / 'Integration' / 'Plots' / 'V4' / 'Subclustering' / 'CD8')
_current_dir.mkdir(parents=True, exist_ok=True)
sc.settings.figdir = _current_dir
sc.pl.umap(adata_CD8, color="leiden_Sub_Res_0.5", frameon=False, save = "0_CD8_subclustering.png")
sc.pl.umap(adata_CD8, color="leiden_Sub_Res_0.5", frameon=False, save = "0_CD8_subclustering.pdf")

# %% Clustering Plots --- Dataset contribution to cluster & cluster composition by dataset
cluster_props = get_cluster_proportions(adata_CD8, cluster_key="leiden_Sub_Res_0.5", sample_key="orig_ident")
f1 = plot_cluster_proportions(cluster_props, xlabel_rotation=90, cluster_palette=sns.color_palette("hls", adata_CD8.obs["leiden_Sub_Res_0.5"].nunique()))
f1.savefig(_output_path(_current_dir, "QC_Datasets_to_Cluster_distrib.pdf"))
f1.savefig(_output_path(_current_dir, "QC_Datasets_to_Cluster_distrib.png"))

cluster_props_2 = get_cluster_proportions(adata_CD8, cluster_key="orig_ident", sample_key="leiden_Sub_Res_0.5")
f2 = plot_cluster_proportions(cluster_props_2, xlabel_rotation=90, cluster_palette=sns.color_palette("hls", adata_CD8.obs["orig_ident"].nunique()))
f2.savefig(_output_path(_current_dir, "QC_Clusters_to_Dataset_distrib.pdf"))
f2.savefig(_output_path(_current_dir, "QC_Clusters_to_Dataset_distrib.png"))

# %% Finding marker genes by subcluster
sc.pp.log1p(adata_CD8) # Calling this function before ranking genes avoids the need to use the raw data and fixes the dictionary issue
sc.tl.rank_genes_groups(adata_CD8, "leiden_Sub_Res_0.5", method="wilcoxon") # This function expects the data to be log-transformed

_current_dir = Path(project_dir / 'Resultados' / 'Joined_datasets' / 'Integration' / 'Plots' / 'V4' / 'Subclustering' / 'CD8')
_current_dir.mkdir(parents=True, exist_ok=True)
sc.settings.figdir = _current_dir
sc.pl.rank_genes_groups(adata_CD8, n_genes=25, sharey=False, save=".pdf")
sc.pl.rank_genes_groups(adata_CD8, n_genes=25, sharey=False, save=".png")

sc.pl.rank_genes_groups_stacked_violin(adata_CD8, n_genes=4, cmap='RdBu_r', groupby="leiden_Sub_Res_0.5", save="scvi.pdf")

# %% Marker genes by cluster --- Table
_current_dir = Path(project_dir / 'Resultados' / 'Joined_datasets' / 'Integration' / 'Subclustering_V4' / 'Data' / 'CD8')
result = adata_CD8.uns['rank_genes_groups']
groups = result['names'].dtype.names

Marker_genes_x_clus_df = pd.DataFrame(
    {group + '_' + key[:1]: result[key][group]
    for group in groups for key in ['names', 'pvals']})

Marker_genes_x_clus_df
Marker_genes_x_clus_df.to_csv(_output_path(_current_dir, "Marker_genes_per_cluster.csv"))

# %% Marker gene exploration
_current_dir = Path(project_dir / 'Resultados' / 'Joined_datasets' / 'Integration' / 'Plots' / 'V4' / 'Subclustering' / 'CD8')
_current_dir.mkdir(parents=True, exist_ok=True)
sc.settings.figdir = _current_dir

sc.pl.stacked_violin(adata_CD8, var_names=["CD3D", "CD4", "CD8A"], groupby='leiden_Sub_Res_0.5', title="Basic T cell markers", save="1_Basic_T_markers.pdf") # 1. Basic T cell markers
sc.pl.stacked_violin(adata_CD8, var_names=["FOXP3", "IL2RA", "IL17A"], groupby='leiden_Sub_Res_0.5', title="Other markers", save="2_Other_markers.pdf") # 2. Other markers
sc.pl.stacked_violin(adata_CD8, var_names=["NKG7", "GNLY", "IFNG", "PRF1", "GZMK", "GZMB"], groupby='leiden_Sub_Res_0.5', title="Cytotoxicity", save="3_Cytotoxicity.pdf") # 3. Cytotoxicity markers
sc.pl.stacked_violin(adata_CD8, var_names=["CD69", "CD27", "CD28", "HLA-DRA", "TNFRSF9"], groupby='leiden_Sub_Res_0.5', title="Activation", save="4_Activation.pdf") # 4. Activation markers
sc.pl.stacked_violin(adata_CD8, var_names=["TCF7", "CCR7", "SELL"], groupby='leiden_Sub_Res_0.5', title="Memory", save="5_Memory.pdf") # 5. Memory markers
sc.pl.stacked_violin(adata_CD8, var_names=["PTPRC"], groupby='leiden_Sub_Res_0.5', title="CD45", save="6_CD45.pdf") # 6. CD45

sc.pl.violin(adata_CD8, keys=["CD3D", "CD4", "CD8A"], groupby='leiden_Sub_Res_0.5', stripplot=False, save="1_Basic_T_markers.pdf") # 1. Basic T cell markers
sc.pl.violin(adata_CD8, keys=["FOXP3", "IL2RA", "IL17A"], groupby='leiden_Sub_Res_0.5', stripplot=False, save="2_Other_markers.pdf") # 2. Other markers
sc.pl.violin(adata_CD8, keys=["NKG7", "GNLY", "IFNG", "PRF1", "GZMK", "GZMB"], groupby='leiden_Sub_Res_0.5', stripplot=False, save="3_Cytotoxicity.pdf") # 3. Cytotoxicity markers
sc.pl.violin(adata_CD8, keys=["CD69", "CD27", "CD28", "HLA-DRA", "TNFRSF9"], groupby='leiden_Sub_Res_0.5', stripplot=False, save="4_Activation.pdf") # 4. Activation markers
sc.pl.violin(adata_CD8, keys=["TCF7", "CCR7", "SELL"], groupby='leiden_Sub_Res_0.5', stripplot=False, save="5_Memory.pdf") # 5. Memory markers
sc.pl.violin(adata_CD8, keys=["PTPRC"], groupby='leiden_Sub_Res_0.5', stripplot=False, save="6_CD45.pdf") # 6. CD45

sc.pl.umap(adata_CD8, color=["CD3D", "CD4", "CD8A"], frameon=False, ncols=2, vmin=0, vmax="p99", save="1_Basic_T_markers.png") # 1. Basic T cell markers
sc.pl.umap(adata_CD8, color=["FOXP3", "IL2RA", "IL17A"], frameon=False, ncols=2, vmin=0, vmax="p99", save="2_Other_markers.png") # 2. Other markers
sc.pl.umap(adata_CD8, color=["NKG7", "GNLY", "IFNG", "PRF1", "GZMK", "GZMB"], frameon=False, ncols=2, vmin=0, vmax="p99", save="3_Cytotoxicity.png") # 3. Cytotoxicity markers
sc.pl.umap(adata_CD8, color=["CD69", "CD27", "CD28", "HLA-DRA", "TNFRSF9"], frameon=False, ncols=2, vmin=0, vmax="p99", save="4_Activation.png") # 4. Activation markers
sc.pl.umap(adata_CD8, color=["TCF7", "CCR7", "SELL"], frameon=False, ncols=2, vmin=0, vmax="p99", save="5_Memory.png") # 5. Memory markers
sc.pl.umap(adata_CD8, color=["PTPRC"], frameon=False, ncols=2, vmin=0, vmax="p99", save="6_CD45.png") # 6. CD45

# Extra 
sc.pl.umap(adata_CD8, color=["NCAM1"], frameon=False, ncols=2, vmin=0, vmax="p99", save="7_NCAM1.png") # 7. NCAM1

# %% Gene Set Analysis -- Preprocessing steps
gene_set_names = gseapy.get_library_name(organism='Human')
print(gene_set_names)

_current_dir = Path(project_dir / 'Resultados' / 'Joined_datasets' / 'Integration' / 'Subclustering_V4' / 'Data' / 'CD8')
Marker_genes_x_clus_df = pd.read_csv(_input_path(_current_dir, "Marker_genes_per_cluster.csv"), index_col=0)

# %% Gene Set Analysis -- Analysis for clusters
_current_dir = Path(project_dir / 'Resultados' / 'Joined_datasets' / 'Integration' / 'Plots' / 'V4' / 'Subclustering' / 'CD8' / 'GSA')
_current_dir.mkdir(parents=True, exist_ok=True)
sc.settings.figdir = _current_dir

# Define a list of clusters and their corresponding gene lists
clusters = [
    {"name": "Cluster_0", "genes": Marker_genes_x_clus_df.iloc[:100, 0]},
    {"name": "Cluster_1", "genes": Marker_genes_x_clus_df.iloc[:100, 2]},
    {"name": "Cluster_2", "genes": Marker_genes_x_clus_df.iloc[:100, 4]},
    {"name": "Cluster_3", "genes": Marker_genes_x_clus_df.iloc[:100, 6]},
    {"name": "Cluster_4", "genes": Marker_genes_x_clus_df.iloc[:100, 8]},
    {"name": "Cluster_5", "genes": Marker_genes_x_clus_df.iloc[:100, 10]},
    {"name": "Cluster_6", "genes": Marker_genes_x_clus_df.iloc[:100, 12]},
    {"name": "Cluster_7", "genes": Marker_genes_x_clus_df.iloc[:100, 14]}
]

# Define the gene set databases
gene_set_databases = {
    "GO_BP": "GO_Biological_Process_2023",
    "GO_MF": "GO_Molecular_Function_2023",
    "GO_CC": "GO_Cellular_Component_2023",
    "KEGG": "KEGG_2021_Human"
}

# Set the output directory
output_directory = project_dir / 'Resultados' / 'Joined_datasets' / 'Integration' / 'Plots' / 'V4' / 'Subclustering' / 'CD8' / 'GSA'

# Loop through clusters and gene set databases
for cluster in clusters:
    cluster_name = cluster["name"]
    cluster_genes = cluster["genes"]
    for database_name, gene_set in gene_set_databases.items():
        _current_dir = Path(output_directory)
        _current_dir.mkdir(parents=True, exist_ok=True)
        # Perform gene set analysis
        enr_res = gseapy.enrichr(
            gene_list=cluster_genes,
            organism='Human',
            gene_sets=gene_set,
            cutoff=0.5
        )
        # Generate a bar plot for the results
        plot_title = f"{cluster_name}_{database_name}_2023"
        plot_filename = f"enr_res_{cluster_name}_{database_name}.png"
        gseapy.barplot(enr_res.res2d, title=plot_title, ofname=_output_path(_current_dir, plot_filename), cutoff=0.1)

# %% Subclustering annotation
cl_annotation_high = {
    "0": "CD8 cytotoxic",
    "1": "CD8 cytotoxic",
    "2": "CD8 cytotoxic",
    "3": "CD8 cytotoxic",
    "4": "CD8 cytotoxic",
    "5": "CD8 cytotoxic",
    "6": "CD8 cytotoxic",
    "7": "CD4 cytotoxic",
}

adata_CD8.obs["manual_celltype_annotation_high"] = adata_CD8.obs["leiden_Sub_Res_0.5"].map(cl_annotation_high)

_current_dir = Path(project_dir / 'Resultados' / 'Joined_datasets' / 'Integration' / 'Plots' / 'V4' / 'Subclustering' / 'CD8')
_current_dir.mkdir(parents=True, exist_ok=True)
sc.settings.figdir = _current_dir
sc.pl.umap(adata_CD8, color = ["manual_celltype_annotation_high"], frameon=False, save="manual_celltype_annotation_high_CD8.png")

# %% Save the subclustering information
_current_dir = Path(project_dir / 'Resultados' / 'Joined_datasets' / 'Integration' / 'Subclustering_V4' / 'Data' / 'CD8')
adata_CD8.obs["manual_celltype_annotation_high"].to_csv(_output_path(_current_dir, "adata_CD8_manual_celltype_annotation_high.csv"))

# %% End of script
