# An open CAR-T single-cell atlas to enable in-depth characterization and rational engineering of CAR-T products

📄 [**Read the preprint on bioRxiv**](https://www.biorxiv.org/content/10.1101/2025.10.11.681788v1)

## 👥 Authors

Sergio Cámara-Peña*, Paula Rodríguez-Márquez*, Nuria Planell, María E. Calleja-Cervantes, Lorea Jordana-Urriza, Giacomo Cinnirella, Shlomit Reich-Zeliger, Paula Rodríguez-Otero, Esteban Tamariz, Idoia Ochoa, Nir Yosef, Juan R. Rodríguez-Madoz‡, Felipe Prosper‡, and Mikel Hernaez‡  
(*Equal contribution; ‡Correspondence: jrrodriguez@unav.es, fprosper@unav.es, mhernaez@unav.es)

## 📖 Abstract

We built a **CAR-T cell functional atlas** from over one million cells across 13 studies, integrating data from patients and healthy donors. The atlas captures **11 phenotypes**, links **infusion product composition** with **clinical response**, and reveals **sex- and age-dependent effects**, **metabolic signatures**, and **rare ICANS-associated populations**. This open-access resource provides a foundation to understand CAR-T cell function and guide the rational design of next-generation therapies.  

The code provided in this repository enables full reproduction of the **CAR-T Cell Atlas**, from raw data preprocessing to integration, annotation, visualization, and public dissemination through a **ShinyCell** app, **scVI-hub**, and **UCSC Cell Browser**. Together, these resources ensure full reproducibility and facilitate the extension of the atlas to incorporate future CAR-T datasets.

## 🗄️ Repository Structure

```
.github/workflows/
└─ docker-smoke.yml                  GitHub Actions Docker smoke-test workflow.

Article/
├─ 1_Data_Preprocessing/             Individual dataset processing and quality control.
├─ 2_Integration_and_Annotation/     scVI integration and manual cell type annotation.
├─ 3_Plotting/                       Manuscript figures and tables.
├─ 4_New_Data_Integration/           New-dataset integration and scArches-scANVI transfer.
├─ 5_Atlas_Sharing/                  ShinyCell, scVI-hub and UCSC Cell Browser resources.
├─ Input/                            Shared supporting input files.
│  ├─ cycle.rda                       Cell-cycle gene lists used during preprocessing.
│  └─ Firmas_Atlas.csv                Custom gene signatures used in downstream analyses.
└─ Create_Article_Folder_Tree.py     Creates the analysis directory structure.

bioRxiv-deprecated/                  Archived code associated with the earlier preprint version.

docker/
├─ marg/                             Margaret Python and R Dockerfiles.
├─ roci/                             Rocinante Python and R Dockerfiles.
├─ smoke-tests/                      Local and CI smoke tests for the four images.
├─ images.lock                       Immutable GHCR image references used by CI.
└─ README.md                  Detailed build, usage and validation guide.

environments/
├─ marg/
│  ├─ Docker/                        Reduced, tested Docker runtime dependencies.
│  └─ Full/                          Broad Margaret environment reference.
└─ roci/
   ├─ Docker/                        Reduced, tested Docker runtime dependencies.
   └─ Full/                          Broad Rocinante environment reference.

figures/                             Figures displayed in this README.
Atlas_DEMO.h5ad                      Small demo dataset used by the smoke tests.
```

## 📁 Prepare the analysis directory tree

The analysis scripts use a shared repository-relative directory structure. To
create all currently required directories before starting at any stage of the
workflow, run:

```bash
python3 Article/Create_Article_Folder_Tree.py
```

To create the directory tree beneath a different project root:

```bash
python3 Article/Create_Article_Folder_Tree.py \
  --project-dir /path/to/cart-atlas-project
```

The utility creates only missing directories and can be run repeatedly.
Existing files, directories, symbolic links, and their contents are never
deleted, moved, renamed, or overwritten. It creates the required directory
structure but does not create or download any input data files.

## ▶️ Script execution order

Use the same `--project-dir` for the producer and consumer in each workflow. Check the script's `# Additional info:` header for prerequisites. When rebuilding the V4 or V5 integration from scratch, follow the in-script pause in `2.1_Integrated_datasets_Workflow.R` or `4.2_Integrated_datasets_Workflow_plus_Jordanas.R`. Run the matching CellTypist script (`2.2_Celltypist_annotation.py` or `4.3_Celltypist_annotation_plus_Jordanas.py`) after the initial H5AD export, then resume the R script at the metadata import.

The revised plotting and table workflows include these handoffs:

- `AUCell_CD8_IL10_CR.R` or `AUCell_CD8_IL10_NR.R` generates both score files. Run `Supplementary_Table_06.R` next, then `2E.R` and `Supplementary_S4D.R`.
- `Supplementary_Table_07.R` writes the patient percentages used by `2G.R`. `IP_Composition_Patient_Analysis.py` writes the CSVs used by `2I.py`, `Supplementary_S4E.R`, and `Supplementary_Table_08.py`.
- `Dreamlet_CD8_short_anytime_CR.R` writes the early-change results for `Supplementary_Table_09.R` and the joint fit for `Supplementary_Table_10.R`. Run Table 10 before `3H.R`, then use the displayed `delta`, `se`, and `FDR_global` values to assemble Fig. 3h in GraphPad Prism.
- For Extended Data Fig. 7a and 7f, run `Dreamlet_CD8_short_anytime_CR.R` and `Dreamlet_IACs_vs_Rest.R` first. Both require Enrichr access or the corresponding collections in the EnrichmentBrowser cache. Run `Supplementary_S7_AF.R` with their outputs `Input/Final_result_S7A_Joint.RDS` and `Input/Final_result_S7F.RDS`. Fig. 3g (`3G.R`) also uses `Input/Final_result_S7A_Joint.RDS`. Run `Supplementary_S7.py` for panels 7b–d and `Supplementary_S7E.R` for 7e. For 7g, run `Dreamlet_IACs_clusters.R` before `Supplementary_S7G.R`.
- `Supplementary_Table_12.py` writes the study counts consumed by `Supplementary_Table_12_Exact_CI.R`. For Supplementary Note 2, run `01_Prepare_ICANS_Data.py`, then `02_Impute_ICANS.R`, then `03_Analyse_ICANS_Imputations.R`. If you customize `--output-dir`, pass the same directory to all three steps. The last step also reads the global exact-CI CSV from Table 12. If using a custom study-counts path, pass the same file to the Python producer via `--study-counts-out` and the R consumer via `--study-counts`.
- `Dreamlet_IP_comparison.R` generates `Final_filtered.RDS` for `2D.R`. For offline runs, it can read matching Enrichr collection snapshots from `<project-dir>/Input/Enrichr/`. Otherwise it retrieves the collections online.

## 🖥️ Memory requirements

We recommend **at least 160 GB of RAM** for the most demanding analyses when using the **full atlas**. However, **80 GB of RAM should be sufficient for most scripts**.

## 🐳 Docker

The analyses were run on two workstations, referred to throughout this
repository by their code names: **Rocinante** ran **Ubuntu 20.04.6 LTS**, while
**Margaret** ran **Ubuntu 20.04.4 LTS**. Four public Docker images reproduce
their Python and R runtime environments. They can be pulled anonymously from
the GitHub Container Registry (GHCR) and are built and tested for **Linux x86_64 (`linux/amd64`)**. Native ARM/aarch64 environments are not provided or validated.

Each analysis script under `Article/` identifies its original workstation with
a `# Machine: Rocinante` or `# Machine: Margaret` header. Combine this label
with the `.py` or `.R` file extension to select the corresponding image in the
table below.

> **Beta notice:** The Docker images are currently in beta and remain under
> active testing. Bugs may still be encountered; reports are welcome through
> [GitHub Issues](https://github.com/ML4BM-Lab/Functional-cart-atlas/issues).

| Environment | Runtime | Public image |
|-------------|---------|--------------|
| Rocinante | Python 3.8.10 | `ghcr.io/ml4bm-lab/functional-cart-atlas-python-roci:0.2.0` |
| Rocinante | R 4.5.1 | `ghcr.io/ml4bm-lab/functional-cart-atlas-r-roci:0.2.2` |
| Margaret | Python 3.8.10 | `ghcr.io/ml4bm-lab/functional-cart-atlas-python-marg:0.2.1` |
| Margaret | R 4.1.3 | `ghcr.io/ml4bm-lab/functional-cart-atlas-r-marg:0.2.1` |

As a minimal example, the Margaret Python image can be downloaded and opened
with the local repository mounted as follows:

```bash
ATLAS=/absolute/path/to/Functional-cart-atlas

docker pull ghcr.io/ml4bm-lab/functional-cart-atlas-python-marg:0.2.1

docker run --rm -it \
  --mount type=bind,source="$ATLAS",target="$ATLAS" \
  --workdir "$ATLAS" \
  ghcr.io/ml4bm-lab/functional-cart-atlas-python-marg:0.2.1 \
  bash
```

Replace `/absolute/path/to/Functional-cart-atlas` with the absolute path to the
local repository. The directory is mounted read-write by default; append
`,readonly` to the mount specification when write access is not required. See
the [detailed Docker guide](https://github.com/ML4BM-Lab/Functional-cart-atlas/blob/main/docker/README.md)
for all four images, build instructions, local smoke-test commands and rootless
Docker usage.

For dependency manifests and source-build compatibility notes, see the
[environment guide](environments/README.md).

### Blackwell GPUs

GPU inference with the legacy Margaret Python environment
(PyTorch 2.0.1/CUDA 11.7) failed on an NVIDIA RTX PRO 5000 Blackwell despite
`torch.cuda.is_available()` returning `True`. See the
[optional Blackwell inference guide](docker/README.md#optional-blackwell-inference-environment)
for an alternative environment and local build and usage instructions.

The Blackwell environment includes the dependencies needed by the original scVI-hub downloader; see the [download and model loading instructions](docker/README.md#full-scvi-hub-download-and-model-loading).

### Docker smoke tests

[![Docker smoke tests](https://github.com/ML4BM-Lab/Functional-cart-atlas/actions/workflows/docker-smoke.yml/badge.svg)](https://github.com/ML4BM-Lab/Functional-cart-atlas/actions/workflows/docker-smoke.yml)

Each image has a dedicated test under `docker/smoke-tests/`. The same tests run
locally and in GitHub Actions against `Atlas_DEMO.h5ad`.

These smoke tests check essential runtime, package, bridge and demo-file
operations, including worked dreamlet and AUCell analyses, Supplementary Note 2
imputation and pooling, CPU inference with the published scVI weights, and
regeneration of Figure 1D on the demo subset.
The model test downloads only the checksum-pinned weights (about 9.36 MB),
not the 15.5 GB training AnnData. The tests do not replace end-to-end
reproduction of every scientific analysis in `Article/`. See the
[worked-example guide](docker/smoke-tests/README.md) for commands and coverage.

## 👀 Overview

### CAR-T dataset integration workflow
![Dataset overview and QC workflow](./figures/Workflow.png)  
*Publicly available scRNA-seq data and associated metadata from 14 healthy donors and 102 patients with hematological malignancies were integrated, yielding 182 samples encompassing 414,000 CAR⁺ CD3⁺ T cells after quality control.*

### Metadata distribution across samples
![Metadata distribution](./figures/Metadata.png)  
*Distribution of key metadata features across samples, including disease status, time point, CAR construct, clinical response, ICANS grade, sex, and age. Time points are categorized as infusion product (IP), early (<2 weeks), mid (2 weeks-3 months), and late (>3 months). Sex is indicated as male (M) or female (F).*

### Final Annotated CAR-T Cell Atlas
![Annotated CAR-T Cell Atlas](./figures/Annotated_Atlas.png)
*Complete manually annotated CAR-T cell atlas showing 11 phenotypes.*

## 🌍 Associated Resources

| Resource | Link |
|-----------|------|
| 🧬 **Zenodo (Atlas raw data)** | [https://doi.org/10.5281/zenodo.17213452](https://doi.org/10.5281/zenodo.17213452) |
| 🧠 **scVI-hub pretrained model*** | [https://huggingface.co/sergiocamarap/Functional-cart-atlas-model](https://huggingface.co/sergiocamarap/Functional-cart-atlas-model) |
| 💻 **Interactive ShinyCell app** | [https://wholebioinfo.shinyapps.io/shinyatlas/](https://wholebioinfo.shinyapps.io/shinyatlas/) |
| 🔎 **UCSC Cell Browser** | [https://car-t-atlas.cells.ucsc.edu](https://car-t-atlas.cells.ucsc.edu) |

\* A template script to easily download the pretrained scVI model is available in `Article/5_Atlas_Sharing/scVI-hub/scVI-hub_Download.py`. Accessing `hmo.model` also downloads the associated training AnnData file from Zenodo (approximately 15.5 GB).

## 🧪 Demo dataset
`Atlas_DEMO.h5ad` contains 3,000 reproducibly selected cells and all 48,740 genes
from the final atlas. Original raw counts are preserved in `layers["counts"]`;
`X` contains log-normalized expression. All 2,000 genes required by the published
scVI model, the IL10 signature, clinical metadata and original UMAP coordinates
are retained. The compressed file is approximately 35 MiB.

The subset includes ten paired patients for the dreamlet example, independent
CR/NR infusion-product samples for AUCell, and all eleven annotated cell types.
It is a software demonstration subset, not a representative cohort for
reproducing the manuscript's statistical conclusions. Its
[generation manifest](docker/smoke-tests/demo-manifest.json) records the seed,
source objects, vocabulary and data checksums. Counts come directly from the
original count matrix.

## ✍🏻 Citation

If you use this repository, please cite:

*An open CAR-T single-cell atlas to enable in-depth characterization and rational engineering of CAR-T products*.  
Sergio Camara-Pena, Paula Rodriguez-Marquez, Nuria Planell, Maria E Calleja-Cervantes, Lorea Jordana-Urriza, Giacomo Cinnirella, Shlomit Reich-Zeliger, Paula Rodriguez-Otero, Esteban Tamariz, Idoia Ochoa, Nir Yosef, Juan R Rodriguez-Madoz, Felipe Prosper, Mikel Hernaez  
bioRxiv 2025.10.11.681788; doi: https://doi.org/10.1101/2025.10.11.681788

## ⚙️ Environment and Reproducibility

All analyses were conducted using **Python (v3.8.10)** and **R (v4.5.1 / v4.1.3)** under **Ubuntu (20.04.6 LTS / 20.04.4 LTS)**.  

The [environment guide](environments/README.md#dependency-files) describes the
broad references under `environments/*/Full/` and the reduced Docker build
inputs under `environments/*/Docker/`, including the auxiliary bridges.

Package versions are listed below as referenced in the *Online Methods* section of the manuscript:

### R packages
- **Seurat** v4.3.0.1
- **DoubletFinder** v2.0.3
- **DropletUtils** v1.14.2
- **SeuratDisk** v0.0.0.9020
- **dreamlet** v1.6.0
- **zenith** v1.10.0
- **clusterProfiler** v4.16.0 / v4.2.2
- **AUCell** v1.30.1
- **lmerTest** v3.1-3
- **mice** v3.19.0
- **ShinyCell** v2.1.0

### Python packages
- **scvi-tools (scVI)** v0.20.3
- **scGraph** v0.1.2
- **scanpy** v1.9.8 / v1.9.5
- **milopy** v0.1.1
- **PyDESeq2** v0.4.4
- **statsmodels** v0.14.1
- **SciPy** v1.10.1
- **scArches** v0.6.1
- **palantir** v1.3.6
- **anndata** v0.9.2
- **mudata** v0.2.3
- **numpy** v1.24.4 / v1.23.5
- **pandas** v2.0.3 / v1.5.1
- **scib-metrics** v0.3.3
