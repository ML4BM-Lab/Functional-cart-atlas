# Worked examples and Docker smoke tests

The same launcher runs locally and in GitHub Actions. Images are selected by
immutable digest from `../images.lock`; no package is installed or updated at
test time. The tests use two CPUs, at most 8 GiB of container memory and a
read-only repository mount.

## Run locally

From the repository root:

```bash
SMOKE_RESULTS=$(mktemp -d)
DOCKER_CONTEXT=rootless bash docker/smoke-tests/run-smoke.sh roci-python "$SMOKE_RESULTS/roci-python"
DOCKER_CONTEXT=rootless bash docker/smoke-tests/run-smoke.sh roci-r "$SMOKE_RESULTS/roci-r"
DOCKER_CONTEXT=rootless bash docker/smoke-tests/run-smoke.sh marg-python "$SMOKE_RESULTS/marg-python"
DOCKER_CONTEXT=rootless bash docker/smoke-tests/run-smoke.sh marg-r "$SMOKE_RESULTS/marg-r"
```

Omit `DOCKER_CONTEXT=rootless` only when intentionally using a default Docker
daemon. Pull the images in `docker/images.lock` first if they are not present.
Every calculation runs with `--network none`. The Margaret Python job has a
separate network-enabled step to download just `model.pt` (9,364,903 bytes).
An existing download must pass the same size and SHA-256 checks before reuse.

The output directory receives logs, CSV tables, model embeddings, Figure 1D
PDF/PNG files and `*-resources.json` reports. The resource reports record wall
time and Linux peak child-process RSS; RSS is not a measurement of the entire
Docker daemon or image storage. GitHub Actions uploads the small result files
for 14 days, excluding the model cache.

## Coverage and acceptance checks

| Image | Real operations exercised |
|---|---|
| Rocinante Python 0.2.0 | Demo contract, Scanpy and H5AD operations, complete synthetic PyDESeq2 fit and contrast. |
| Rocinante R 0.2.2 | Count-preserving AnnData/SCE conversion, robust edgeR, paired dreamlet fit, seeded AUCell rankings and AUC calculation, Table 10 exact Fisher confidence interval, and Supplementary Note 2 imputation and pooling on deterministic synthetic patient data. |
| Margaret Python 0.2.1 | Demo contract, Seurat-v3 HVG, TBB, complete synthetic Milo robust-DA route, published scVI CPU inference, original Figure 1D script. |
| Margaret R 0.2.1 | Demo contract and count-preserving SCE conversion, robust edgeR, Seurat raster plotting and FastMNN. |

The Note 2 example uses the validated Table 10 output, checks both missingness
scenarios and verifies pooling against the completed-data fits. It writes
`note-2-icans.csv` and does not read the full atlas or original patient data.

`demo_contract.py` verifies the 90 MiB limit, file and matrix checksums, unique
identifiers, original sparse integer counts, all eleven cell types, embeddings,
the ordered 2,000-gene model vocabulary, all 45 original IL10 genes, and the
paired-patient and response-group sampling quotas. Both R readers validate the
same contract before conversion. `X` becomes `logcounts`; `layers["counts"]`
becomes `counts`. The integer values are converted exactly to doubles only in
memory because R's sparse `Matrix` classes require double-valued storage.

The dreamlet example uses 600 actual CD8 cytotoxic cells: 30 cells per sample,
two timepoints per patient and ten patients. It aggregates counts by
`Product_norm`, selects the 300 genes with the highest total counts, with ties broken by gene name and runs
`processAssays()` followed by `dreamlet()` with:

```r
~ Time_Point_Ranges + (1 | Norm_Patient_Name)
```

The test checks design rank, preservation of model terms, fitting errors,
nonempty results and valid statistics. Expression filtering may retain fewer
than 300 genes. It does not require a significant result or a particular
biological direction.

The AUCell example uses 128 CR and 128 NR cells from six independent
infusion-product samples per response, balanced across those samples. It
reads the original IL10 gene list from `AUCell_CD8_IL10_CR.R` without executing
that full script, and the proliferation signature from
`Article/Input/Firmas_Atlas.csv`. All 48,740 genes remain in the ranking
background. IL10 genes must pass the original >=50-count noise filter on the
worked subset. Scores must be aligned, finite, bounded and nonconstant; a
second seeded ranking must reproduce the result.

The Table 10 check runs `Supplementary_Table_10_Exact_CI.R` in a clean R
session with a reference 2x2 CSV, without reading the atlas. It validates the
sample odds ratio, two-sided Fisher p-value, 95% minlike interval and method
metadata, and saves `table-10-exact-ci.csv`.

`model-smoke.py` verifies the immutable revision and SHA-256 in
`model.lock.json`, matches the checkpoint's actual `var_names` in exact order,
and calls `SCVI.load(..., adata=query, use_gpu=False)` in scvi-tools 0.20.3.
Inference must return a finite, nonconstant `128 x 30` embedding. The query
contains original counts, `Product_norm` and `orig_ident`. No training, scArches
adaptation, approximate count reconstruction or zero padding is performed.
The weights are downloaded from the published model repository, not rebuilt
from random initialization. The 15.5 GB training AnnData is not needed.

`figure-smoke.py` executes the unmodified
`Article/3_Plotting/3.1_Figure_1/1D.py` with `--project-dir` pointing to
temporary raw and normalized demo inputs. A scoped save hook also exports a
PNG of the same rendered panel. The test checks the PDF structure, decodes
the PNG with Pillow and checks dimensions and nonempty image content.
This regenerates the panel for the subset using original UMAP coordinates;
it does not recompute integration/UMAP or reproduce the full-atlas panel.

## Demo provenance and regeneration

`Atlas_DEMO.h5ad` contains 3,000 cells, 48,740 genes, original counts in
`layers["counts"]`, original log-normalized values in `X` (stored as float32),
clinical metadata, and original `X_umap`/`X_scVI` coordinates. The generator
uses seed 2504, sorted identifiers and explicit biological quotas. Additional
cells are distributed across samples and cell types. This is a deliberately
stratified software demonstration, not a representative cohort for inference.

`demo-manifest.json` records source names and dimensions, selection seed,
ordered-axis and count-matrix hashes, the model revision, final file size and
SHA-256. `var["model_gene_index"]` records positions 0..1999 for model genes
and -1 for background genes. `obs["demo_role_dreamlet"]` and
`obs["demo_role_aucell"]` identify the prespecified example subsets.
`n_individuals` counts all unique `Norm_Patient_Name` identifiers: the current
demo includes 97 patients and 8 healthy donors, for a total of 105 individuals.

The demo is generated from the following full-atlas objects, which are not included in this repository:

- `Python_scVI_adata_big_V4_state4.h5ad`: original counts and metadata;
- `Python_scVI_adata_big_V4_state4_Normalized.h5ad`: aligned normalized values,
  checked against normalization of the original counts.

The normalized object's `.raw` is also normalized and is never used as a count
source. All 48,740 genes from the original atlas are retained, including genes
with zero counts in the subset.

Regeneration is a local preparation step, not a CI download of the full atlas.
Run in the published Margaret Python image from the repository root:

```bash
ATLAS_INPUT=/absolute/path/to/Atlas/Input
REPO="$PWD"
MODEL_CACHE=$(mktemp -d)
PYTHON_IMAGE=$(jq -r '.images[] | select(.id == "marg-python") | .image' docker/images.lock)

docker --context rootless run --rm \
  --mount type=bind,source="$REPO",target=/repo,readonly \
  --mount type=bind,source="$MODEL_CACHE",target=/model \
  "$PYTHON_IMAGE" python3 /repo/docker/smoke-tests/model-smoke.py \
  --model-dir /model --download-only

docker --context rootless run --rm --network none --cpus 2 --memory 8g \
  --mount type=bind,source="$REPO",target=/repo \
  --mount type=bind,source="$ATLAS_INPUT",target=/atlas/Input,readonly \
  --mount type=bind,source="$MODEL_CACHE",target=/model,readonly \
  "$PYTHON_IMAGE" \
  python3 /repo/Article/5_Atlas_Sharing/Github_Reduced/Github_Reduced.py \
  --project-dir /atlas --model-dir /model
```

The generator requires the compressed H5AD to be smaller than 90 MiB
(GitHub blocks files larger than 100 MiB). It writes a temporary
compressed H5AD and replaces the distributed demo only after validating its
content and size. The full atlas and model are not embedded in Docker images.

## Local validation measurements

The following runs passed on 2026-11-26 using the shared launcher and the
published image digests, with two CPUs and an 8 GiB limit per container.
Times exclude image pulls and the separate weights download; they are local
measurements, not GitHub Actions results or guaranteed runner timings.

| Check | Wall time | Peak child-process RSS |
|---|---:|---:|
| Rocinante Python | 45.2 s | 657 MiB |
| Rocinante R, including dreamlet and AUCell | 49.8 s | 2,350 MiB |
| Margaret Python runtime and Milo | 25.0 s | 978 MiB |
| Margaret R | 34.8 s | 2,631 MiB |
| Published model CPU inference | 5.3 s | 789 MiB |
| Original Figure 1D script and image validation | 12.0 s | 1,221 MiB |

Dreamlet retained 299 genes after expression filtering. AUCell used 18 IL10
genes passing the original count filter and 48 proliferation genes. All
45 IL10 genes remain present in the demo's 48,740-gene background. The model
returned a valid `128 x 30` latent representation; the regenerated PNG has
dimensions `1085 x 615` and the PDF contains one page.

A second independent generation produced the same 36,739,505-byte H5AD,
including an identical file checksum. Local negative controls confirmed that
missing/altered counts, an incomplete model vocabulary and broken patient
pairs are rejected by the demo contract.
