# Functional CAR-T Atlas Docker environments

This repository contains four tested Docker environments for the analysis
scripts under `Article/`.

| Image | Main runtime | Auxiliary bridge | Validated size |
|---|---|---|---:|
| `functional-cart-atlas-python-roci:0.2.0` | Python 3.8.10 | — | 1,043,280,309 bytes |
| `functional-cart-atlas-r-roci:0.2.2` | R 4.5.1 / Bioconductor 3.21 | Python 3.12.3 | 3,657,737,688 bytes |
| `functional-cart-atlas-python-marg:0.2.1` | Python 3.8.10 | R 4.1.3 for rpy2/edgeR | 6,592,906,245 bytes |
| `functional-cart-atlas-r-marg:0.2.1` | R 4.1.3 / Bioconductor 3.14 | Python 3.8.10 | 3,208,869,697 bytes |

`roci` and `marg` identify the original Rocinante and Margaret workstation
environments. The image tags are independent of the machine on which they are
run.

The images include the dependencies required by their corresponding analysis scripts.

## Platform compatibility

All four published images and the documented build commands target **Linux x86_64 (`linux/amd64`)**. Native ARM/aarch64 builds are not provided or validated.

## Files required to build

The Dockerfiles are under `docker/roci/` and `docker/marg/`. Their exact tested
runtime closures are under `environments/roci/Docker/` and
`environments/marg/Docker/`:

- `requirements.runtime.txt`: Python packages used by the machine-specific
  scripts and their mandatory runtime dependencies.
- `renv.runtime.lock`: R packages used by the machine-specific R scripts.
- `requirements.r-reticulate.txt`: the small Python/anndata bridge used by each
  R image.
- `environments/marg/Docker/renv.python-bridge.lock`: the R/edgeR bridge used
  through rpy2 by the Margaret Python image.

The `Full/` directories retain the broader package sets, including packages
not needed by the Docker images. They are not Docker build inputs. See the
[environment guide](../environments/README.md#dependency-files) for the broad
references, interpreter details and bridge profiles.

## Pull published images

The tested images are publicly available from GHCR:

```bash
docker --context rootless pull \
  ghcr.io/ml4bm-lab/functional-cart-atlas-python-roci:0.2.0
docker --context rootless pull \
  ghcr.io/ml4bm-lab/functional-cart-atlas-r-roci:0.2.2
docker --context rootless pull \
  ghcr.io/ml4bm-lab/functional-cart-atlas-python-marg:0.2.1
docker --context rootless pull \
  ghcr.io/ml4bm-lab/functional-cart-atlas-r-marg:0.2.1
```

If you pulled the images, use the full `ghcr.io/ml4bm-lab/...` reference in
place of the short tag in the run examples.

## Build

Run the builds from the repository root. The four direct commands below use a
Docker context named `rootless`.

```bash
docker --context rootless build --platform linux/amd64 \
  --file docker/roci/Dockerfile.python \
  --tag functional-cart-atlas-python-roci:0.2.0 \
  .

docker --context rootless build --platform linux/amd64 \
  --file docker/roci/Dockerfile.r \
  --tag functional-cart-atlas-r-roci:0.2.2 \
  .

docker --context rootless build --platform linux/amd64 \
  --file docker/marg/Dockerfile.python \
  --tag functional-cart-atlas-python-marg:0.2.1 \
  .

docker --context rootless build --platform linux/amd64 \
  --file docker/marg/Dockerfile.r \
  --tag functional-cart-atlas-r-marg:0.2.1 \
  .
```

Omit `--context rootless` on a machine that intentionally uses its default Docker daemon. Keep `--platform linux/amd64` for the documented builds; changing this option alone does not make the pinned environments compatible with ARM/aarch64.

The Rocinante R 0.2.2 build uses the published 0.2.1 image by digest and adds
nine pinned R packages for Supplementary Note 2. Source archives are checked
against SHA-256 digests before installation. The runtime lock contains 325
R package pins, including the 316 pins from 0.2.1. The broader Rocinante
`Full/renv.lock` lists 386 R packages.

## Run with project files

Host files are made visible with a bind mount. Mounting the project at the same
absolute path keeps the project paths identical on the host and in the container.

```bash
ATLAS=/path/on/the/host/Atlas

docker --context rootless run --rm -it \
  --mount type=bind,source="$ATLAS",target="$ATLAS" \
  --workdir "$ATLAS" \
  functional-cart-atlas-python-marg:0.2.1 \
  bash
```

The mount above is writable. Add `,readonly` to protect it, or mount a separate
output directory with write access.

Initial runtime checks:

```bash
docker --context rootless run --rm \
  functional-cart-atlas-python-roci:0.2.0 python3 --version
docker --context rootless run --rm \
  functional-cart-atlas-python-marg:0.2.1 python3 --version
docker --context rootless run --rm \
  functional-cart-atlas-r-roci:0.2.2 R --version
docker --context rootless run --rm \
  functional-cart-atlas-r-marg:0.2.1 R --version
```

## Local smoke tests

The four smoke tests use `Atlas_DEMO.h5ad` read-only and write temporary output
inside the disposable containers or to an explicit results directory. The
shared launcher below is also used by GitHub Actions and includes the model
and figure checks for Margaret Python. Run it from the repository root:

```bash
SMOKE_RESULTS=$(mktemp -d)
DOCKER_CONTEXT=rootless bash docker/smoke-tests/run-smoke.sh roci-python "$SMOKE_RESULTS/roci-python"
DOCKER_CONTEXT=rootless bash docker/smoke-tests/run-smoke.sh roci-r "$SMOKE_RESULTS/roci-r"
DOCKER_CONTEXT=rootless bash docker/smoke-tests/run-smoke.sh marg-python "$SMOKE_RESULTS/marg-python"
DOCKER_CONTEXT=rootless bash docker/smoke-tests/run-smoke.sh marg-r "$SMOKE_RESULTS/marg-r"
```

The launcher uses immutable references from `docker/images.lock`, two CPUs and
an 8 GiB container memory limit. All calculations run without network access;
a separate step downloads only the checksum-pinned 9.36 MB model weights.
Omit `DOCKER_CONTEXT=rootless` on a machine that intentionally uses its default
daemon. Results include CSV tables, model embeddings, regenerated PDF/PNG
figures and per-process resource reports. See the
[worked-example guide](smoke-tests/README.md) for the demo schema and details.

For individual runtime tests without the additional model/figure steps:

```bash
docker --context rootless run --rm \
  --mount type=bind,source="$PWD",target=/repo,readonly \
  functional-cart-atlas-python-roci:0.2.0 \
  python3 /repo/docker/smoke-tests/roci-python.py /repo/Atlas_DEMO.h5ad

docker --context rootless run --rm \
  --mount type=bind,source="$PWD",target=/repo,readonly \
  functional-cart-atlas-r-roci:0.2.2 \
  Rscript /repo/docker/smoke-tests/roci-r.R /repo/Atlas_DEMO.h5ad

docker --context rootless run --rm \
  --mount type=bind,source="$PWD",target=/repo,readonly \
  functional-cart-atlas-python-marg:0.2.1 \
  python3 /repo/docker/smoke-tests/marg-python.py /repo/Atlas_DEMO.h5ad

docker --context rootless run --rm \
  --mount type=bind,source="$PWD",target=/repo,readonly \
  functional-cart-atlas-r-marg:0.2.1 \
  Rscript /repo/docker/smoke-tests/marg-r.R /repo/Atlas_DEMO.h5ad
```

Each command exits with a non-zero status if a required runtime, package,
R/Python bridge, synthetic operation or demo-file read fails. Omit
`--context rootless` when intentionally using the default Docker daemon.

## Optional Blackwell inference environment

On an NVIDIA RTX PRO 5000 Blackwell with compute capability 12.0, the
original Margaret image passed CPU inference but failed GPU inference
with its legacy PyTorch 2.0.1/CUDA 11.7 stack, despite
`torch.cuda.is_available()` returning `True`. CUDA availability alone
does not establish that GPU kernels can execute.

A separate environment using Python 3.11.14, PyTorch 2.8.0+cu128 and
scvi-tools 1.3.3 passed CUDA operation checks and GPU inference with the
published checkpoint on that GPU. These results cover inference on the
demo subset, not all analysis scripts or other GPU models.

`environments/blackwell/requirements.freeze.txt` preserves the 114-package
baseline and is used as installation constraints by the Dockerfile.
The build also installs six Hub dependencies pinned in
`requirements.modern.txt`, giving an expected environment of 120
distributions without changing the baseline versions. The build records
its resolved versions in `/opt/validation/requirements.freeze.txt`.
APT package versions are not pinned by the Python constraints.

Use a Linux x86_64 host with Python 3 and a Docker context configured for
NVIDIA GPU access. The host driver must support the target Blackwell GPU
and CUDA 12.8 workloads. The commands below use the current Docker context.

Run from the repository root:

```bash
REPO="$(pwd -P)"
IMAGE=functional-cart-atlas-blackwell:local
MODEL_DIR="$HOME/.cache/functional-cart-atlas/model"
OUTPUT_DIR="$(mktemp -d /tmp/atlas-blackwell.XXXXXX)"

docker build --platform linux/amd64 --progress plain --tag "$IMAGE" \
  --file "$REPO/docker/blackwell/Dockerfile.modern" \
  "$REPO/environments/blackwell"

python3 -B "$REPO/docker/smoke-tests/model-smoke.py" \
  --model-dir "$MODEL_DIR" --download-only
```

The build context must be `environments/blackwell`: the Dockerfile copies
`requirements.modern.txt` from the context root.

The weights command downloads or verifies only `model.pt`, approximately
9.36 MB, using `docker/smoke-tests/model.lock.json`. It does not invoke
`scVI-hub_Download.py` or download the 15.5 GB training AnnData. Building
the image and downloading missing weights require network access.

Run GPU inference:

```bash
docker run --rm --pull never --network none --cpus 2 --memory 8g \
  --cidfile "$OUTPUT_DIR/container.cid" --gpus device=0 \
  --env OMP_NUM_THREADS=2 --env OPENBLAS_NUM_THREADS=2 \
  --env MKL_NUM_THREADS=2 --env NUMBA_NUM_THREADS=2 \
  --env MPLBACKEND=Agg --env PYTHONDONTWRITEBYTECODE=1 \
  --env HOME=/tmp/validation-home \
  --env XDG_CACHE_HOME=/tmp/validation-cache \
  --env NUMBA_CACHE_DIR=/tmp/numba-cache \
  --env MPLCONFIGDIR=/tmp/mpl-config \
  --env HF_HUB_OFFLINE=1 \
  --env CUBLAS_WORKSPACE_CONFIG=:4096:8 \
  --env JAX_PLATFORMS=cpu --env SMOKE_OUTPUT_DIR=/output \
  --mount type=bind,source="$REPO",target=/repo,readonly \
  --mount type=bind,source="$REPO/docker/blackwell",target=/checks,readonly \
  --mount type=bind,source="$MODEL_DIR",target=/model,readonly \
  --mount type=bind,source="$OUTPUT_DIR",target=/output \
  "$IMAGE" python3 /checks/validate.py inference \
  --device cuda:0 --output /output
```

The repository, validator and weights are mounted read-only. Results are
written to `$OUTPUT_DIR`, outside the repository. Create a fresh output
directory before each additional run.

The validator verifies the published weights and demo contract, then uses
128 cells and the checkpoint's 2,000 ordered genes. Success requires a
finite, nonconstant latent representation with shape `(128, 30)`, model
parameters and encoder inputs on `cuda:0`, and CUDA kernel execution
observed by the profiler. CPU fallback is rejected.

A successful run exits with status zero and records `"status": "pass"`
in `result.json`. Outputs also include `query.json`, `latent.npy` and
`inference-trace.json`.

### Full scVI-hub download and model loading

The Blackwell environment includes the dependencies needed to run
`Article/5_Atlas_Sharing/scVI-hub/scVI-hub_Download.py` unchanged.
Full download and model loading through HubModel succeeded with Python
3.11.14, PyTorch 2.8.0+cu128 and scvi-tools 1.3.3 on an NVIDIA RTX PRO 5000
Blackwell, driver 595.99.02. This scvi-tools version passes
`weights_only=False` internally when loading the checkpoint. No checkpoint
conversion or global monkey-patch of `torch.load` is needed.

This full-data path downloads and loads the approximately 15.5 GB training
AnnData. In one measured execution, URL validation transferred the full
response before a separate transfer saved the file. Total incoming traffic
was approximately 31.2 GB and peak process RSS was approximately 33 GiB.
These figures describe that execution, not universal minimum requirements.

The example uses two CPUs, a 96 GiB memory limit and no additional swap.
Ensure sufficient host capacity for these limits and reserve at least
40 GiB of free space for the run, plus separate Docker image and build
storage. The command applies a two-hour timeout, with a ten-second grace
period before forced termination.

Run from the repository root using Bash:

```bash
REPO="$(pwd -P)"
IMAGE=functional-cart-atlas-blackwell:hub-local

docker build --platform linux/amd64 --progress plain \
  --tag "$IMAGE" \
  --file "$REPO/docker/blackwell/Dockerfile.modern" \
  "$REPO/environments/blackwell"

RUN_DIR="$(mktemp -d "$(dirname "$REPO")/atlas-hub.XXXXXX")"

docker run --rm --pull never --network bridge \
  --cpus 2 --memory 96g --memory-swap 96g \
  --cidfile "$RUN_DIR/container.cid" --gpus device=0 \
  --env OMP_NUM_THREADS=2 --env OPENBLAS_NUM_THREADS=2 \
  --env MKL_NUM_THREADS=2 --env NUMBA_NUM_THREADS=2 \
  --env PYTHONDONTWRITEBYTECODE=1 --env MPLBACKEND=Agg \
  --env HOME=/tmp/validation-home \
  --env XDG_CACHE_HOME=/output/xdg-cache \
  --env MPLCONFIGDIR=/output/mpl-config \
  --env NUMBA_CACHE_DIR=/output/numba-cache \
  --env HF_HOME=/output/hf-home \
  --env HF_HUB_CACHE=/output/hf-home/hub \
  --env HF_XET_CACHE=/output/hf-home/xet \
  --env HF_HUB_OFFLINE=0 --env JAX_PLATFORMS=cpu \
  --mount type=bind,source="$REPO",target=/repo,readonly \
  --mount type=bind,source="$RUN_DIR",target=/output \
  "$IMAGE" timeout --signal=TERM --kill-after=10s 7200s \
  python3 -B /repo/Article/5_Atlas_Sharing/scVI-hub/scVI-hub_Download.py \
  --cache-dir /output/hub-cache

echo "$RUN_DIR"
```

The build uses the public Python base specified in the Dockerfile.
No previously built atlas image is required. Building the image and
acquiring the model and data require network access; the offline settings
from the lightweight inference example do not apply.

`RUN_DIR` is a new sibling directory outside the repository. Create a fresh
directory for every invocation. The original script deletes its
`--cache-dir` at startup, so never select an existing dataset or cache as
the destination. Downloads and isolated Hugging Face caches remain under
`RUN_DIR`; the repository is mounted read-only.

This command downloads and loads the model and training AnnData. It does
not execute encoder inference or compare CPU/GPU results. Separate
validation of the loaded HubModel confirmed encoder execution on `cuda:0`
with observed CUDA compute kernels. CPU and GPU used the same 128 cells
and gene order, producing finite, nonconstant `128 x 30` embeddings.
All values agreed at `rtol=1e-4`, `atol=1e-5`, with maximum absolute error
`9.54e-7` and RMSE `2.21e-7`.

The weights-and-demo inference command above remains a separate lightweight
check. Neither that check nor the full downloader validation establishes
that every atlas analysis works in the modern environment.

## Transfer to another machine

For a one-off transfer, save and compress an image:

```bash
docker --context rootless save functional-cart-atlas-python-marg:0.2.1 \
  | zstd -T0 -3 -o functional-cart-atlas-python-marg-0.2.1.tar.zst
```

After transferring the file, load it into the intended Docker daemon:

```bash
zstd -dc functional-cart-atlas-python-marg-0.2.1.tar.zst \
  | docker load
```

Add `--context rootless` to the `docker load` command when the destination
uses a Docker context named `rootless`.

## Validation summary

- Rocinante Python: 53 exact distributions; all 14 marked Python scripts parsed
  and synthetic Scanpy, H5AD, plotting, Palantir and PyDESeq2 workflows passed.
- Rocinante R 0.2.1: 316 exact locked R packages; the reticulate/AnnData, robust
  edgeR, dreamlet, AUCell and Table 10 exact confidence interval smoke checks
  passed.
- Rocinante R 0.2.2: 325 exact locked R packages and 344 distinct installed R
  packages (347 library entries). The published image passed those smoke
  checks and the Supplementary Note 2 worked example.
- Margaret Python: 135 exact distributions; all 40 marked Python scripts parsed
  and Scanpy Seurat-v3 HVG, scIB, BBKNN, PyTorch, scVI/scArches, Milo/edgeR,
  TBB, H5AD and rpy2 paths passed.
- Margaret R: 314 exact R packages and 12 Python bridge distributions; all 23
  marked R scripts parsed and Seurat, SeuratDisk, FastMNN, scater,
  DropletUtils, edgeR, enrichment/JSON, raster graphics and
  reticulate/anndata paths passed.
