###############################################################################
###############################################################################

# Program: Github_Reduced.py
# Author: Sergio Cámara Peña
# Date: 26/11/2026
# Version: FINAL
# Machine: Margaret

###############################################################################
###############################################################################

"""Build the count-preserving, stratified CI demo from the original full atlas."""

# %% Command-line and environment path configuration

import argparse
import os
from pathlib import Path
import sys

_SCRIPT_DIR = Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()
_ARTICLE_DIR = next(
    (candidate for candidate in (_SCRIPT_DIR, *_SCRIPT_DIR.parents) if candidate.name == "Article"),
    _SCRIPT_DIR / "Article" if (_SCRIPT_DIR / "Article").is_dir() else _SCRIPT_DIR,
)
REPO = _ARTICLE_DIR.parent
SMOKE_DIR = REPO / "docker" / "smoke-tests"

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument(
    "--project-dir", type=Path,
    default=Path(os.environ.get("CART_ATLAS_PROJECT_DIR", _ARTICLE_DIR)),
    help="Atlas project root (env: CART_ATLAS_PROJECT_DIR; default: Article directory).",
)
parser.add_argument(
    "--model-dir", type=Path, default=None,
    help="Directory containing checksum-verified published model.pt (env: CART_ATLAS_MODELS_DIR; default: PROJECT_DIR/Models/scVI).",
)
parser.add_argument(
    "--output", type=Path, default=None,
    help="Demo H5AD output file (env: CART_ATLAS_DEMO_FILE; default: repository-root/Atlas_DEMO.h5ad).",
)
parser.add_argument(
    "--manifest", type=Path, default=None,
    help="Demo manifest output file (env: CART_ATLAS_DEMO_MANIFEST_FILE; default: repository-root/docker/smoke-tests/demo-manifest.json).",
)
parser.add_argument("--seed", type=int, default=2504)
parser.add_argument("--n-cells", type=int, default=3000)
if __name__ == "__main__" and "__file__" in globals() and "ipykernel" not in sys.modules and not hasattr(sys, "ps1"):
    args = parser.parse_args()
else:
    args, _unknown_path_args = parser.parse_known_args()

args.project_dir = args.project_dir.expanduser().resolve()
args.model_dir = Path(
    args.model_dir
    or os.environ.get("CART_ATLAS_MODELS_DIR", args.project_dir / "Models" / "scVI")
).expanduser().resolve()
args.output = Path(
    args.output or os.environ.get("CART_ATLAS_DEMO_FILE", REPO / "Atlas_DEMO.h5ad")
).expanduser().resolve()
args.manifest = Path(
    args.manifest or os.environ.get("CART_ATLAS_DEMO_MANIFEST_FILE", SMOKE_DIR / "demo-manifest.json")
).expanduser().resolve()

# %% Load all the needed libraries

import hashlib
import importlib.util
import json
import tempfile

import anndata
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse
import torch

# %% Define demo constants

RAW_NAME = "Python_scVI_adata_big_V4_state4.h5ad"
NORMALIZED_NAME = "Python_scVI_adata_big_V4_state4_Normalized.h5ad"
TIMEPOINTS = ["Infusion_Product", "<2_weeks"]
CELL_TYPES = [
    "Apoptotic T cells", "CD4 central memory", "CD4 cytotoxic",
    "CD4 effector memory", "CD8 cytotoxic", "CD8 effector memory",
    "CD8 memory", "Monocyte-like T cells", "Proliferative T cells",
    "Regulatory T cells", "Ribosomal enriched",
]
OBS_COLUMNS = [
    "Product_norm", "Norm_Patient_Name", "orig_ident",
    "manual_celltype_annotation_high", "manual_celltype_annotation_low",
    "Time_Point_Ranges", "Time_Point", "Antigen", "STATUS", "Stimulated",
    "Stimulation_Location", "Max_Response", "Anytime_CR", "Anytime_Response",
    "Initial_Response", "Age", "Age_Range", "Sex", "ScFv", "CAR_Construct",
    "CAR_Gen", "Costim_Domain_1", "Person_source_General", "Person_source_Specific",
    "ICANS_Grade_Range", "CRS_Grade_Range", "Phase",
]


# %% Define checksum and input helpers

def digest_lines(values):
    return hashlib.sha256(("\n".join(map(str, values)) + "\n").encode()).hexdigest()


def locate(project, filename):
    candidates = [project / "Input" / filename,
                  project / "Resultados" / "Joined_datasets" / "Raw_Atlas" / filename]
    for candidate in candidates:
        if candidate.is_file():
            return candidate
    raise FileNotFoundError("Required original input not found: " + str(candidates))


# %% Define stratified cell selection

def select_cells(obs, seed, n_cells):
    """Choose biological replicates first; extra cells cannot replace required quotas."""
    rng = np.random.default_rng(seed)
    chosen, dreamlet_cells, aucell_cells = set(), set(), set()
    def take(index, number):
        values = np.array(sorted(index), dtype=str)
        if len(values) < number:
            raise ValueError("Insufficient eligible cells for the requested demo quota")
        result = set(rng.choice(values, size=number, replace=False))
        chosen.update(result)
        return result
    eligible = obs[
        obs["Antigen"].eq("Blood") & obs["STATUS"].eq("DISEASE")
        & obs["Time_Point_Ranges"].isin(TIMEPOINTS)
        & ~(obs["Time_Point_Ranges"].eq("Infusion_Product") & obs["Stimulated"].eq("YES"))
        & ~(obs["Stimulated"].eq("YES") & obs["Stimulation_Location"].eq("In_vitro"))
        & obs["Max_Response"].notna()
    ]
    cyto = eligible[eligible["manual_celltype_annotation_high"].eq("CD8 cytotoxic")]
    groups = cyto.groupby(["Norm_Patient_Name", "Product_norm", "Time_Point_Ranges"], observed=True).size()
    available = groups[groups >= 30].rename("n").reset_index()
    paired = available.groupby("Norm_Patient_Name", observed=True)["Time_Point_Ranges"].nunique()
    patients = np.array(sorted(paired[paired == 2].index.astype(str)))
    if len(patients) < 10:
        raise ValueError("Ten patients with at least 30 CD8 cytotoxic cells at both timepoints are required")
    patients = sorted(rng.choice(patients, 10, replace=False))
    for patient in patients:
        for timepoint in TIMEPOINTS:
            candidates = available[available["Norm_Patient_Name"].eq(patient)
                                   & available["Time_Point_Ranges"].eq(timepoint)]
            sample = sorted(candidates["Product_norm"].astype(str))[0]
            dreamlet_cells.update(take(cyto[cyto["Product_norm"].eq(sample)].index, 30))
    # Twelve independent infusion-product patients support the CR/NR AUCell example.
    ip = eligible[eligible["Time_Point_Ranges"].eq("Infusion_Product")]
    ip_cyto = cyto[cyto["Time_Point_Ranges"].eq("Infusion_Product")]
    sample_sizes = ip_cyto.groupby("Product_norm", observed=True).size()
    info = ip[ip["Product_norm"].isin(sample_sizes[sample_sizes >= 50].index)]
    info = info.sort_index().drop_duplicates("Product_norm")
    aucell_types = ["CD8 cytotoxic", "CD8 effector memory", "CD4 central memory",
                   "Proliferative T cells", "Regulatory T cells", "CD4 effector memory"]
    for response in ["CR", "NR"]:
        candidates = info[info["Max_Response"].eq(response)].sort_values("Product_norm").drop_duplicates("Norm_Patient_Name")
        samples = np.array(sorted(candidates["Product_norm"].astype(str)))
        if len(samples) < 6:
            raise ValueError("Six independent infusion-product patients per response are required")
        for sample in sorted(rng.choice(samples, 6, replace=False)):
            aucell_cells.update(take(ip_cyto[ip_cyto["Product_norm"].eq(sample)].index, 50))
            others = ip[ip["Product_norm"].eq(sample)
                        & ip["manual_celltype_annotation_high"].isin(aucell_types[1:])]
            aucell_cells.update(take(others.index, min(50, len(others))))
    for cell_type in CELL_TYPES:
        already = sum(obs.loc[list(chosen), "manual_celltype_annotation_high"].eq(cell_type))
        needed = max(0, 20 - already)
        if needed:
            candidates = obs.index[obs["manual_celltype_annotation_high"].eq(cell_type)].difference(list(chosen))
            take(candidates, needed)
    if len(chosen) > n_cells:
        raise ValueError("Requested cell budget is smaller than the biological sampling quotas")
    # Round-robin sampling distributes additional cells across samples and types.
    remaining = obs.loc[obs.index.difference(list(chosen))]
    pools = []
    for _, group in remaining.groupby(["Product_norm", "manual_celltype_annotation_high"], observed=True, sort=True):
        values = np.array(sorted(group.index), dtype=str)
        rng.shuffle(values)
        pools.append(list(values))
    while len(chosen) < n_cells:
        added = False
        for pool in pools:
            if pool and len(chosen) < n_cells:
                chosen.add(pool.pop())
                added = True
        if not added:
            raise ValueError("The atlas has fewer cells than the requested budget")
    return chosen, dreamlet_cells, aucell_cells


# %% Define demo generation

def build(args):
    if not args.project_dir.is_dir():
        raise FileNotFoundError(
            f"Atlas project directory does not exist: {args.project_dir}. "
            "Set --project-dir or CART_ATLAS_PROJECT_DIR."
        )
    if not args.model_dir.is_dir():
        raise FileNotFoundError(
            f"Published model directory does not exist: {args.model_dir}. "
            "Set --model-dir or CART_ATLAS_MODELS_DIR."
        )
    if not (SMOKE_DIR / "model-smoke.py").is_file():
        raise FileNotFoundError(f"Required repository helper does not exist: {SMOKE_DIR / 'model-smoke.py'}")
    spec = importlib.util.spec_from_file_location("model_smoke", SMOKE_DIR / "model-smoke.py")
    helpers = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(helpers)
    weights, lock = helpers.verified_weights(args.model_dir)
    checkpoint = torch.load(weights, map_location="cpu")
    genes = np.asarray(checkpoint["var_names"], dtype=str)
    if len(genes) != 2000 or len(set(genes)) != 2000:
        raise ValueError("The published checkpoint must define 2,000 unique genes")
    raw_path = locate(args.project_dir, RAW_NAME)
    normalized_path = locate(args.project_dir, NORMALIZED_NAME)
    source = anndata.read_h5ad(raw_path, backed="r")
    normalized = anndata.read_h5ad(normalized_path, backed="r")
    try:
        if not source.obs_names.is_unique or not source.var_names.is_unique:
            raise ValueError("Original atlas identifiers must be unique")
        if not source.obs_names.equals(normalized.obs_names) or not source.var_names.equals(normalized.var_names):
            raise ValueError("Raw and normalized atlas axes do not match exactly")
        if set(genes).difference(source.var_names):
            raise ValueError("Published model genes are absent from original counts; padding is forbidden")
        obs = source.obs[OBS_COLUMNS].copy()
        selected, dreamlet_cells, aucell_cells = select_cells(obs, args.seed, args.n_cells)
        rows = np.flatnonzero(source.obs_names.isin(selected))
        counts = sparse.csr_matrix(source[rows, :].X)
        data = counts.data
        if not np.isfinite(data).all() or (data < 0).any() or not np.equal(data, np.floor(data)).all():
            raise ValueError("Original source contains non-integer or invalid counts")
        if data.max() > np.iinfo(np.int32).max:
            raise ValueError("Counts exceed the supported exact integer representation")
        counts = counts.astype(np.int32)
        obs = obs.iloc[rows].copy()
        obs["demo_role_dreamlet"] = obs.index.isin(dreamlet_cells)
        obs["demo_role_aucell"] = obs.index.isin(aucell_cells)
        var = pd.DataFrame(index=source.var_names.copy())
        var["model_gene_index"] = pd.Series(np.arange(len(genes)), index=genes).reindex(var.index, fill_value=-1).astype(np.int32)
        demo = anndata.AnnData(X=counts.astype(np.float32), obs=obs, var=var)
        demo.layers["counts"] = counts
        for key in ["X_umap", "X_scVI"]:
            demo.obsm[key] = source.obsm[key][rows].astype(np.float32)
        sc.pp.normalize_total(demo, target_sum=10000)
        sc.pp.log1p(demo)
        # Check normalization against the existing normalized original, not an inverse transform.
        original_x = sparse.csr_matrix(normalized[rows, :].X).astype(np.float32)
        difference = demo.X - original_x
        if difference.nnz and np.max(np.abs(difference.data)) > 2e-6:
            raise ValueError("Raw counts do not reproduce the original normalized atlas")
        demo.X = original_x
        manifest = {
            "schema_version": 1, "seed": args.seed, "n_cells": demo.n_obs,
            "n_genes": demo.n_vars, "raw_source": RAW_NAME,
            "normalized_source": NORMALIZED_NAME,
            "raw_source_size_bytes": raw_path.stat().st_size,
            "source_shape": list(source.shape),
            "model_revision": lock["revision"], "model_weights_sha256": lock["sha256"],
            "model_gene_order_sha256": digest_lines(genes),
            "cell_order_sha256": digest_lines(demo.obs_names),
            "gene_order_sha256": digest_lines(demo.var_names),
            "counts_sha256": hashlib.sha256(counts.data.tobytes() + counts.indices.tobytes() + counts.indptr.tobytes()).hexdigest(),
            "counts_nnz": int(counts.nnz),
            "normalization": "Original log1p counts normalized to 10,000 per cell; float32",
            "n_individuals": int(obs["Norm_Patient_Name"].nunique()),
            "n_samples": int(obs["Product_norm"].nunique()),
            "dreamlet_cells": len(dreamlet_cells), "aucell_cells": len(aucell_cells),
            "size_limit_bytes": 90 * 1024 * 1024,
        }
        demo.uns["demo_provenance"] = json.dumps(manifest, sort_keys=True)
        args.output.parent.mkdir(parents=True, exist_ok=True)
        # Replace the old demo only after all content and size checks succeed.
        with tempfile.NamedTemporaryFile(suffix=".h5ad", dir=args.output.parent, delete=False) as temporary:
            temporary_path = Path(temporary.name)
        try:
            demo.write_h5ad(temporary_path, compression="gzip", compression_opts=6)
            size = temporary_path.stat().st_size
            if size >= manifest["size_limit_bytes"]:
                raise ValueError("Demo exceeds 90 MiB; preserve quotas and lower --n-cells")
            manifest["file_size_bytes"] = size
            manifest["file_sha256"] = helpers.sha256_file(temporary_path)
            temporary_path.chmod(0o644)
            os.replace(temporary_path, args.output)
        finally:
            temporary_path.unlink(missing_ok=True)
        args.manifest.parent.mkdir(parents=True, exist_ok=True)
        args.manifest.write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n")
        print("PASS demo-generation " + json.dumps(manifest, sort_keys=True))
    finally:
        source.file.close()
        normalized.file.close()


# %% Generate reduced atlas

if __name__ == "__main__":
    build(args)

# %% End of script
