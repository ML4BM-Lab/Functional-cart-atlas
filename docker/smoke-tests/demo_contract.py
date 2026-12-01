"""Validation checks for Atlas_DEMO.h5ad against its generation manifest."""

import hashlib
import json
from pathlib import Path
import re

import numpy as np
from scipy import sparse

HERE = Path(__file__).resolve().parent


def digest_lines(values):
    return hashlib.sha256(("\n".join(map(str, values)) + "\n").encode()).hexdigest()


def il10_genes():
    source = HERE.parents[1] / "Article/3_Plotting/3.7_Additional_Scripts/AUCell_CD8_IL10_CR.R"
    match = re.search(r"genes_IL10 <- c\((.*?)\n\)", source.read_text(), re.S)
    if match is None:
        raise RuntimeError("Cannot locate the project's IL10 signature")
    return re.findall(r'"([^\"]+)"', match.group(1))


def read_demo_for_r(path):
    """Return validated AnnData with exact doubles for the original R bridges."""
    import anndata
    demo = anndata.read_h5ad(path)
    validate_demo(demo, Path(path))
    demo.layers["counts"] = demo.layers["counts"].astype(np.float64)
    return demo


def validate_demo(demo, path):
    manifest = json.loads((HERE / "demo-manifest.json").read_text())
    lock = json.loads((HERE / "model.lock.json").read_text())
    if not 0 < path.stat().st_size < 90 * 1024 * 1024:
        raise RuntimeError("Demo file size must be greater than 0 and less than 90 MiB")
    file_hash = hashlib.sha256(path.read_bytes()).hexdigest()
    if file_hash != manifest["file_sha256"]:
        raise RuntimeError("Demo checksum differs from the generation manifest")
    if demo.shape != (manifest["n_cells"], manifest["n_genes"]):
        raise RuntimeError("Demo dimensions differ from its provenance")
    if not demo.obs_names.is_unique or not demo.var_names.is_unique:
        raise RuntimeError("Demo identifiers must be unique")
    for axis, expected in [(demo.obs_names, "cell_order_sha256"), (demo.var_names, "gene_order_sha256")]:
        if digest_lines(axis) != manifest[expected]:
            raise RuntimeError("Demo axes differ from the original generated subset")
    counts = demo.layers.get("counts")
    if not sparse.isspmatrix_csr(counts) or counts.shape != demo.shape or counts.dtype != np.int32:
        raise RuntimeError("Demo must contain original int32 CSR counts aligned with X")
    if not np.isfinite(counts.data).all() or (counts.data < 0).any() or counts.nnz == 0:
        raise RuntimeError("Demo counts are invalid")
    counts_hash = hashlib.sha256(counts.data.tobytes() + counts.indices.tobytes() + counts.indptr.tobytes()).hexdigest()
    if counts_hash != manifest["counts_sha256"]:
        raise RuntimeError("Demo counts differ from the preserved original counts")
    if not sparse.issparse(demo.X) or not np.isfinite(demo.X.data).all():
        raise RuntimeError("Demo normalized matrix is invalid or unexpectedly dense")
    if set(il10_genes()).difference(demo.var_names):
        raise RuntimeError("Demo is missing original IL10 signature genes")
    indices = demo.var["model_gene_index"]
    ordered = indices[indices >= 0].sort_values()
    if not np.array_equal(ordered.to_numpy(), np.arange(lock["n_genes"])):
        raise RuntimeError("Demo lacks the complete ordered model vocabulary")
    if digest_lines(ordered.index) != manifest["model_gene_order_sha256"]:
        raise RuntimeError("Model vocabulary order is inconsistent")
    if manifest["model_weights_sha256"] != lock["sha256"] or manifest["model_revision"] != lock["revision"]:
        raise RuntimeError("Demo provenance and model lock disagree")
    for column in ["Product_norm", "orig_ident", "Norm_Patient_Name", "manual_celltype_annotation_high"]:
        if column not in demo.obs or demo.obs[column].isna().any():
            raise RuntimeError("Required metadata is missing: " + column)
    provenance = json.loads(demo.uns["demo_provenance"])
    n_individuals = int(demo.obs["Norm_Patient_Name"].nunique())
    if any(record.get("n_individuals") != n_individuals or "n_patients" in record
           for record in (manifest, provenance)):
        raise RuntimeError("Demo provenance must count patients and healthy donors as n_individuals")
    if demo.obs["manual_celltype_annotation_high"].nunique() != 11:
        raise RuntimeError("Demo must cover all eleven annotated cell types")
    for key, dimensions in [("X_umap", 2), ("X_scVI", 30)]:
        if demo.obsm[key].shape != (demo.n_obs, dimensions) or not np.isfinite(demo.obsm[key]).all():
            raise RuntimeError("Demo embedding is invalid: " + key)
    paired = demo.obs[demo.obs["demo_role_dreamlet"]]
    if len(paired) != 600 or paired["Norm_Patient_Name"].nunique() != 10 or paired["Product_norm"].nunique() != 20:
        raise RuntimeError("Dreamlet sampling must retain ten paired patients and twenty samples")
    if not paired["manual_celltype_annotation_high"].eq("CD8 cytotoxic").all():
        raise RuntimeError("Dreamlet example includes an unexpected cell type")
    if not paired.groupby("Product_norm", observed=True).size().eq(30).all():
        raise RuntimeError("Dreamlet samples must each contain thirty cells")
    if not paired.groupby("Norm_Patient_Name", observed=True)["Time_Point_Ranges"].nunique().eq(2).all():
        raise RuntimeError("Dreamlet patients must have both timepoints")
    aucell = demo.obs[demo.obs["demo_role_aucell"]]
    for response in ["CR", "NR"]:
        group = aucell[aucell["Max_Response"].eq(response)]
        if group["Norm_Patient_Name"].nunique() != 6 or group["Product_norm"].nunique() != 6 or len(group) < 128:
            raise RuntimeError("AUCell requires six independent patients per response")
    if not (aucell["Time_Point_Ranges"].eq("Infusion_Product") & aucell["Stimulated"].eq("NO")
            & aucell["Antigen"].eq("Blood") & aucell["STATUS"].eq("DISEASE")).all():
        raise RuntimeError("AUCell example contains ineligible clinical samples")
    return demo.shape
