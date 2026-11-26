#!/usr/bin/env python3
"""Download only pinned weights, or apply the published model without a network."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import tempfile
import time
import urllib.request

LOCK_PATH = Path(__file__).with_name("model.lock.json")


def sha256_file(path):
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def verified_weights(directory):
    lock = json.loads(LOCK_PATH.read_text())
    path = directory / lock["filename"]
    if path.stat().st_size != lock["size_bytes"] or sha256_file(path) != lock["sha256"]:
        raise RuntimeError("Published model weights do not match model.lock.json")
    return path, lock


def download_weights(directory):
    """Fetch one immutable file; never invoke HubModel or download training data."""
    lock = json.loads(LOCK_PATH.read_text())
    directory.mkdir(parents=True, exist_ok=True)
    target = directory / lock["filename"]
    if target.exists():
        verified_weights(directory)
        return
    url = "https://huggingface.co/{}/resolve/{}/{}".format(
        lock["repository"], lock["revision"], lock["filename"]
    )
    for attempt in range(3):
        temporary = None
        try:
            request = urllib.request.Request(url, headers={"User-Agent": "cart-atlas-smoke"})
            with tempfile.NamedTemporaryFile(dir=directory, delete=False) as output:
                temporary = Path(output.name)
                with urllib.request.urlopen(request, timeout=60) as response:
                    total = 0
                    while True:
                        block = response.read(1024 * 1024)
                        if not block:
                            break
                        total += len(block)
                        if total > lock["size_bytes"]:
                            raise RuntimeError("Model download exceeds the locked file size")
                        output.write(block)
            if temporary.stat().st_size != lock["size_bytes"] or sha256_file(temporary) != lock["sha256"]:
                raise RuntimeError("Downloaded model does not match its locked checksum")
            os.replace(temporary, target)
            break
        except Exception:
            if temporary is not None:
                temporary.unlink(missing_ok=True)
            if attempt == 2:
                raise
            time.sleep(2)
    print("PASS model-download bytes={} sha256={}".format(lock["size_bytes"], lock["sha256"]))


def apply_model(demo_path, directory, output_dir):
    import importlib.metadata
    import anndata
    import numpy as np
    import scvi
    import torch
    from demo_contract import validate_demo

    path, lock = verified_weights(directory)
    if importlib.metadata.version("scvi-tools") != lock["scvi_tools_version"]:
        raise RuntimeError("The published model must run in the original Margaret environment")
    checkpoint = torch.load(path, map_location="cpu")
    genes = np.asarray(checkpoint["var_names"], dtype=str)
    if len(genes) != lock["n_genes"] or len(set(genes)) != len(genes):
        raise RuntimeError("Invalid model gene vocabulary")
    demo = anndata.read_h5ad(demo_path)
    validate_demo(demo, demo_path)
    # Compare the stored ordered vocabulary independently of subsetting AnnData.
    positions = demo.var["model_gene_index"]
    ordered = positions[positions >= 0].sort_values().index.to_numpy(dtype=str)
    if not np.array_equal(genes, ordered):
        raise RuntimeError("Demo and published checkpoint have different ordered gene vocabularies")
    missing = set(genes).difference(demo.var_names)
    if missing:
        raise RuntimeError("Required genes are absent; zero padding is not permitted")
    query = demo[:128, genes].copy()
    # SCVI.load transfers the saved category mappings and setup to this AnnData.
    # It needs counts, Product_norm and orig_ident, not the training AnnData.
    scvi.settings.seed = 2504
    torch.set_num_threads(2)
    model = scvi.model.SCVI.load(str(directory), adata=query, use_gpu=False)
    if not model.is_trained:
        raise RuntimeError("Published checkpoint is not marked as trained")
    latent = model.get_latent_representation(batch_size=64)
    if latent.shape != (128, lock["n_latent"]) or not np.isfinite(latent).all():
        raise RuntimeError("Published model returned an invalid latent representation")
    if not np.any(np.ptp(latent, axis=0) > 0):
        raise RuntimeError("Published model returned constant embeddings")
    output_dir.mkdir(parents=True, exist_ok=True)
    np.save(output_dir / "published-model-latent.npy", latent)
    result = {"cells": 128, "genes": len(genes), "latent_dimensions": latent.shape[1],
              "revision": lock["revision"], "weights_sha256": lock["sha256"], "device": "cpu"}
    (output_dir / "model-result.json").write_text(json.dumps(result, indent=2) + "\n")
    print("PASS model-inference " + json.dumps(result, sort_keys=True))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--model-dir", type=Path, required=True)
    parser.add_argument("--download-only", action="store_true")
    parser.add_argument("--demo", type=Path)
    parser.add_argument("--output-dir", type=Path, default=Path("/tmp/cart-atlas-smoke"))
    args = parser.parse_args()
    if args.download_only:
        download_weights(args.model_dir)
    else:
        if args.demo is None:
            parser.error("--demo is required for inference")
        apply_model(args.demo, args.model_dir, args.output_dir)
