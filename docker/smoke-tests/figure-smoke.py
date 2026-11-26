#!/usr/bin/env python3
"""Execute the project's Figure 1D on temporary inputs derived from the demo."""

import argparse
import json
import os
from pathlib import Path
import runpy
import sys
import tempfile

os.environ["MPLBACKEND"] = "Agg"
import anndata
import matplotlib
matplotlib.use("Agg")
from matplotlib.figure import Figure
import matplotlib.pyplot as plt
import numpy as np
from PIL import Image

from demo_contract import validate_demo


def main(args):
    demo = anndata.read_h5ad(args.demo)
    validate_demo(demo, args.demo)
    output_dir = args.output_dir.resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    png_path = output_dir / "figure-1d-demo.png"
    pdf_path = output_dir / "figure-1d-demo.pdf"
    original_savefig = Figure.savefig
    saved = []

    def save_figure(figure, filename, *positional, **kwargs):
        result = original_savefig(figure, filename, *positional, **kwargs)
        if str(filename).endswith("umapFigura1D.pdf"):
            pdf_path.write_bytes(Path(filename).read_bytes())
            original_savefig(figure, png_path, dpi=150, bbox_inches="tight")
            saved.append(str(filename))
        return result

    with tempfile.TemporaryDirectory(prefix="cart-atlas-figure-") as temporary:
        project = Path(temporary)
        inputs = project / "Input"
        inputs.mkdir()
        raw = demo.copy()
        raw.X = raw.layers["counts"].copy()
        raw.write_h5ad(inputs / "Python_scVI_adata_big_V4_state4.h5ad", compression="gzip")
        (inputs / "Python_scVI_adata_big_V4_state4_Normalized.h5ad").symlink_to(args.demo.resolve())
        script = Path(__file__).resolve().parents[2] / "Article/3_Plotting/3.1_Figure_1/1D.py"
        old_argv = sys.argv
        try:
            Figure.savefig = save_figure
            sys.argv = [str(script), "--project-dir", str(project)]
            runpy.run_path(str(script), run_name="__main__")
        finally:
            Figure.savefig = original_savefig
            sys.argv = old_argv
            plt.close("all")
    if len(saved) != 1:
        raise RuntimeError("The original Figure 1D script did not save its expected panel")
    payload = pdf_path.read_bytes()
    if len(payload) < 1000 or not payload.startswith(b"%PDF-") or b"%%EOF" not in payload[-1024:]:
        raise RuntimeError("The regenerated PDF is incomplete")
    with Image.open(png_path) as image:
        image.verify()
    with Image.open(png_path) as image:
        pixels = np.asarray(image.convert("RGB"))
        if min(image.size) < 300 or pixels.std() < 1 or len(np.unique(pixels.reshape(-1, 3), axis=0)) < 20:
            raise RuntimeError("The regenerated figure is empty or has invalid dimensions")
        dimensions = list(image.size)
    result = {"script": "Article/3_Plotting/3.1_Figure_1/1D.py", "cells": demo.n_obs,
              "cell_types": 11, "png_dimensions": dimensions,
              "pdf_bytes": pdf_path.stat().st_size, "png_bytes": png_path.stat().st_size,
              "embedding": "Original atlas UMAP coordinates; no integration or layout refit"}
    (output_dir / "figure-result.json").write_text(json.dumps(result, indent=2) + "\n")
    print("PASS figure-regeneration " + json.dumps(result, sort_keys=True))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("demo", type=Path)
    parser.add_argument("--output-dir", type=Path, default=Path("/tmp/cart-atlas-smoke"))
    main(parser.parse_args())
