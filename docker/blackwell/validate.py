#!/usr/bin/env python3
"""External CUDA/model checks; no training, HubModel, or training-data download."""
import argparse
import contextlib
import hashlib
import importlib.metadata
import json
import platform
from pathlib import Path
import sys
import time
import traceback

import numpy as np
import torch


parser = argparse.ArgumentParser()
parser.add_argument("mode", choices=["versions", "cuda", "inference"])
parser.add_argument("--device", choices=["cpu", "cuda:0"], default="cpu")
parser.add_argument("--operation", choices=["pointwise", "reduction", "matmul"])
parser.add_argument("--output", type=Path, required=True)
args = parser.parse_args()
args.output.mkdir(parents=True, exist_ok=True)
report = {"mode": args.mode, "device_requested": args.device, "status": "running"}
started = time.monotonic()


def stage(name):
    report["stage"] = name
    (args.output / "result.json").write_text(json.dumps(report, indent=2) + "\n")
    print("STAGE", name, flush=True)


def metadata():
    packages = {d.metadata["Name"]: d.version for d in importlib.metadata.distributions()}
    return {
        "python": sys.version,
        "python_version": platform.python_version(),
        "platform": platform.platform(),
        "packages": dict(sorted(packages.items(), key=lambda kv: kv[0].lower())),
        "torch_version": torch.__version__,
        "torch_cuda_build": torch.version.cuda,
        "cudnn_version": torch.backends.cudnn.version(),
        "cuda_is_available": torch.cuda.is_available(),
        "cuda_arch_list": torch.cuda.get_arch_list(),
        "gpu_name": torch.cuda.get_device_name(0) if torch.cuda.is_available() else None,
        "gpu_capability": list(torch.cuda.get_device_capability(0)) if torch.cuda.is_available() else None,
    }


def configure():
    torch.set_num_threads(2)
    torch.manual_seed(2504)
    np.random.seed(2504)
    torch.backends.cuda.matmul.allow_tf32 = False
    torch.backends.cudnn.allow_tf32 = False
    torch.backends.cudnn.benchmark = False
    torch.backends.cudnn.deterministic = True
    torch.use_deterministic_algorithms(True)


def cuda_operation():
    report["operation"] = args.operation
    stage("cuda_initialization")
    assert torch.cuda.is_available(), "CUDA is required; CPU fallback is forbidden"
    torch.cuda.set_device(0)
    torch.cuda.reset_peak_memory_stats(0)
    stage("cpu_reference")
    if args.operation == "matmul":
        left = (torch.arange(128 * 128, dtype=torch.float32).reshape(128, 128) % 17) / 17
        right = (torch.arange(128 * 128, dtype=torch.float32).reshape(128, 128) % 13) / 13
        expected = left @ right
    else:
        left = torch.arange(4096, dtype=torch.float32) / 4096
        expected = torch.log1p(left) if args.operation == "pointwise" else left.sum()
    stage("copy_input_to_cuda")
    gpu_left = left.to("cuda:0")
    assert gpu_left.device.type == "cuda"
    if args.operation == "matmul":
        gpu_right = right.to("cuda:0")
    stage("execute_" + args.operation)
    if args.operation == "matmul":
        actual = gpu_left @ gpu_right
    elif args.operation == "pointwise":
        actual = torch.log1p(gpu_left)
    else:
        actual = gpu_left.sum()
    assert actual.device.type == "cuda"
    report["output_device"] = str(actual.device)
    stage("cuda_synchronize")
    torch.cuda.synchronize(0)
    stage("compare_with_cpu")
    values = actual.cpu()
    torch.testing.assert_close(values, expected, rtol=1e-4, atol=1e-5)
    report.update(max_abs_error=float((values - expected).abs().max()),
                  peak_cuda_allocated_bytes=int(torch.cuda.max_memory_allocated(0)),
                  peak_cuda_reserved_bytes=int(torch.cuda.max_memory_reserved(0)))


def tensor_details(value):
    if isinstance(value, torch.Tensor):
        return [{"device": str(value.device), "shape": list(value.shape), "dtype": str(value.dtype)}]
    if isinstance(value, dict):
        return sum((tensor_details(v) for v in value.values()), [])
    if isinstance(value, (tuple, list)):
        return sum((tensor_details(v) for v in value), [])
    return []


def inference():
    stage("import_scvi_anndata_and_existing_smoke_helpers")
    import anndata
    import scvi
    sys.path.insert(0, "/repo/docker/smoke-tests")
    import demo_contract
    import importlib.util
    spec = importlib.util.spec_from_file_location("upstream_model_smoke", "/repo/docker/smoke-tests/model-smoke.py")
    upstream = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(upstream)
    stage("verify_published_weights")
    path, lock = upstream.verified_weights(Path("/model"))
    # This published legacy checkpoint includes pandas/NumPy metadata.
    checkpoint = torch.load(path, map_location="cpu", weights_only=False)
    genes = np.asarray(checkpoint["var_names"], dtype=str)
    assert len(genes) == lock["n_genes"] and len(set(genes)) == len(genes)
    stage("validate_upstream_demo_contract")
    demo_path = Path("/repo/Atlas_DEMO.h5ad")
    demo = anndata.read_h5ad(demo_path)
    demo_contract.validate_demo(demo, demo_path)
    positions = demo.var["model_gene_index"]
    ordered = positions[positions >= 0].sort_values().index.to_numpy(dtype=str)
    assert np.array_equal(genes, ordered), "Checkpoint/demo gene order mismatch"
    assert not set(genes).difference(demo.var_names), "Missing genes; zero padding is forbidden"
    query = demo[:128, genes].copy()
    assert np.array_equal(query.var_names.to_numpy(dtype=str), genes)
    counts = query.layers["counts"].tocsr()
    query_info = {
        "cells": query.n_obs, "genes": query.n_vars, "batch_size": 64,
        "cell_ids": query.obs_names.tolist(), "gene_ids": query.var_names.tolist(),
        "cell_order_sha256": demo_contract.digest_lines(query.obs_names),
        "gene_order_sha256": demo_contract.digest_lines(query.var_names),
        "counts_sha256": hashlib.sha256(counts.data.tobytes() + counts.indices.tobytes() + counts.indptr.tobytes()).hexdigest(),
        "weights_sha256": lock["sha256"], "model_revision": lock["revision"],
        "metadata_sha256": hashlib.sha256(query.obs[["Product_norm", "orig_ident"]].astype(str).to_csv().encode()).hexdigest(),
    }
    (args.output / "query.json").write_text(json.dumps(query_info, indent=2) + "\n")
    report["query"] = {k: v for k, v in query_info.items() if k not in ["cell_ids", "gene_ids"]}
    scvi.settings.seed = 2504
    on_gpu = args.device.startswith("cuda")
    if on_gpu:
        assert torch.cuda.is_available(), "CUDA is required; CPU fallback is forbidden"
        torch.cuda.set_device(0)
        torch.cuda.reset_peak_memory_stats(0)
    version = importlib.metadata.version("scvi-tools")
    if version == "0.20.3":
        load_kwargs = {"use_gpu": 0 if on_gpu else False}
    elif version == "1.3.3":
        # SCVI 1.3.3 forwards this value to Lightning's `devices` argument:
        # a scalar is a device count, while [0] selects GPU index zero.
        load_kwargs = {"accelerator": "gpu", "device": [0]} if on_gpu else {"accelerator": "cpu", "device": 1}
    else:
        raise RuntimeError("Unexpected scvi-tools version: " + version)
    report["load_kwargs"] = load_kwargs
    stage("SCVI_load_" + args.device)
    model = scvi.model.SCVI.load("/model", adata=query, **load_kwargs)
    assert model.is_trained, "Checkpoint is not trained"
    model.module.eval()
    parameter_devices = sorted({str(p.device) for p in model.module.parameters()})
    report["parameter_devices"] = parameter_devices
    assert parameter_devices == [args.device], "Unexpected parameter devices; CPU fallback is forbidden"
    encoder_calls = []

    def pre_hook(module, inputs):
        info = tensor_details(inputs)
        encoder_calls.append(info)
        report["encoder_input_batches"] = encoder_calls
        assert info and all(t["device"] == args.device for t in info), "Encoder input device mismatch"

    handle = model.module.z_encoder.register_forward_pre_hook(pre_hook)
    stage("get_latent_representation_" + args.device)
    activities = [torch.profiler.ProfilerActivity.CPU]
    if on_gpu:
        activities.append(torch.profiler.ProfilerActivity.CUDA)
    with torch.profiler.profile(activities=activities) as profiler:
        with torch.inference_mode():
            latent = model.get_latent_representation(give_mean=True, batch_size=64)
        if on_gpu:
            torch.cuda.synchronize(0)
    handle.remove()
    assert len(encoder_calls) == 2, "Expected two real encoder batches"
    assert latent.shape == (128, lock["n_latent"]) and np.isfinite(latent).all()
    assert np.any(np.ptp(latent, axis=0) > 0), "Constant embedding"
    cuda_events = [e for e in profiler.events() if str(e.device_type).endswith("CUDA")]
    kernels = [e for e in cuda_events if not any(s in e.name.lower() for s in ["memcpy", "memset"])]
    report["cuda_event_count"] = len(cuda_events)
    report["cuda_kernel_count"] = len(kernels)
    report["cuda_kernel_names"] = sorted({e.name for e in kernels})
    if on_gpu:
        assert kernels, "No CUDA kernel execution observed in the inference profiler"
        report["peak_cuda_allocated_bytes"] = int(torch.cuda.max_memory_allocated(0))
        report["peak_cuda_reserved_bytes"] = int(torch.cuda.max_memory_reserved(0))
    else:
        assert not cuda_events, "CPU reference unexpectedly used CUDA"
    profiler.export_chrome_trace(str(args.output / "inference-trace.json"))
    np.save(args.output / "latent.npy", latent)
    report["latent"] = {"shape": list(latent.shape), "dtype": str(latent.dtype),
                        "min": float(latent.min()), "max": float(latent.max()),
                        "sha256": hashlib.sha256(latent.tobytes()).hexdigest()}


try:
    stage("versions")
    report["versions"] = metadata()
    configure()
    if args.mode == "cuda":
        cuda_operation()
    elif args.mode == "inference":
        inference()
    report["status"] = "pass"
except Exception as exc:
    report["status"] = "fail"
    report["error_type"] = type(exc).__name__
    report["error"] = str(exc)
    report["traceback"] = traceback.format_exc()
    traceback.print_exc()
finally:
    report["wall_seconds"] = time.monotonic() - started
    (args.output / "result.json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps({k: report[k] for k in ["mode", "status", "stage", "wall_seconds"]}, sort_keys=True), flush=True)
sys.exit(0 if report["status"] == "pass" else 1)
