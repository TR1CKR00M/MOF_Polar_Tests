"""Baseline MLIP calculator registry and environment locking utilities."""

from __future__ import annotations

import hashlib
import platform
from pathlib import Path
from typing import Any

import numpy as np
import torch
from ase.calculators.calculator import Calculator


def resolve_device(requested: str = "auto") -> str:
    """Resolve compute device; skip MPS on 'auto' because MACE/D3 uses float64 ops."""
    if requested != "auto":
        return requested
    if torch.cuda.is_available():
        return "cuda"
    if hasattr(torch.backends, "mps") and torch.backends.mps.is_available():
        print("[INFO] MPS detected, but 'auto' selects CPU to avoid MACE/D3 float64 MPS errors.")
    return "cpu"


def sha256_file(path: str | Path | None) -> str | None:
    """Compute SHA256 hex digest for a local model checkpoint if present."""
    if not path:
        return None
    p = Path(path)
    if not p.is_file():
        return None
    h = hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def build_calculator(env_cfg: dict[str, Any]) -> tuple[Calculator, dict[str, Any]]:
    """Instantiate an ASE Calculator and return locked environment metadata."""
    model_cfg = env_cfg["model"]
    runtime_cfg = env_cfg.get("runtime", {})
    seed = int(runtime_cfg.get("seed", 42))
    np.random.seed(seed)
    torch.manual_seed(seed)

    backend = model_cfg["backend"]
    model_id = model_cfg.get("model_id", "small")
    local_path = model_cfg.get("local_weights_path")
    dtype = model_cfg.get("default_dtype", "float32")
    device = resolve_device(model_cfg.get("device", "auto"))

    # MACE on Apple MPS does not support float64 cleanly in all ops; warn and clamp if needed
    if device == "mps" and dtype == "float64":
        print("[WARN] MPS does not fully support float64; falling back to float32.")
        dtype = "float32"

    weights_hash = sha256_file(local_path)
    pkg_version = "unknown"

    if backend == "mace_mp":
        import mace
        from mace.calculators import mace_mp

        pkg_version = getattr(mace, "__version__", "unknown")
        calc = mace_mp(
            model=local_path or model_id,
            dispersion=bool(model_cfg.get("dispersion", True)),
            default_dtype=dtype,
            device=device,
        )
    elif backend == "mace_polar":
        import inspect

        import mace
        from graph_longrange.features import GTOElectrostaticFeatures
        from mace.calculators import mace_polar

        # Compatibility shims: mace 0.3.16 passes retired kwargs to graph_longrange 0.4.4
        pg_sig = inspect.signature(GTOElectrostaticFeatures.precompute_geometry).parameters
        if "force_pbc_evaluator" not in pg_sig:
            _orig_precompute = GTOElectrostaticFeatures.precompute_geometry

            def _patched_precompute(self, *args, **kwargs):
                filtered = {k: v for k, v in kwargs.items() if k in pg_sig}
                return _orig_precompute(self, *args, **filtered)

            GTOElectrostaticFeatures.precompute_geometry = _patched_precompute

        fd_sig = inspect.signature(GTOElectrostaticFeatures.forward_dynamic).parameters
        if "pbc" not in fd_sig:
            _orig_fd = GTOElectrostaticFeatures.forward_dynamic

            def _patched_fd(self, *args, **kwargs):
                filtered = {k: v for k, v in kwargs.items() if k in fd_sig}
                return _orig_fd(self, *args, **filtered)

            GTOElectrostaticFeatures.forward_dynamic = _patched_fd

        pkg_version = getattr(mace, "__version__", "unknown")
        calc = mace_polar(
            model=local_path or model_id,
            default_dtype=dtype,
            device=device,
        )
        # Re-bind graph_longrange 0.4.4 dynamic dispatch attributes missing from pickled checkpoints
        for m in getattr(calc, "models", []):
            for sub in m.modules():
                if hasattr(sub, "set_pbc_handling") and (
                    not hasattr(sub, "pbc_handling") or not hasattr(sub, "_precompute_geometry_impl")
                ):
                    sub.set_pbc_handling("auto")
    elif backend == "mace_local":
        import mace
        from mace.calculators import MACECalculator

        if not local_path:
            raise ValueError("mace_local backend requires 'local_weights_path'.")
        pkg_version = getattr(mace, "__version__", "unknown")
        calc = MACECalculator(model_paths=local_path, default_dtype=dtype, device=device)
    elif backend == "fairchem":
        import fairchem
        from fairchem.core import FAIRChemCalculator, pretrained_mlip

        pkg_version = getattr(fairchem, "__version__", "unknown")
        if local_path:
            predictor = pretrained_mlip.load_predict_unit(local_path, device=device)
        else:
            predictor = pretrained_mlip.get_predict_unit(model_id, device=device)
        calc = FAIRChemCalculator(predictor, task_name=model_cfg.get("task_name", "odac"))
    elif backend == "aimnet2":
        import aimnet
        from aimnet.calculators import AIMNet2ASE

        pkg_version = getattr(aimnet, "__version__", "unknown")
        calc = AIMNet2ASE(model_id or "aimnet2")
    else:
        raise ValueError(
            f"Unsupported backend '{backend}'. Expected mace_mp, mace_polar, mace_local, fairchem, or aimnet2."
        )

    meta = {
        "backend": backend,
        "model_id": model_id,
        "local_weights_path": local_path,
        "weights_sha256": weights_hash,
        "default_dtype": dtype,
        "device": device,
        "seed": seed,
        "torch_version": str(torch.__version__),
        "backend_version": str(pkg_version),
        "platform": str(platform.platform()),
    }
    return calc, meta
