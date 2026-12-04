"""Minimal end-to-end smoke check (3-5 configs) for D1 single-point & D2 relaxation.

Usage:
    PYTHONPATH=src python3 scripts/smoke_check.py
"""

from __future__ import annotations

import argparse
import os
import sys
import time
from pathlib import Path

os.environ.setdefault("KMP_DUPLICATE_LIB_OK", "TRUE")
os.environ.setdefault("TORCH_FORCE_NO_WEIGHTS_ONLY_LOAD", "1")
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import numpy as np
import yaml
from ase.io import read
from ase.optimize import BFGS

from mof_polar.io.schema import validate_atoms_record
from mof_polar.metrics.singlepoint import compute_singlepoint_record
from mof_polar.models.registry import build_calculator


def main() -> None:
    parser = argparse.ArgumentParser(description="Run D1-D2 minimal smoke check.")
    parser.add_argument("--env", default="configs/env_lock.yaml")
    parser.add_argument("--d1", default="configs/singlepoint.yaml")
    args = parser.parse_args()

    with open(args.env, "r", encoding="utf-8") as f:
        env_cfg = yaml.safe_load(f)
    with open(args.d1, "r", encoding="utf-8") as f:
        d1_cfg = yaml.safe_load(f)

    frames = read(d1_cfg["input_extxyz"], index=":")
    # Pick 1 sample per category up to smoke_limit
    picked = []
    seen_cats = set()
    for a in frames:
        cat = str(a.info.get("category", ""))
        if cat not in seen_cats:
            picked.append(a)
            seen_cats.add(cat)
        if len(picked) >= int(d1_cfg.get("smoke_limit", 5)):
            break

    calc, meta = build_calculator(env_cfg)
    print(f"[OK] Loaded model: {meta['backend']} ({meta['model_id']}) on {meta['device']} [{meta['default_dtype']}]")

    for idx, atoms in enumerate(picked, start=1):
        cid = str(atoms.info["config_id"])
        print(f"[{idx}/{len(picked)}] Evaluating {cid} ({len(atoms)} atoms)...", flush=True)
        errs = validate_atoms_record(
            atoms,
            require_pbc=env_cfg["runtime"]["require_pbc"],
            min_dist_threshold=d1_cfg.get("overlap_threshold_A", 0.75),
        )
        if errs:
            raise ValueError(f"Schema check failed for {cid}: {errs}")

        # Extract reference values before attaching MLIP calculator
        e_ref = None
        f_ref = None
        try:
            e_ref = float(atoms.get_potential_energy())
            f_ref = np.asarray(atoms.get_forces(), dtype=float)
        except Exception:
            pass

        work = atoms.copy()
        work.info.setdefault("charge", 0)
        work.info.setdefault("spin", 1)
        work.info.setdefault("external_field", [0.0, 0.0, 0.0])
        work.calc = calc
        t0 = time.perf_counter()
        e_pred = float(work.get_potential_energy())
        f_pred = np.asarray(work.get_forces(), dtype=float)
        dt = time.perf_counter() - t0

        rec = compute_singlepoint_record(
            config_id=cid,
            system_id=str(atoms.info["system_id"]),
            category=str(atoms.info["category"]),
            sub_type=str(atoms.info.get("sub_type", "")),
            n_atoms=len(atoms),
            is_guest=atoms.arrays["is_guest"].astype(bool),
            e_pred=e_pred,
            f_pred=f_pred,
            e_ref=e_ref,
            f_ref=f_ref,
            wall_time_s=dt,
        )
        print(
            f"[SP] {cid} | cat={rec['category']} | has_ref={rec['has_ref']} | "
            f"f_mae={rec['f_mae_all_eV_A']:.4f} eV/A | time={dt:.2f}s"
            if rec["has_ref"]
            else f"[SP] {cid} | cat={rec['category']} | has_ref=False | e_pred={e_pred:.3f} eV | time={dt:.2f}s"
        )

    # 3-step relaxation smoke test on the first guest-containing config
    guest_frames = [a for a in picked if np.any(a.arrays["is_guest"].astype(bool))]
    if guest_frames:
        rel = guest_frames[0].copy()
        rel.calc = calc
        opt = BFGS(rel, logfile=None)
        opt.run(fmax=0.05, steps=3)
        fmax_end = float(np.max(np.linalg.norm(rel.get_forces(), axis=1)))
        print(f"[RELAX-SMOKE] {guest_frames[0].info['config_id']} | 3 steps ok | fmax={fmax_end:.4f} eV/A")

    print("[PASS] Smoke check completed cleanly.")


if __name__ == "__main__":
    main()



