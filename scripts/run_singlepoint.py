"""D1 full single-point inference and error-slicing pipeline.

Usage:
    PYTHONPATH=src python3 scripts/run_singlepoint.py --run-id baseline_mace_small
"""

from __future__ import annotations

import argparse
import json
import os
import resource
import sys
import time
from datetime import datetime
from pathlib import Path

os.environ.setdefault("KMP_DUPLICATE_LIB_OK", "TRUE")
os.environ.setdefault("TORCH_FORCE_NO_WEIGHTS_ONLY_LOAD", "1")
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import numpy as np
import pandas as pd
import yaml
from ase.io import read

from mof_polar.io.schema import validate_atoms_record
from mof_polar.metrics.singlepoint import (
    add_relative_energy_errors,
    compute_singlepoint_record,
    summarize_by_category,
)
from mof_polar.models.registry import build_calculator


def main() -> None:
    parser = argparse.ArgumentParser(description="Run D1 single-point baseline evaluation.")
    parser.add_argument("--env", default="configs/env_lock.yaml")
    parser.add_argument("--d1", default="configs/singlepoint.yaml")
    parser.add_argument("--run-id", default=None, help="Optional run identifier")
    args = parser.parse_args()

    with open(args.env, "r", encoding="utf-8") as f:
        env_cfg = yaml.safe_load(f)
    with open(args.d1, "r", encoding="utf-8") as f:
        d1_cfg = yaml.safe_load(f)

    calc, meta = build_calculator(env_cfg)
    run_id = args.run_id or f"{datetime.now().strftime('%Y%m%d_%H%M%S')}_{meta['model_id']}"

    raw_dir = Path(d1_cfg["output_root"]) / "raw" / run_id
    proc_dir = Path(d1_cfg["output_root"]) / "processed" / run_id
    raw_dir.mkdir(parents=True, exist_ok=True)
    proc_dir.mkdir(parents=True, exist_ok=True)

    snapshot = {"run_id": run_id, "env_lock": env_cfg, "d1_config": d1_cfg, "resolved_meta": meta}
    with (raw_dir / "config_snapshot.yaml").open("w", encoding="utf-8") as f:
        yaml.safe_dump(snapshot, f, sort_keys=False)

    frames = read(d1_cfg["input_extxyz"], index=":")
    records = []
    jsonl_path = raw_dir / "predictions.jsonl"

    print(f"[INFO] Running D1 single-point inference on {len(frames)} configs (run_id={run_id})...")
    with jsonl_path.open("w", encoding="utf-8") as jf:
        for idx, atoms in enumerate(frames, start=1):
            cid = str(atoms.info["config_id"])
            errs = validate_atoms_record(
                atoms,
                require_pbc=env_cfg["runtime"]["require_pbc"],
                min_dist_threshold=d1_cfg.get("overlap_threshold_A", 0.75),
            )
            if errs:
                raise ValueError(f"Validation failed for {cid}: {errs}")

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

            mu_pred = None
            if work.calc is not None and hasattr(work.calc, "results"):
                raw_mu = work.calc.results.get("dipole", work.calc.results.get("dipole_moment"))
                if raw_mu is not None:
                    mu_pred = np.asarray(raw_mu, dtype=float).reshape(-1)

            is_guest = atoms.arrays["is_guest"].astype(bool)
            rec = compute_singlepoint_record(
                config_id=cid,
                system_id=str(atoms.info["system_id"]),
                category=str(atoms.info["category"]),
                sub_type=str(atoms.info.get("sub_type", "")),
                n_atoms=len(atoms),
                is_guest=is_guest,
                e_pred=e_pred,
                f_pred=f_pred,
                e_ref=e_ref,
                f_ref=f_ref,
                wall_time_s=dt,
            )
            if mu_pred is not None and len(mu_pred) == 3:
                rec["mu_pred_x"] = float(mu_pred[0])
                rec["mu_pred_y"] = float(mu_pred[1])
                rec["mu_pred_z"] = float(mu_pred[2])
                rec["mu_pred_norm"] = float(np.linalg.norm(mu_pred))
            records.append(rec)

            jf.write(json.dumps({
                "config_id": cid,
                "category": rec["category"],
                "e_pred_eV": e_pred,
                "e_ref_eV": e_ref,
                "mu_pred": mu_pred.tolist() if mu_pred is not None else None,
                "wall_time_s": rec["wall_time_s"],
            }) + "\n")

            if idx % 10 == 0 or idx == len(frames):
                print(f"  Processed {idx}/{len(frames)}...", flush=True)

    df = add_relative_energy_errors(pd.DataFrame(records))
    summary_df = summarize_by_category(df)

    df.to_csv(proc_dir / "singlepoint_metrics.csv", index=False)
    summary_df.to_csv(proc_dir / "slice_summary.csv", index=False)

    peak_rss_mb = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (1024 * 1024)
    print(f"\n[OK] D1 completed. Peak RSS ~ {peak_rss_mb:.1f} MB (macOS bytes->MB)")
    print(f"[OK] Saved -> {proc_dir / 'singlepoint_metrics.csv'}")
    print(f"[OK] Saved -> {proc_dir / 'slice_summary.csv'}")
    if not summary_df.empty:
        print("\n--- D1 Slice Summary ---")
        print(summary_df.to_string(index=False))


if __name__ == "__main__":
    main()
