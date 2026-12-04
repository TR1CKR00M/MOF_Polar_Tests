"""D2 representative structure relaxation and outlier identification pipeline.

Usage:
    PYTHONPATH=src python3 scripts/run_relaxation.py --run-id baseline_mace_small
"""

from __future__ import annotations

import argparse
import os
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
from ase.optimize import BFGS, FIRE, LBFGS

from mof_polar.io.schema import detect_guest_molecules, min_host_guest_distance, min_interatomic_distance
from mof_polar.metrics.relaxation import axis_shift_deg, compute_pbc_rmsd, guest_principal_axis
from mof_polar.models.registry import build_calculator

OPTIMIZERS = {"BFGS": BFGS, "LBFGS": LBFGS, "FIRE": FIRE}


def main() -> None:
    parser = argparse.ArgumentParser(description="Run D2 representative structure relaxations.")
    parser.add_argument("--env", default="configs/env_lock.yaml")
    parser.add_argument("--d2", default="configs/relaxation.yaml")
    parser.add_argument("--run-id", default=None, help="Match D1 run_id to combine outputs")
    parser.add_argument(
        "--config-ids",
        nargs="+",
        default=None,
        help="Optional list of specific config_ids to relax",
    )
    parser.add_argument(
        "--resume",
        action="store_true",
        help="Skip config_ids already present in relaxation_metrics.csv and merge results",
    )
    args = parser.parse_args()

    with open(args.env, "r", encoding="utf-8") as f:
        env_cfg = yaml.safe_load(f)
    with open(args.d2, "r", encoding="utf-8") as f:
        d2_cfg = yaml.safe_load(f)

    calc, meta = build_calculator(env_cfg)
    run_id = args.run_id or f"{datetime.now().strftime('%Y%m%d_%H%M%S')}_{meta['model_id']}"

    raw_dir = Path(d2_cfg["output_root"]) / "raw" / run_id
    traj_dir = raw_dir / "relax_trajs"
    proc_dir = Path(d2_cfg["output_root"]) / "processed" / run_id
    traj_dir.mkdir(parents=True, exist_ok=True)
    proc_dir.mkdir(parents=True, exist_ok=True)

    with (raw_dir / "d2_config_snapshot.yaml").open("w", encoding="utf-8") as f:
        yaml.safe_dump({"run_id": run_id, "d2_config": d2_cfg, "resolved_meta": meta}, f, sort_keys=False)

    frames = read(d2_cfg["input_extxyz"], index=":")
    if args.config_ids:
        wanted = set(args.config_ids)
        selected = [a for a in frames if str(a.info.get("config_id")) in wanted]
    elif d2_cfg.get("only_d2_candidates", True):
        selected = [a for a in frames if bool(a.info.get("d2_relax_candidate", False))]
    else:
        selected = frames

    rel_out_path = proc_dir / "relaxation_metrics.csv"
    existing_df = pd.DataFrame()
    done_ids: set[str] = set()
    if args.resume and rel_out_path.exists():
        existing_df = pd.read_csv(rel_out_path)
        done_ids = set(existing_df["config_id"].astype(str))
        selected = [a for a in selected if str(a.info.get("config_id")) not in done_ids]
        print(f"[INFO] Resuming: skipping {len(done_ids)} completed configs, {len(selected)} remaining.")

    rel_cfg = d2_cfg["relaxation"]
    opt_cls = OPTIMIZERS[rel_cfg["optimizer"]]
    fmax_thresh = float(rel_cfg["fmax_eV_A"])
    max_steps = int(rel_cfg["max_steps"])
    overlap_thresh = float(rel_cfg.get("overlap_threshold_A", 0.75))

    print(f"[INFO] Running D2 relaxation on {len(selected)} representative configs (run_id={run_id})...")
    rows = []

    for idx, init_atoms in enumerate(selected, start=1):
        cid = str(init_atoms.info["config_id"])
        is_guest = init_atoms.arrays["is_guest"].astype(bool)
        _, _, guest_groups = detect_guest_molecules(init_atoms)
        primary_guest = guest_groups[0] if guest_groups else []

        work = init_atoms.copy()
        work.info.setdefault("charge", 0)
        work.info.setdefault("spin", 1)
        work.info.setdefault("external_field", [0.0, 0.0, 0.0])
        work.calc = calc
        traj_path = traj_dir / f"{cid}.traj"

        print(f"  [{idx}/{len(selected)}] Initializing {cid} ({len(work)} atoms)...", flush=True)
        e_init = float(work.get_potential_energy())
        d_init = min_host_guest_distance(work, is_guest)
        axis_init = guest_principal_axis(work, primary_guest) if primary_guest else None

        opt = opt_cls(work, trajectory=str(traj_path), logfile="-")
        t0 = time.perf_counter()
        converged = False
        err_msg = ""
        try:
            converged = bool(opt.run(fmax=fmax_thresh, steps=max_steps))
        except Exception as exc:
            err_msg = str(exc)
        dt = time.perf_counter() - t0

        e_final = float(work.get_potential_energy()) if not err_msg else float("nan")
        f_final = np.asarray(work.get_forces(), dtype=float) if not err_msg else None
        fmax_final = float(np.max(np.linalg.norm(f_final, axis=1))) if f_final is not None else float("nan")
        min_d_any = min_interatomic_distance(work)
        d_final = min_host_guest_distance(work, is_guest)

        if err_msg or min_d_any < overlap_thresh:
            status = "diverged_overlap"
        elif converged:
            status = "converged"
        else:
            status = "max_steps_reached"

        rmsd_all = compute_pbc_rmsd(work, init_atoms)
        rmsd_guest = compute_pbc_rmsd(work, init_atoms, mask=is_guest)
        axis_final = guest_principal_axis(work, primary_guest) if primary_guest else None
        rot_shift_deg = axis_shift_deg(axis_init, axis_final)

        rows.append({
            "config_id": cid,
            "system_id": str(init_atoms.info["system_id"]),
            "category": str(init_atoms.info["category"]),
            "sub_type": str(init_atoms.info.get("sub_type", "")),
            "status": status,
            "steps": int(opt.nsteps),
            "fmax_final_eV_A": round(fmax_final, 5) if np.isfinite(fmax_final) else np.nan,
            "delta_e_relax_eV": round(e_final - e_init, 5) if np.isfinite(e_final) else np.nan,
            "rmsd_all_A": round(rmsd_all, 4),
            "rmsd_guest_A": round(rmsd_guest, 4) if np.isfinite(rmsd_guest) else np.nan,
            "guest_rot_deg": round(rot_shift_deg, 2) if np.isfinite(rot_shift_deg) else np.nan,
            "d_hg_init_A": round(d_init, 3),
            "d_hg_final_A": round(d_final, 3),
            "min_dist_final_A": round(min_d_any, 3),
            "wall_time_s": round(dt, 2),
            "error": err_msg,
        })
        print(
            f"  [{idx}/{len(selected)}] {cid} | {status} | steps={opt.nsteps} | "
            f"rmsd_guest={rmsd_guest:.3f} A | rot={rot_shift_deg:.1f} deg | {dt:.1f}s",
            flush=True,
        )

    rel_df = pd.DataFrame(rows)
    if not existing_df.empty:
        rel_df = pd.concat([existing_df, rel_df], ignore_index=True).drop_duplicates(
            subset=["config_id"], keep="last"
        )
    rel_df.to_csv(rel_out_path, index=False)
    print(f"\n[OK] Saved relaxation metrics -> {rel_out_path}")

    # Identify Top-K outliers combining D1 force RMSE (if present) and D2 relaxation deviation
    top_k = int(d2_cfg.get("outliers", {}).get("top_k", 5))
    sp_path = proc_dir / "singlepoint_metrics.csv"
    if sp_path.exists():
        sp_df = pd.read_csv(sp_path)
        merged = pd.merge(
            sp_df,
            rel_df[["config_id", "status", "steps", "rmsd_all_A", "rmsd_guest_A", "guest_rot_deg"]],
            on="config_id",
            how="left",
        )
        merged["outlier_score"] = (
            merged["f_rmse_all_eV_A"].fillna(0.0)
            + 0.25 * merged["rmsd_guest_A"].fillna(0.0)
            + np.where(merged["status"].fillna("converged") != "converged", 1.0, 0.0)
        )
        outliers = merged.sort_values("outlier_score", ascending=False).head(top_k)
    else:
        outliers = rel_df.sort_values("rmsd_guest_A", ascending=False).head(top_k)

    outliers.to_csv(proc_dir / "outliers.csv", index=False)
    print(f"[OK] Saved Top-{top_k} outliers -> {proc_dir / 'outliers.csv'}")


if __name__ == "__main__":
    main()
