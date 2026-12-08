"""600 K Langevin NVT MD runner for MOF-polar-guest diagnostics.

Usage:
    PYTHONPATH=src python3 scripts/run_md.py --env configs/env_mpa_0.yaml --md configs/md.yaml --run-id mace_mpa_0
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
import torch
import yaml
from ase import units
from ase.io import Trajectory, read
from ase.md.langevin import Langevin
from ase.md.velocitydistribution import MaxwellBoltzmannDistribution

from mof_polar.io.schema import detect_guest_molecules, min_interatomic_distance
from mof_polar.metrics.md import check_md_stopping, compute_host_guest_rdf_and_coord
from mof_polar.metrics.relaxation import compute_pbc_rmsd
from mof_polar.models.registry import build_calculator


def main() -> None:
    parser = argparse.ArgumentParser(description="Run 600 K Langevin NVT MD on MOF-guest configs.")
    parser.add_argument("--env", default="configs/env_lock.yaml")
    parser.add_argument("--md", default="configs/md.yaml")
    parser.add_argument("--run-id", default=None)
    parser.add_argument("--device", default=None, help="Override device in env yaml (e.g., auto, cuda, cpu)")
    parser.add_argument("--config-ids", nargs="+", default=None, help="Override config_ids in md.yaml")
    parser.add_argument("--n-steps", type=int, default=None, help="Override total MD steps")
    args = parser.parse_args()

    with open(args.env, "r", encoding="utf-8") as f:
        env_cfg = yaml.safe_load(f)
    with open(args.md, "r", encoding="utf-8") as f:
        md_cfg = yaml.safe_load(f)

    if args.device:
        env_cfg["model"]["device"] = args.device

    md_params = md_cfg["md"]
    md_seed = int(md_params["seed"])
    np.random.seed(md_seed)
    torch.manual_seed(md_seed)
    rng = np.random.default_rng(md_seed)

    calc, meta = build_calculator(env_cfg)
    run_id = args.run_id or f"{datetime.now().strftime('%Y%m%d_%H%M%S')}_{meta['model_id']}"

    raw_dir = Path(md_cfg["output_root"]) / "raw" / run_id
    proc_dir = Path(md_cfg["output_root"]) / "processed" / run_id
    raw_dir.mkdir(parents=True, exist_ok=True)
    proc_dir.mkdir(parents=True, exist_ok=True)

    with (raw_dir / "md_config_snapshot.yaml").open("w", encoding="utf-8") as f:
        yaml.safe_dump({"run_id": run_id, "md_config": md_cfg, "resolved_meta": meta}, f, sort_keys=False)

    frames = read(md_cfg["input_extxyz"], index=":")
    wanted = set(args.config_ids or md_cfg["config_ids"])
    selected = [a for a in frames if str(a.info.get("config_id")) in wanted]
    if not selected:
        raise ValueError(f"No matching config_ids found for {sorted(wanted)} in {md_cfg['input_extxyz']}")

    temp_K = float(md_params["temperature_K"])
    dt_fs = float(md_params["timestep_fs"])
    n_steps = int(args.n_steps or md_params["n_steps"])
    friction = float(md_params["friction_per_fs"])
    log_interval = int(md_params["log_interval"])
    traj_interval = int(md_params["traj_interval"])

    stop_cfg = md_cfg.get("stopping", {})
    min_dist_thresh = float(stop_cfg.get("min_interatomic_dist_A", 0.75))
    max_h_bond = float(stop_cfg.get("max_h_covalent_A", 1.45))
    max_temp_K = float(stop_cfg.get("max_temperature_K", 1500.0))
    coord_cutoff = float(md_cfg.get("analysis", {}).get("hg_coord_cutoff_A", 3.5))

    summary_rows = []
    for init_atoms in selected:
        cid = str(init_atoms.info["config_id"])
        is_guest = init_atoms.arrays["is_guest"].astype(bool)
        host_mask = ~is_guest
        _, _, _ = detect_guest_molecules(init_atoms)

        work = init_atoms.copy()
        work.info = {
            k: (v.tolist() if isinstance(v, np.ndarray) else v)
            for k, v in work.info.items()
        }
        work.info.setdefault("charge", 0)
        work.info.setdefault("spin", 1)
        work.info.setdefault("external_field", [0.0, 0.0, 0.0])
        work.calc = calc

        MaxwellBoltzmannDistribution(work, temperature_K=temp_K, rng=rng)
        dyn = Langevin(
            work,
            timestep=dt_fs * units.fs,
            temperature_K=temp_K,
            friction=friction / units.fs,
            rng=rng,
        )

        traj_path = raw_dir / f"md_{cid}.traj"
        thermo_path = raw_dir / f"md_{cid}_thermo.csv"
        traj = Trajectory(str(traj_path), "w", work)

        thermo_rows = []
        stop_reason = "completed"
        t_start = time.perf_counter()

        def _record_step(step_idx: int) -> tuple[bool, str]:
            epot = float(work.get_potential_energy())
            ekin = float(work.get_kinetic_energy())
            inst_T = float(work.get_temperature())
            try:
                stress = work.get_stress(voigt=True)
                press_gpa = -float(np.mean(stress[:3])) / units.GPa
            except Exception:
                press_gpa = float("nan")
            host_rmsd = compute_pbc_rmsd(work, init_atoms, mask=host_mask)
            min_d = min_interatomic_distance(work)
            _, _, hg_coord = compute_host_guest_rdf_and_coord(
                work, is_guest=is_guest, coord_cutoff=coord_cutoff
            )
            elapsed = time.perf_counter() - t_start
            thermo_rows.append({
                "step": step_idx,
                "time_ps": round(step_idx * dt_fs / 1000.0, 4),
                "temp_K": round(inst_T, 2),
                "epot_eV": round(epot, 6),
                "ekin_eV": round(ekin, 6),
                "etot_eV": round(epot + ekin, 6),
                "pressure_GPa": round(press_gpa, 5) if np.isfinite(press_gpa) else np.nan,
                "host_rmsd_A": round(host_rmsd, 4),
                "min_dist_A": round(min_d, 4),
                "hg_coord": round(hg_coord, 4),
                "wall_time_s": round(elapsed, 2),
            })
            return check_md_stopping(
                work,
                temp_K=inst_T,
                min_dist_thresh=min_dist_thresh,
                max_h_covalent_A=max_h_bond,
                max_temp_K=max_temp_K,
            )

        print(
            f"[INFO] Running 600 K MD on {cid} ({len(work)} atoms, {n_steps} steps, "
            f"seed={md_seed}, device={meta['device']})...",
            flush=True,
        )
        traj.write(work)
        should_stop, reason = _record_step(0)

        cur_step = 0
        while cur_step < n_steps and not should_stop:
            chunk = min(log_interval, n_steps - cur_step)
            try:
                dyn.run(chunk)
                cur_step += chunk
                if cur_step % traj_interval == 0 or cur_step == n_steps:
                    traj.write(work)
                should_stop, reason = _record_step(cur_step)
                if should_stop:
                    stop_reason = reason
                    print(f"  [STOP] {cid} stopped at step={cur_step} ({reason})", flush=True)
                    break
            except Exception as exc:
                stop_reason = f"exception:{type(exc).__name__}"
                print(f"  [ERROR] {cid} failed at step={cur_step}: {exc}", flush=True)
                break

            if cur_step % max(log_interval * 4, 200) == 0 or cur_step == n_steps:
                last = thermo_rows[-1]
                print(
                    f"  step={cur_step}/{n_steps} ({last['time_ps']:.2f} ps) | "
                    f"T={last['temp_K']:.1f} K | P={last['pressure_GPa']:.3f} GPa | "
                    f"host_rmsd={last['host_rmsd_A']:.3f} A | {last['wall_time_s']:.1f}s",
                    flush=True,
                )

        traj.close()
        thermo_df = pd.DataFrame(thermo_rows)
        thermo_df.to_csv(thermo_path, index=False)

        summary_rows.append({
            "run_id": run_id,
            "config_id": cid,
            "n_atoms": len(work),
            "target_ps": round(n_steps * dt_fs / 1000.0, 4),
            "survived_ps": round(cur_step * dt_fs / 1000.0, 4),
            "survived_steps": cur_step,
            "stop_reason": stop_reason,
            "mean_temp_K": round(float(thermo_df["temp_K"].mean()), 2),
            "std_temp_K": round(float(thermo_df["temp_K"].std()), 2),
            "mean_pressure_GPa": round(float(thermo_df["pressure_GPa"].mean()), 4),
            "std_pressure_GPa": round(float(thermo_df["pressure_GPa"].std()), 4),
            "final_host_rmsd_A": float(thermo_df["host_rmsd_A"].iloc[-1]),
            "mean_hg_coord": round(float(thermo_df["hg_coord"].mean()), 4),
            "total_wall_time_s": float(thermo_df["wall_time_s"].iloc[-1]),
        })

    sum_df = pd.DataFrame(summary_rows)
    sum_df.to_csv(proc_dir / "md_summary.csv", index=False)
    print(f"\n[OK] Saved MD summary -> {proc_dir / 'md_summary.csv'}")
    print(sum_df.to_string(index=False))


if __name__ == "__main__":
    main()
