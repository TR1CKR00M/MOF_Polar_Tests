"""Cross-model 600 K MD analysis and comparison plots.

Usage:
    PYTHONPATH=src python3 scripts/analyze_md.py
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import yaml
from ase.io import Trajectory, read

from mof_polar.metrics.md import (
    compute_guest_com_msd,
    compute_guest_reorient_acf,
    compute_host_guest_rdf_and_coord,
)


def main() -> None:
    parser = argparse.ArgumentParser(description="Analyze and compare 600 K MD trajectories across models.")
    parser.add_argument(
        "--run-ids",
        nargs="+",
        default=[
            "mace_mp0_small",
            "mace_mpa_0",
            "mace_mp_0b3",
            "mace_omat_0",
            "esen_odac25_full",
            "mace_polar_1m",
        ],
    )
    parser.add_argument("--md", default="configs/md.yaml")
    parser.add_argument("--config-id", default=None, help="Config ID to analyze (defaults to first in md.yaml)")
    parser.add_argument("--tag", default="md", help="Output tag for figures and summary files (default: md)")
    args = parser.parse_args()

    with open(args.md, "r", encoding="utf-8") as f:
        md_cfg = yaml.safe_load(f)

    cid = args.config_id or md_cfg["config_ids"][0]
    tag = args.tag.strip()
    out_root = Path(md_cfg["output_root"])
    fig_dir = out_root / "figures" / f"cross_model_{tag}"
    proc_dir = out_root / "processed"
    rep_dir = out_root / "reports"
    fig_dir.mkdir(parents=True, exist_ok=True)
    proc_dir.mkdir(parents=True, exist_ok=True)
    rep_dir.mkdir(parents=True, exist_ok=True)

    an_cfg = md_cfg.get("analysis", {})
    r_max = float(an_cfg.get("rdf_rmax_A", 8.0))
    n_bins = int(an_cfg.get("rdf_nbins", 80))
    coord_cutoff = float(an_cfg.get("hg_coord_cutoff_A", 3.5))

    summary_rows = []
    thermo_series: dict[str, pd.DataFrame] = {}
    msd_series: dict[str, tuple[np.ndarray, np.ndarray]] = {}
    acf_series: dict[str, tuple[np.ndarray, np.ndarray]] = {}
    rdf_series: dict[str, tuple[np.ndarray, np.ndarray]] = {}

    dt_fs = float(md_cfg["md"]["timestep_fs"])
    traj_interval = int(md_cfg["md"]["traj_interval"])

    ref_frames = read(md_cfg["input_extxyz"], index=":")
    ref_match = [a for a in ref_frames if str(a.info.get("config_id")) == cid]
    if not ref_match:
        raise ValueError(f"Reference config_id '{cid}' not found in {md_cfg['input_extxyz']}")
    ref_is_guest = ref_match[0].arrays["is_guest"].astype(bool)

    for run_id in args.run_ids:
        thermo_path = out_root / "raw" / run_id / f"md_{cid}_thermo.csv"
        traj_path = out_root / "raw" / run_id / f"md_{cid}.traj"
        sum_path = out_root / "processed" / run_id / "md_summary.csv"
        if not thermo_path.exists() or not traj_path.exists():
            print(f"[WARN] Skipping {run_id}: MD outputs not found for {cid}.")
            continue

        tdf = pd.read_csv(thermo_path)
        thermo_series[run_id] = tdf

        frames = list(Trajectory(str(traj_path), "r"))
        if not frames:
            continue

        init = frames[0]
        is_guest = ref_is_guest
        guest_idx = np.where(is_guest)[0].tolist()
        pos_seq = np.asarray([a.positions for a in frames], dtype=float)
        times_ps = np.arange(len(frames), dtype=float) * (traj_interval * dt_fs / 1000.0)

        msd = compute_guest_com_msd(pos_seq, init.get_masses(), init.cell.array, guest_idx)
        acf = compute_guest_reorient_acf(pos_seq, init.cell.array, guest_idx)
        msd_series[run_id] = (times_ps, msd)
        acf_series[run_id] = (times_ps, acf)

        gr_accum = None
        centers = None
        for a in frames:
            c, gr, _ = compute_host_guest_rdf_and_coord(
                a, is_guest=is_guest, r_max=r_max, n_bins=n_bins, coord_cutoff=coord_cutoff
            )
            centers = c
            gr_accum = gr if gr_accum is None else (gr_accum + gr)
        if centers is not None and gr_accum is not None:
            rdf_series[run_id] = (centers, gr_accum / len(frames))

        if sum_path.exists():
            sdf = pd.read_csv(sum_path)
            row = sdf[sdf["config_id"] == cid].iloc[0].to_dict()
        else:
            row = {"run_id": run_id, "config_id": cid}
        row["final_guest_msd_A2"] = round(float(msd[-1]), 4)
        row["max_guest_msd_A2"] = round(float(np.max(msd)), 4)
        row["final_reorient_acf"] = round(float(acf[-1]), 4)
        summary_rows.append(row)

    if not summary_rows:
        print("[WARN] No completed MD runs found to analyze.")
        return

    out_df = pd.DataFrame(summary_rows)
    csv_path = proc_dir / f"cross_model_{tag}_summary.csv"
    out_df.to_csv(csv_path, index=False)

    # Plot 1: Temperature and Pressure profiles
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.2))
    for run_id, tdf in thermo_series.items():
        ax1.plot(tdf["time_ps"], tdf["temp_K"], label=run_id, alpha=0.85)
        ax2.plot(tdf["time_ps"], tdf["pressure_GPa"], label=run_id, alpha=0.85)
    ax1.axhline(600.0, color="black", linestyle="--", linewidth=0.8)
    ax1.set_xlabel("Time (ps)")
    ax1.set_ylabel("Temperature (K)")
    ax1.set_title(f"600 K Langevin Temperature ({cid})")
    ax1.legend(fontsize=7)

    ax2.axhline(0.0, color="black", linestyle="--", linewidth=0.8)
    ax2.set_xlabel("Time (ps)")
    ax2.set_ylabel("Hydrostatic Pressure (GPa)")
    ax2.set_title("Hydrostatic Pressure Evolution")
    ax2.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(fig_dir / "md_thermo_survival.png", dpi=180)
    plt.close(fig)

    # Plot 2: Guest COM MSD and Reorientational ACF
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.2))
    for run_id in msd_series:
        t, msd = msd_series[run_id]
        _, acf = acf_series[run_id]
        ax1.plot(t, msd, label=run_id, alpha=0.9)
        ax2.plot(t, acf, label=run_id, alpha=0.9)
    ax1.set_xlabel("Time (ps)")
    ax1.set_ylabel("Guest COM MSD (A^2)")
    ax1.set_title("Unwrapped Guest Mobility")
    ax1.legend(fontsize=7)

    ax2.set_xlabel("Time (ps)")
    ax2.set_ylabel("|<u(0) . u(t)>|")
    ax2.set_title("Guest Principal-Axis Reorientation ACF")
    ax2.set_ylim(-0.05, 1.05)
    ax2.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(fig_dir / "md_guest_msd_and_reorient.png", dpi=180)
    plt.close(fig)

    # Plot 3: Host-Guest RDF
    fig, ax = plt.subplots(figsize=(6.8, 4.2))
    for run_id, (r, gr) in rdf_series.items():
        ax.plot(r, gr, label=run_id, alpha=0.85)
    ax.axhline(1.0, color="black", linestyle="--", linewidth=0.8)
    ax.set_xlabel("r (A)")
    ax.set_ylabel("g_HG(r)")
    ax.set_title(f"Host-Guest Pair Distribution ({cid})")
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(fig_dir / "md_host_guest_rdf.png", dpi=180)
    plt.close(fig)

    rep_path = rep_dir / f"cross_model_{tag}_summary.md"
    with rep_path.open("w", encoding="utf-8") as f:
        f.write(f"# Cross-Model 600 K MD Comparison (`{cid}`, `{tag}`)\n\n")
        f.write(out_df.to_markdown(index=False) + "\n\n")
        f.write(f"Figures saved under `{fig_dir}`.\n")

    print(f"[OK] Saved MD comparison -> {csv_path}")
    print(f"[OK] Saved MD report -> {rep_path}")
    print(out_df.to_string(index=False))


if __name__ == "__main__":
    main()
