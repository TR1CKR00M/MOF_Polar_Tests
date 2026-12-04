"""Generate diagnostic plots and Markdown report from D1-D2 results.

Usage:
    PYTHONPATH=src python3 scripts/build_run_report.py --run-id baseline_mace_small
"""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd


def main() -> None:
    parser = argparse.ArgumentParser(description="Build D1-D2 diagnostic figures and Markdown report.")
    parser.add_argument("--run-id", required=True, help="Run identifier from 03/04 scripts")
    parser.add_argument("--output-root", default="results")
    args = parser.parse_args()

    proc_dir = Path(args.output_root) / "processed" / args.run_id
    fig_dir = Path(args.output_root) / "figures" / args.run_id
    rep_dir = Path(args.output_root) / "reports"
    fig_dir.mkdir(parents=True, exist_ok=True)
    rep_dir.mkdir(parents=True, exist_ok=True)

    sum_df = pd.read_csv(proc_dir / "slice_summary.csv")
    rel_path = proc_dir / "relaxation_metrics.csv"
    out_path = proc_dir / "outliers.csv"
    rel_df = pd.read_csv(rel_path) if rel_path.exists() else pd.DataFrame()
    out_df = pd.read_csv(out_path) if out_path.exists() else pd.DataFrame()

    # Plot 1: Host vs Guest Force MAE by Category
    cat_df = sum_df[sum_df["slice"] != "OVERALL"].copy()
    if not cat_df.empty:
        fig, ax = plt.subplots(figsize=(7, 4.2))
        x = range(len(cat_df))
        w = 0.35
        ax.bar([i - w / 2 for i in x], cat_df["f_mae_host_eV_A"], width=w, label="Host Atoms")
        ax.bar([i + w / 2 for i in x], cat_df["f_mae_guest_eV_A"], width=w, label="Guest Atoms")
        ax.set_xticks(list(x))
        ax.set_xticklabels(cat_df["slice"].tolist())
        ax.set_ylabel("Force MAE (eV/A)")
        ax.set_title(f"Host vs. Guest Force MAE ({args.run_id})")
        ax.legend()
        fig.tight_layout()
        fig.savefig(fig_dir / "host_vs_guest_forces.png", dpi=180)
        plt.close(fig)

    # Plot 2: Relaxation Guest RMSD
    if not rel_df.empty:
        fig, ax = plt.subplots(figsize=(8, 4.2))
        ax.barh(rel_df["config_id"], rel_df["rmsd_guest_A"].fillna(0.0))
        ax.set_xlabel("Guest RMSD (A)")
        ax.set_title(f"D2 Relaxation Guest Displacement ({args.run_id})")
        fig.tight_layout()
        fig.savefig(fig_dir / "relaxation_rmsd.png", dpi=180)
        plt.close(fig)

    report_path = rep_dir / f"d1_d2_diagnosis_{args.run_id}.md"
    with report_path.open("w", encoding="utf-8") as f:
        f.write(f"# D1-D2 Baseline Diagnostic Report ({args.run_id})\n\n")
        f.write("## 1. D1 Single-Point Slice Summary\n\n")
        f.write(sum_df.to_markdown(index=False) + "\n\n")
        if not rel_df.empty:
            f.write("## 2. D2 Relaxation Convergence & Geometry Summary\n\n")
            f.write(rel_df.to_markdown(index=False) + "\n\n")
        if not out_df.empty:
            f.write("## 3. Top Outlier Configurations\n\n")
            desired_cols = [
                "config_id", "category", "sub_type",
                "f_rmse_all_eV_A", "f_mae_guest_eV_A", "rmsd_guest_A", "status",
            ]
            cols = [c for c in desired_cols if c in out_df.columns]
            f.write(out_df[cols].to_markdown(index=False) + "\n\n")

        sp_df = pd.read_csv(proc_dir / "singlepoint_metrics.csv")
        if {"mu_pred_x", "mu_pred_y", "mu_pred_z", "mu_pred_norm"}.issubset(sp_df.columns):
            import numpy as np

            cat_a_bound = sp_df[(sp_df["category"] == "A") & (sp_df["n_guest_atoms"] > 0)]
            cat_b = sp_df[sp_df["category"] == "B"]
            dipole_rows = []
            for _, b_row in cat_b.iterrows():
                base_match = cat_a_bound[cat_a_bound["system_id"] == b_row["system_id"]]
                if base_match.empty:
                    continue
                a_row = base_match.iloc[0]
                mu_a = np.array([a_row["mu_pred_x"], a_row["mu_pred_y"], a_row["mu_pred_z"]], dtype=float)
                mu_b = np.array([b_row["mu_pred_x"], b_row["mu_pred_y"], b_row["mu_pred_z"]], dtype=float)
                dmu = float(np.linalg.norm(mu_b - mu_a))
                na, nb = float(np.linalg.norm(mu_a)), float(np.linalg.norm(mu_b))
                ang = float(np.rad2deg(np.arccos(np.clip(np.dot(mu_a, mu_b) / (na * nb), -1.0, 1.0))))
                dipole_rows.append({
                    "config_id": b_row["config_id"],
                    "sub_type": b_row["sub_type"],
                    "base_id": a_row["config_id"],
                    "mu_norm_eA": round(nb, 3),
                    "delta_mu_norm_eA": round(dmu, 3),
                    "angle_vs_base_deg": round(ang, 2),
                })
            if dipole_rows:
                f.write("## 4. Category B Dipole Response (Predicted)\n\n")
                f.write(pd.DataFrame(dipole_rows).to_markdown(index=False) + "\n\n")

        f.write(f"Figures saved under `results/figures/{args.run_id}/`.\n")

    print(f"[OK] Report generated -> {report_path}")
    print(f"[OK] Figures saved -> {fig_dir}")


if __name__ == "__main__":
    main()
