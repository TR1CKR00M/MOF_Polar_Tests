"""Cross-model unified comparison using Scheme A (relative energy) and Scheme B (element-shift aligned energy).

Usage:
    python3 scripts/compare_models.py --run-ids mace_mp0_small esen_odac25_full mace_polar_1m
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from ase.io import read


def build_element_count_matrix(extxyz_path: str) -> tuple[dict[str, dict[str, int]], list[str]]:
    """Return per-config element counts and sorted list of all elements."""
    frames = read(extxyz_path, index=":")
    counts_by_cid: dict[str, dict[str, int]] = {}
    elements: set[str] = set()
    for a in frames:
        cid = str(a.info["config_id"])
        syms = a.get_chemical_symbols()
        c: dict[str, int] = {}
        for s in syms:
            c[s] = c.get(s, 0) + 1
            elements.add(s)
        counts_by_cid[cid] = c
    return counts_by_cid, sorted(elements)


def fit_element_zero_shift(
    df: pd.DataFrame,
    counts_by_cid: dict[str, dict[str, int]],
    elements: list[str],
) -> tuple[pd.Series, dict[str, float]]:
    """Scheme B: Fit per-element energy offset (eV/atom) via least squares on (E_pred - E_ref)."""
    ref_df = df[df["has_ref"].astype(bool)].copy()
    n_rows = len(ref_df)
    n_elem = len(elements)
    elem_to_col = {el: j for j, el in enumerate(elements)}

    x_mat = np.zeros((n_rows, n_elem), dtype=float)
    y_vec = np.zeros(n_rows, dtype=float)
    for i, (_, row) in enumerate(ref_df.iterrows()):
        cid = str(row["config_id"])
        for el, cnt in counts_by_cid[cid].items():
            x_mat[i, elem_to_col[el]] = float(cnt)
        y_vec[i] = float(row["e_pred_eV"]) - float(row["e_ref_eV"])

    # Small ridge regularization for collinear elements across limited MOF stoichiometries
    lam = 1e-4
    xtx = x_mat.T @ x_mat + lam * np.eye(n_elem)
    delta_mu = np.linalg.solve(xtx, x_mat.T @ y_vec)

    residuals_ev = y_vec - x_mat @ delta_mu
    aligned_mev_atom = residuals_ev * 1000.0 / ref_df["n_atoms"].to_numpy(dtype=float)

    out_series = pd.Series(np.nan, index=df.index, dtype=float)
    out_series.loc[ref_df.index] = aligned_mev_atom
    shift_dict = {el: float(delta_mu[j]) for j, el in enumerate(elements)}
    return out_series, shift_dict


def main() -> None:
    parser = argparse.ArgumentParser(description="Cross-model unified-scale comparison (Schemes A & B).")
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
        help="Run IDs under results/processed/ to compare",
    )
    parser.add_argument("--extxyz", default="data/processed/d1_d2_subset.extxyz")
    parser.add_argument("--output-root", default="results")
    args = parser.parse_args()

    out_root = Path(args.output_root)
    proc_out = out_root / "processed"
    fig_dir = out_root / "figures" / "cross_model"
    rep_dir = out_root / "reports"
    fig_dir.mkdir(parents=True, exist_ok=True)
    rep_dir.mkdir(parents=True, exist_ok=True)

    counts_by_cid, elements = build_element_count_matrix(args.extxyz)

    summary_rows = []
    per_config_frames = []

    for run_id in args.run_ids:
        sp_path = proc_out / run_id / "singlepoint_metrics.csv"
        if not sp_path.exists():
            print(f"[WARN] Skipping {run_id}: {sp_path} not found.")
            continue

        df = pd.read_csv(sp_path)
        df["run_id"] = run_id
        aligned_err, _ = fit_element_zero_shift(df, counts_by_cid, elements)
        df["aligned_e_err_meV_atom"] = aligned_err

        # Load optional D2 relaxation metrics
        rel_path = proc_out / run_id / "relaxation_metrics.csv"
        d2_conv_str = "N/A"
        if rel_path.exists():
            rel_df = pd.read_csv(rel_path)
            n_conv = int((rel_df["status"] == "converged").sum())
            d2_conv_str = f"{n_conv}/{len(rel_df)}"

        ref_df = df[df["has_ref"].astype(bool)].copy()
        per_config_frames.append(
            ref_df[[
                "run_id", "config_id", "system_id", "category", "n_atoms",
                "e_err_meV_atom", "aligned_e_err_meV_atom", "rel_e_err_meV",
                "f_mae_all_eV_A", "f_mae_host_eV_A", "f_mae_guest_eV_A",
                "f_cos_all", "f_cos_guest", "wall_time_s",
            ]]
        )

        for slice_name, sub in [("OVERALL", ref_df)] + [
            (f"Category_{c}", g) for c, g in ref_df.groupby("category")
        ]:
            rel_vals = sub["rel_e_err_meV"].dropna()
            # Exclude 0.0 reference anchor entries when counting non-trivial relative comparisons
            rel_nonzero = rel_vals[rel_vals.abs() > 1e-9]
            e_ref_per_atom = sub["e_ref_eV"] / sub["n_atoms"].astype(float)
            e_aligned_per_atom = e_ref_per_atom + sub["aligned_e_err_meV_atom"] / 1000.0
            e_spearman = (
                float(e_aligned_per_atom.corr(e_ref_per_atom, method="spearman"))
                if len(sub) >= 3
                else np.nan
            )
            e_pearson = (
                float(e_aligned_per_atom.corr(e_ref_per_atom, method="pearson"))
                if len(sub) >= 3
                else np.nan
            )
            summary_rows.append({
                "run_id": run_id,
                "slice": slice_name,
                "n_configs": len(sub),
                "raw_e_mae_meV_atom": float(np.mean(np.abs(sub["e_err_meV_atom"]))),
                "aligned_e_mae_meV_atom": float(np.mean(np.abs(sub["aligned_e_err_meV_atom"]))),
                "aligned_e_rmse_meV_atom": float(np.sqrt(np.mean(sub["aligned_e_err_meV_atom"] ** 2))),
                "e_spearman_rho": e_spearman,
                "e_pearson_r": e_pearson,
                "rel_e_mae_meV": float(np.mean(np.abs(rel_nonzero))) if not rel_nonzero.empty else np.nan,
                "n_rel_pairs": int(len(rel_nonzero)),
                "f_mae_all_eV_A": float(np.nanmean(sub["f_mae_all_eV_A"])),
                "f_rmse_all_meV_A": float(np.nanmean(sub["f_rmse_all_eV_A"]) * 1000.0),
                "f_mae_host_eV_A": float(np.nanmean(sub["f_mae_host_eV_A"])),
                "f_mae_guest_eV_A": float(np.nanmean(sub["f_mae_guest_eV_A"])),
                "f_cos_all": float(np.nanmean(sub["f_cos_all"])),
                "f_cos_guest": float(np.nanmean(sub["f_cos_guest"])),
                "mean_wall_time_s": float(np.mean(sub["wall_time_s"])),
                "d2_convergence": d2_conv_str if slice_name == "OVERALL" else "",
            })

    summary_df = pd.DataFrame(summary_rows)
    per_cfg_df = pd.concat(per_config_frames, ignore_index=True)
    summary_df.to_csv(proc_out / "cross_model_summary.csv", index=False)
    per_cfg_df.to_csv(proc_out / "cross_model_per_config_aligned.csv", index=False)

    # Plot 1: Unified Energy Scale (Scheme B Aligned MAE & Scheme A Relative Energy MAE)
    overall = summary_df[summary_df["slice"] == "OVERALL"]
    if not overall.empty:
        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.2))
        ax1.bar(overall["run_id"], overall["aligned_e_mae_meV_atom"])
        ax1.set_ylabel("Element-Aligned Energy MAE (meV/atom)")
        ax1.set_title("Scheme B: Zero-Aligned Energy MAE")
        ax1.tick_params(axis="x", rotation=15)

        ax2.bar(overall["run_id"], overall["rel_e_mae_meV"].fillna(0.0))
        ax2.set_ylabel("Same-System Relative Energy MAE (meV)")
        ax2.set_title("Scheme A: Relative Energy MAE")
        ax2.tick_params(axis="x", rotation=15)

        fig.tight_layout()
        fig.savefig(fig_dir / "aligned_energy_mae.png", dpi=180)
        plt.close(fig)

    # Plot 2: Force MAE (log scale) & Guest Force Cosine Similarity by Category
    cat_df = summary_df[summary_df["slice"] != "OVERALL"].copy()
    if not cat_df.empty:
        cats = ["Category_A", "Category_C", "Category_D"]
        runs = [r for r in args.run_ids if r in cat_df["run_id"].unique()]
        x = np.arange(len(cats))
        w = min(0.13, 0.78 / max(1, len(runs)))

        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.4))
        for idx, run_id in enumerate(runs):
            sub = cat_df[cat_df["run_id"] == run_id].set_index("slice").reindex(cats)
            offset = (idx - (len(runs) - 1) / 2.0) * w
            ax1.bar(x + offset, sub["f_mae_guest_eV_A"], width=w, label=run_id)
            ax2.bar(x + offset, sub["f_cos_guest"], width=w, label=run_id)

        ax1.set_yscale("log")
        ax1.set_xticks(x)
        ax1.set_xticklabels(cats)
        ax1.set_ylabel("Guest Force MAE (eV/A, log scale)")
        ax1.set_title("Guest Force MAE by Category")
        ax1.legend(fontsize=8)

        ax2.axhline(0.0, color="black", linewidth=0.8, linestyle="--")
        ax2.set_xticks(x)
        ax2.set_xticklabels(cats)
        ax2.set_ylabel("Guest Force Cosine Similarity")
        ax2.set_title("Guest Force Direction Alignment by Category")
        ax2.set_ylim(-0.35, 1.08)
        ax2.legend(fontsize=8)

        fig.tight_layout()
        fig.savefig(fig_dir / "force_and_cosine_comparison.png", dpi=180)
        plt.close(fig)

    # Write concise English cross-model Markdown summary
    rep_path = rep_dir / "cross_model_d1_d2_summary.md"
    with rep_path.open("w", encoding="utf-8") as f:
        f.write("# Cross-Model Unified Comparison (D1-D2)\n\n")
        f.write("Energy error definitions:\n")
        f.write(
            "- `raw_e_mae_meV_atom`: Unaligned total energy difference `(E_pred - E_ref)` "
            "(not comparable across DFT/all-electron baselines).\n"
        )
        f.write(
            "- `aligned_e_mae_meV_atom` (**Scheme B**): Residual after fitting "
            "per-element atomic reference offsets.\n"
        )
        f.write(
            "- `rel_e_mae_meV` (**Scheme A**): Same-`(system_id, n_atoms)` relative "
            "energy error across matched configurations.\n\n"
        )
        f.write("## 1. Overall Comparison\n\n")
        f.write(overall.to_markdown(index=False) + "\n\n")
        f.write("## 2. Category Breakdown (A / C / D)\n\n")
        f.write(cat_df.drop(columns=["d2_convergence"]).to_markdown(index=False) + "\n\n")
        f.write(f"Figures saved under `{fig_dir}`.\n")

    print(f"[OK] Saved -> {proc_out / 'cross_model_summary.csv'}")
    print(f"[OK] Saved -> {rep_path}")
    print("\n--- Overall Cross-Model Summary ---")
    print_cols = [
        "run_id", "aligned_e_mae_meV_atom", "rel_e_mae_meV",
        "f_mae_all_eV_A", "f_cos_guest", "d2_convergence",
    ]
    print(overall[print_cols].to_string(index=False))


if __name__ == "__main__":
    main()
