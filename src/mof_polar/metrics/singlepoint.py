"""Single-point energy and force error metrics with A-D and Host/Guest slicing."""

from __future__ import annotations

import numpy as np
import pandas as pd


def force_mae(f_pred: np.ndarray, f_ref: np.ndarray) -> float:
    """Mean absolute error across all force components (eV/A)."""
    return float(np.mean(np.abs(f_pred - f_ref)))


def force_rmse(f_pred: np.ndarray, f_ref: np.ndarray) -> float:
    """Root mean square error across all force components (eV/A)."""
    return float(np.sqrt(np.mean((f_pred - f_ref) ** 2)))


def force_cosine_similarity(f_pred: np.ndarray, f_ref: np.ndarray, eps: float = 1e-8) -> float:
    """Mean per-atom cosine similarity between predicted and reference force vectors."""
    norm_p = np.linalg.norm(f_pred, axis=1)
    norm_r = np.linalg.norm(f_ref, axis=1)
    valid = (norm_p > eps) & (norm_r > eps)
    if not np.any(valid):
        return float("nan")
    dots = np.sum(f_pred[valid] * f_ref[valid], axis=1)
    cos = np.clip(dots / (norm_p[valid] * norm_r[valid]), -1.0, 1.0)
    return float(np.mean(cos))


def compute_singlepoint_record(
    config_id: str,
    system_id: str,
    category: str,
    sub_type: str,
    n_atoms: int,
    is_guest: np.ndarray,
    e_pred: float,
    f_pred: np.ndarray,
    e_ref: float | None,
    f_ref: np.ndarray | None,
    wall_time_s: float,
) -> dict[str, object]:
    """Compute per-configuration single-point metrics including Host vs. Guest slicing."""
    has_ref = e_ref is not None and f_ref is not None
    host_mask = ~is_guest
    has_guest = bool(np.any(is_guest))

    row: dict[str, object] = {
        "config_id": config_id,
        "system_id": system_id,
        "category": category,
        "sub_type": sub_type,
        "n_atoms": int(n_atoms),
        "n_guest_atoms": int(np.sum(is_guest)),
        "has_ref": has_ref,
        "e_pred_eV": float(e_pred),
        "e_ref_eV": float(e_ref) if e_ref is not None else np.nan,
        "e_err_meV_atom": (float(e_pred) - float(e_ref)) * 1000.0 / n_atoms if has_ref else np.nan,
        "f_mae_all_eV_A": force_mae(f_pred, f_ref) if has_ref else np.nan,
        "f_rmse_all_eV_A": force_rmse(f_pred, f_ref) if has_ref else np.nan,
        "f_cos_all": force_cosine_similarity(f_pred, f_ref) if has_ref else np.nan,
        "f_mae_host_eV_A": (
            force_mae(f_pred[host_mask], f_ref[host_mask])
            if has_ref and np.any(host_mask)
            else np.nan
        ),
        "f_cos_host": (
            force_cosine_similarity(f_pred[host_mask], f_ref[host_mask])
            if has_ref and np.any(host_mask)
            else np.nan
        ),
        "f_mae_guest_eV_A": (
            force_mae(f_pred[is_guest], f_ref[is_guest])
            if has_ref and has_guest
            else np.nan
        ),
        "f_cos_guest": (
            force_cosine_similarity(f_pred[is_guest], f_ref[is_guest])
            if has_ref and has_guest
            else np.nan
        ),
        "pred_fmax_eV_A": float(np.max(np.linalg.norm(f_pred, axis=1))),
        "ref_fmax_eV_A": (
            float(np.max(np.linalg.norm(f_ref, axis=1))) if f_ref is not None else np.nan
        ),
        "wall_time_s": round(float(wall_time_s), 4),
    }
    return row


def add_relative_energy_errors(df: pd.DataFrame) -> pd.DataFrame:
    """Compute relative energy errors (meV) within identical (system_id, n_atoms) groups."""
    out = df.copy()
    out["rel_e_err_meV"] = np.nan
    valid_mask = out["has_ref"].astype(bool)
    if not valid_mask.any():
        return out

    for (_, _), grp in out[valid_mask].groupby(["system_id", "n_atoms"]):
        if len(grp) < 2:
            continue
        ref_min = grp["e_ref_eV"].min()
        pred_at_ref_min = grp.loc[grp["e_ref_eV"].idxmin(), "e_pred_eV"]
        rel_ref_mev = (grp["e_ref_eV"] - ref_min) * 1000.0
        rel_pred_mev = (grp["e_pred_eV"] - pred_at_ref_min) * 1000.0
        out.loc[grp.index, "rel_e_err_meV"] = rel_pred_mev - rel_ref_mev
    return out


def summarize_by_category(df: pd.DataFrame) -> pd.DataFrame:
    """Aggregate single-point metrics by configuration category (A/B/C/D) and overall."""
    ref_df = df[df["has_ref"].astype(bool)]
    if ref_df.empty:
        return pd.DataFrame()

    def _agg(sub: pd.DataFrame, label: str) -> dict[str, object]:
        return {
            "slice": label,
            "n_configs": len(sub),
            "e_mae_meV_atom": float(np.mean(np.abs(sub["e_err_meV_atom"]))),
            "e_rmse_meV_atom": float(np.sqrt(np.mean(sub["e_err_meV_atom"] ** 2))),
            "f_mae_all_eV_A": float(np.nanmean(sub["f_mae_all_eV_A"])),
            "f_rmse_all_eV_A": float(np.nanmean(sub["f_rmse_all_eV_A"])),
            "f_cos_all": float(np.nanmean(sub["f_cos_all"])),
            "f_mae_host_eV_A": float(np.nanmean(sub["f_mae_host_eV_A"])),
            "f_mae_guest_eV_A": float(np.nanmean(sub["f_mae_guest_eV_A"])),
            "f_cos_guest": float(np.nanmean(sub["f_cos_guest"])),
            "mean_wall_time_s": float(np.mean(sub["wall_time_s"])),
        }

    rows = [_agg(sub, f"Category_{cat}") for cat, sub in ref_df.groupby("category")]
    rows.append(_agg(ref_df, "OVERALL"))
    return pd.DataFrame(rows)
