"""Dipole moment and polarization response metrics for D2."""

from __future__ import annotations

import numpy as np


def dipole_modulus_error(mu_pred: np.ndarray, mu_ref: np.ndarray) -> float:
    """Absolute error in dipole magnitude |mu_pred| - |mu_ref|."""
    return float(abs(np.linalg.norm(mu_pred) - np.linalg.norm(mu_ref)))


def dipole_angle_error_deg(mu_pred: np.ndarray, mu_ref: np.ndarray, eps: float = 1e-8) -> float:
    """Angle (degrees) between predicted and reference dipole vectors."""
    np_ = float(np.linalg.norm(mu_pred))
    nr_ = float(np.linalg.norm(mu_ref))
    if np_ <= eps or nr_ <= eps:
        return float("nan")
    cos = float(np.clip(np.dot(mu_pred, mu_ref) / (np_ * nr_), -1.0, 1.0))
    return float(np.rad2deg(np.arccos(cos)))


def delta_dipole_error(
    mu_pred_a: np.ndarray,
    mu_pred_b: np.ndarray,
    mu_ref_a: np.ndarray,
    mu_ref_b: np.ndarray,
) -> dict[str, float]:
    """Compare perturbation-induced dipole change d_mu = mu_b - mu_a."""
    d_pred = np.asarray(mu_pred_b, dtype=float) - np.asarray(mu_pred_a, dtype=float)
    d_ref = np.asarray(mu_ref_b, dtype=float) - np.asarray(mu_ref_a, dtype=float)
    return {
        "delta_mu_norm_err": dipole_modulus_error(d_pred, d_ref),
        "delta_mu_angle_err_deg": dipole_angle_error_deg(d_pred, d_ref),
        "delta_mu_vec_rmse": float(np.sqrt(np.mean((d_pred - d_ref) ** 2))),
    }
