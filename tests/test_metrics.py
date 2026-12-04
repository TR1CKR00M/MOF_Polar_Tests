"""Unit tests for D1-D2 single-point, relaxation, and dipole metrics."""

import numpy as np
import pandas as pd
from ase import Atoms

from mof_polar.metrics.dipole import delta_dipole_error, dipole_angle_error_deg
from mof_polar.metrics.relaxation import compute_pbc_rmsd
from mof_polar.metrics.singlepoint import force_cosine_similarity, summarize_by_category


def test_force_cosine_similarity() -> None:
    f_ref = np.array([[1.0, 0.0, 0.0], [0.0, 2.0, 0.0]])
    f_same = np.array([[2.0, 0.0, 0.0], [0.0, 4.0, 0.0]])
    f_opp = np.array([[-1.0, 0.0, 0.0], [0.0, 2.0, 0.0]])
    assert np.isclose(force_cosine_similarity(f_same, f_ref), 1.0)
    assert np.isclose(force_cosine_similarity(f_opp, f_ref), 0.0)


def test_pbc_rmsd_wraps_minimum_image() -> None:
    a = Atoms("O2", positions=[[0.1, 5.0, 5.0], [5.0, 5.0, 5.0]], cell=[10.0, 10.0, 10.0], pbc=True)
    b = Atoms("O2", positions=[[9.9, 5.0, 5.0], [5.0, 5.0, 5.0]], cell=[10.0, 10.0, 10.0], pbc=True)
    # True PBC shift for atom 0 is 0.2 A, atom 1 is 0.0 A -> RMSD = sqrt((0.04 + 0) / 2)
    expected = np.sqrt(0.04 / 2.0)
    assert np.isclose(compute_pbc_rmsd(a, b), expected)


def test_dipole_metrics() -> None:
    mu_a = np.array([1.0, 0.0, 0.0])
    mu_b = np.array([0.0, 1.0, 0.0])
    assert np.isclose(dipole_angle_error_deg(mu_a, mu_b), 90.0)
    d = delta_dipole_error(mu_a, mu_b, mu_a, mu_b)
    assert np.isclose(d["delta_mu_norm_err"], 0.0)


def test_summarize_by_category() -> None:
    df = pd.DataFrame([
        {
            "category": "A", "has_ref": True, "e_err_meV_atom": 1.0,
            "f_mae_all_eV_A": 0.02, "f_rmse_all_eV_A": 0.03, "f_cos_all": 0.99,
            "f_mae_host_eV_A": 0.02, "f_mae_guest_eV_A": 0.05, "f_cos_guest": 0.95,
            "wall_time_s": 0.5,
        },
        {
            "category": "C", "has_ref": True, "e_err_meV_atom": -3.0,
            "f_mae_all_eV_A": 0.04, "f_rmse_all_eV_A": 0.06, "f_cos_all": 0.90,
            "f_mae_host_eV_A": 0.03, "f_mae_guest_eV_A": 0.12, "f_cos_guest": 0.80,
            "wall_time_s": 0.6,
        },
    ])
    summary = summarize_by_category(df)
    assert len(summary) == 3  # A, C, OVERALL
    overall = summary[summary["slice"] == "OVERALL"].iloc[0]
    assert np.isclose(overall["e_mae_meV_atom"], 2.0)
