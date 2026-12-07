"""CPU unit tests for MD analysis and stopping criteria."""

from __future__ import annotations

import numpy as np
from ase import Atoms

from mof_polar.metrics.md import (
    check_md_stopping,
    compute_guest_com_msd,
    compute_guest_reorient_acf,
    compute_host_guest_rdf_and_coord,
    unwrap_triclinic_positions,
)


def test_unwrap_triclinic_positions_removes_pbc_jump() -> None:
    cell = np.diag([10.0, 10.0, 10.0])
    pos_seq = np.array([
        [[9.8, 5.0, 5.0]],
        [[0.1, 5.0, 5.0]],
    ])
    unwrapped = unwrap_triclinic_positions(pos_seq, cell)
    assert np.allclose(unwrapped[1, 0], [10.1, 5.0, 5.0], atol=1e-6)


def test_guest_com_msd_and_reorient_acf() -> None:
    cell = np.diag([20.0, 20.0, 20.0])
    masses = np.array([12.0, 16.0, 16.0])
    pos_seq = np.array([
        [[0.0, 0.0, 0.0], [-1.16, 0.0, 0.0], [1.16, 0.0, 0.0]],
        [[1.0, 0.0, 0.0], [1.0, -1.16, 0.0], [1.0, 1.16, 0.0]],
    ])
    msd = compute_guest_com_msd(pos_seq, masses, cell, [0, 1, 2])
    acf = compute_guest_reorient_acf(pos_seq, cell, [0, 1, 2])
    assert np.allclose(msd, [0.0, 1.0], atol=1e-6)
    assert np.allclose(acf, [1.0, 0.0], atol=1e-6)


def test_md_stopping_and_rdf() -> None:
    atoms = Atoms(
        symbols=["Zn", "O", "C", "O"],
        positions=[[0.0, 0.0, 0.0], [5.0, 0.0, 0.0], [6.16, 0.0, 0.0], [7.32, 0.0, 0.0]],
        cell=[15.0, 15.0, 15.0],
        pbc=True,
    )
    stop, reason = check_md_stopping(atoms, temp_K=600.0)
    assert not stop and reason == "ok"

    stop_hot, _ = check_md_stopping(atoms, temp_K=2000.0)
    assert stop_hot

    is_guest = np.array([False, True, True, True])
    centers, gr, coord = compute_host_guest_rdf_and_coord(atoms, is_guest, r_max=8.0, n_bins=16, coord_cutoff=5.5)
    assert len(centers) == 16 and len(gr) == 16
    assert coord > 0.0
