"""Unit tests for schema validation and host/guest molecular detection."""

import numpy as np
from ase import Atoms

from mof_polar.io.schema import (
    detect_guest_molecules,
    min_host_guest_distance,
    validate_atoms_record,
)


def _make_mock_mof_with_water() -> Atoms:
    """Create a minimal periodic Zn-O cluster + one H2O guest inside a 15 A box."""
    # Host: a small periodic chain/cluster represented with Zn-O bonds
    atoms = Atoms(
        symbols=["Zn", "O", "O", "H", "O", "H", "H"],
        positions=[
            [2.0, 2.0, 2.0],
            [3.9, 2.0, 2.0],
            [2.0, 3.9, 2.0],
            [2.0, 4.8, 2.0],
            [7.5, 7.5, 7.5],  # Guest O
            [8.25, 8.08, 7.5],  # Guest H
            [6.75, 8.08, 7.5],  # Guest H
        ],
        cell=[15.0, 15.0, 15.0],
        pbc=True,
    )
    return atoms


def test_detect_guest_molecules_water() -> None:
    atoms = _make_mock_mof_with_water()
    is_guest, mol_id, groups = detect_guest_molecules(atoms, target_formulas=("H2O",))
    assert len(groups) == 1
    assert groups[0] == [4, 5, 6]
    assert np.array_equal(is_guest, np.array([False, False, False, False, True, True, True]))
    assert np.array_equal(mol_id, np.array([-1, -1, -1, -1, 0, 0, 0]))


def test_validate_atoms_record_passes_and_catches_overlap() -> None:
    atoms = _make_mock_mof_with_water()
    is_guest, mol_id, _ = detect_guest_molecules(atoms, target_formulas=("H2O",))
    atoms.arrays["is_guest"] = is_guest
    atoms.arrays["guest_mol_id"] = mol_id
    atoms.info.update({
        "config_id": "A_001_mock",
        "system_id": "mock_mof",
        "category": "A",
        "source": "unit_test",
        "dft_functional": "PBE+D3(BJ)",
    })
    assert validate_atoms_record(atoms) == []
    assert min_host_guest_distance(atoms, is_guest) > 3.0

    # Introduce atomic overlap
    bad = atoms.copy()
    bad.positions[4] = bad.positions[0] + np.array([0.5, 0.0, 0.0])
    errors = validate_atoms_record(bad, min_dist_threshold=1.40)
    assert any("Atomic overlap" in err for err in errors)
