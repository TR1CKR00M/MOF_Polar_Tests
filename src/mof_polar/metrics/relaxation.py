"""Structure relaxation geometry deviation and convergence metrics for D2."""

from __future__ import annotations

import numpy as np
from ase import Atoms
from ase.geometry import find_mic


def compute_pbc_rmsd(
    atoms_a: Atoms,
    atoms_b: Atoms,
    mask: np.ndarray | None = None,
) -> float:
    """Compute minimum-image RMSD (A) between two configurations sharing the same cell."""
    pos_a = atoms_a.get_positions()
    pos_b = atoms_b.get_positions()
    if mask is not None:
        if not np.any(mask):
            return float("nan")
        pos_a = pos_a[mask]
        pos_b = pos_b[mask]

    diff = pos_a - pos_b
    if np.any(atoms_a.get_pbc()):
        mic_diff, _ = find_mic(diff, atoms_a.cell, pbc=atoms_a.get_pbc())
    else:
        mic_diff = diff
    return float(np.sqrt(np.mean(np.sum(mic_diff ** 2, axis=1))))


def guest_principal_axis(atoms: Atoms, guest_indices: list[int]) -> np.ndarray | None:
    """Compute unit orientation vector of a guest molecule (e.g., H2O bisector or CO2 axis)."""
    if len(guest_indices) < 2:
        return None
    pos = atoms.get_positions()
    ref = pos[guest_indices[0]]
    unwrapped = np.zeros((len(guest_indices), 3), dtype=float)
    for k, idx in enumerate(guest_indices[1:], start=1):
        unwrapped[k] = atoms.get_distance(guest_indices[0], idx, mic=True, vector=True)
    # Center-of-geometry relative vectors
    unwrapped = unwrapped + ref
    centered = unwrapped - np.mean(unwrapped, axis=0)
    if len(guest_indices) == 3:
        # For H2O (O, H, H) or CO2 (C, O, O), check if bent or linear via first-atom -> midpoint
        syms = [atoms[i].symbol for i in guest_indices]
        if syms.count("H") == 2 and "O" in syms:
            o_pos = unwrapped[syms.index("O")]
            h_pts = [unwrapped[i] for i, s in enumerate(syms) if s == "H"]
            vec = (h_pts[0] + h_pts[1]) / 2.0 - o_pos
            norm = np.linalg.norm(vec)
            return vec / norm if norm > 1e-8 else None
    # Fallback: dominant SVD axis
    _, _, vt = np.linalg.svd(centered, full_matrices=False)
    vec = vt[0]
    norm = np.linalg.norm(vec)
    return vec / norm if norm > 1e-8 else None


def axis_shift_deg(v1: np.ndarray | None, v2: np.ndarray | None) -> float:
    """Compute angle (degrees) between two orientation vectors."""
    if v1 is None or v2 is None:
        return float("nan")
    cos = float(np.clip(np.dot(v1, v2), -1.0, 1.0))
    return float(np.rad2deg(np.arccos(cos)))
