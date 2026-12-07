"""Molecular dynamics analysis and physical stopping criteria for MOF-guest systems."""

from __future__ import annotations

import numpy as np
from ase import Atoms
from ase.geometry import get_distances

from mof_polar.io.schema import min_interatomic_distance


def check_md_stopping(
    atoms: Atoms,
    temp_K: float,
    min_dist_thresh: float = 0.75,
    max_h_covalent_A: float = 1.45,
    max_temp_K: float = 1500.0,
) -> tuple[bool, str]:
    """Check physical and numerical stopping thresholds for a MOF-guest MD frame."""
    if not np.isfinite(temp_K) or temp_K > max_temp_K:
        return True, f"temp_blowup_{temp_K:.1f}K"

    min_d = min_interatomic_distance(atoms)
    if not np.isfinite(min_d) or min_d < min_dist_thresh:
        return True, f"overlap_{min_d:.3f}A"

    # Check if any H atom has lost all covalent neighbors (< max_h_covalent_A)
    syms = np.asarray(atoms.get_chemical_symbols())
    h_idx = np.where(syms == "H")[0]
    if len(h_idx) > 0:
        _, dist_mat = get_distances(atoms.positions, cell=atoms.cell, pbc=atoms.pbc)
        np.fill_diagonal(dist_mat, np.inf)
        min_h_bond = float(np.max(np.min(dist_mat[h_idx], axis=1)))
        if min_h_bond > max_h_covalent_A:
            return True, f"h_dissociation_{min_h_bond:.3f}A"

    return False, "ok"


def unwrap_triclinic_positions(positions_seq: np.ndarray, cell: np.ndarray) -> np.ndarray:
    """Unwrap a trajectory of Cartesian coordinates (T, N, 3) across triclinic PBC."""
    pos = np.asarray(positions_seq, dtype=float)
    if pos.ndim != 3 or len(pos) <= 1:
        return pos.copy()

    cell_t = np.asarray(cell, dtype=float).T
    inv_cell_t = np.linalg.inv(cell_t)
    # Fractional coordinates (T, N, 3)
    frac = np.einsum("ij,tnj->tni", inv_cell_t, pos)
    dfrac = np.diff(frac, axis=0)
    dfrac -= np.round(dfrac)
    unwrapped_frac = np.empty_like(frac)
    unwrapped_frac[0] = frac[0]
    unwrapped_frac[1:] = frac[0] + np.cumsum(dfrac, axis=0)
    return np.einsum("ij,tnj->tni", cell_t, unwrapped_frac)


def compute_guest_com_msd(
    positions_seq: np.ndarray,
    masses: np.ndarray,
    cell: np.ndarray,
    guest_indices: list[int],
) -> np.ndarray:
    """Compute guest center-of-mass MSD (A^2) relative to t=0 after triclinic unwrapping."""
    if not guest_indices or len(positions_seq) == 0:
        return np.zeros(len(positions_seq), dtype=float)
    unwrapped = unwrap_triclinic_positions(positions_seq, cell)
    g_pos = unwrapped[:, guest_indices, :]
    g_mass = np.asarray(masses[guest_indices], dtype=float)
    com = np.average(g_pos, axis=1, weights=g_mass)
    disp = com - com[0]
    return np.sum(disp ** 2, axis=1)


def compute_guest_reorient_acf(
    positions_seq: np.ndarray,
    cell: np.ndarray,
    guest_indices: list[int],
) -> np.ndarray:
    """Compute guest principal-axis orientational ACF |<u(0) . u(t)>| along trajectory."""
    if len(guest_indices) < 2 or len(positions_seq) == 0:
        return np.ones(len(positions_seq), dtype=float)

    unwrapped = unwrap_triclinic_positions(positions_seq, cell)
    axes = []
    for t in range(len(unwrapped)):
        pts = unwrapped[t, guest_indices, :]
        centered = pts - pts.mean(axis=0)
        cov = centered.T @ centered
        _, vecs = np.linalg.eigh(cov)
        u = vecs[:, -1]
        u = u / (np.linalg.norm(u) + 1e-12)
        if axes and np.dot(u, axes[-1]) < 0:
            u = -u
        axes.append(u)
    u_arr = np.asarray(axes)
    return np.abs(u_arr @ u_arr[0])


def compute_host_guest_rdf_and_coord(
    atoms: Atoms,
    is_guest: np.ndarray,
    r_max: float = 8.0,
    n_bins: int = 80,
    coord_cutoff: float = 3.5,
) -> tuple[np.ndarray, np.ndarray, float]:
    """Compute host-guest pair distance histogram and coordination count."""
    host_idx = np.where(~is_guest)[0]
    guest_idx = np.where(is_guest)[0]
    edges = np.linspace(0.0, r_max, n_bins + 1)
    centers = 0.5 * (edges[:-1] + edges[1:])
    if len(host_idx) == 0 or len(guest_idx) == 0:
        return centers, np.zeros_like(centers), 0.0

    _, dists = get_distances(
        atoms.positions[guest_idx],
        atoms.positions[host_idx],
        cell=atoms.cell,
        pbc=atoms.pbc,
    )
    flat = dists.ravel()
    counts, _ = np.histogram(flat[(flat > 1e-6) & (flat <= r_max)], bins=edges)
    # Normalize by guest atom count and shell volume * host number density
    vol = abs(float(np.linalg.det(atoms.cell)))
    rho_host = len(host_idx) / max(vol, 1e-8)
    shell_vol = (4.0 / 3.0) * np.pi * (edges[1:] ** 3 - edges[:-1] ** 3)
    gr = counts / (len(guest_idx) * rho_host * shell_vol + 1e-12)
    coord = float(np.sum(flat <= coord_cutoff) / len(guest_idx))
    return centers, gr, coord
