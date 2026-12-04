"""Schema validation and host/guest molecular tagging for MOF_Polar."""

from __future__ import annotations

from collections import deque
from typing import Iterable

import numpy as np
from ase import Atoms
from ase.neighborlist import NeighborList, natural_cutoffs

REQUIRED_INFO_KEYS = (
    "config_id",
    "system_id",
    "category",
    "source",
    "dft_functional",
)
VALID_CATEGORIES = ("A", "B", "C", "D")
REQUIRED_ARRAY_KEYS = ("is_guest", "guest_mol_id")

# Common transition/alkaline-earth/main-group MOF node metals
MOF_METALS = {
    "Li", "Be", "Na", "Mg", "Al", "K", "Ca", "Sc", "Ti", "V", "Cr", "Mn",
    "Fe", "Co", "Ni", "Cu", "Zn", "Ga", "Sr", "Y", "Zr", "Nb", "Mo", "Ru",
    "Rh", "Pd", "Ag", "Cd", "In", "Sn", "Ba", "La", "Ce", "Hf", "W", "Bi",
}
POLAR_ANCHOR_ELEMENTS = MOF_METALS | {"O", "N", "F", "Cl", "S"}


def unwrap_molecule_pbc(atoms: Atoms, indices: list[int]) -> np.ndarray:
    """Unwrap a small molecule across periodic boundaries relative to its first atom."""
    pos = atoms.get_positions()
    if len(indices) <= 1 or not np.any(atoms.get_pbc()):
        return pos[indices].copy()

    ref_idx = indices[0]
    unwrapped = np.zeros((len(indices), 3), dtype=float)
    unwrapped[0] = pos[ref_idx]
    for k, idx in enumerate(indices[1:], start=1):
        # Minimum image vector from ref_idx to idx
        vec = atoms.get_distance(ref_idx, idx, mic=True, vector=True)
        unwrapped[k] = pos[ref_idx] + vec
    return unwrapped


def detect_guest_molecules(
    atoms: Atoms,
    target_formulas: Iterable[str] = ("H2O", "CO2", "H3N", "CH4O"),
    bond_scale: float = 1.25,
    max_guest_atoms: int = 12,
) -> tuple[np.ndarray, np.ndarray, list[list[int]]]:
    """Identify discrete guest molecules via PBC-aware covalent neighbor connectivity.

    Returns:
        is_guest: Boolean array of shape (n_atoms,).
        guest_mol_id: Integer array of shape (n_atoms,), -1 for host, 0..K-1 for guests.
        guest_groups: List of atom index lists for each detected guest molecule.
    """
    n_atoms = len(atoms)
    cutoffs = natural_cutoffs(atoms, mult=bond_scale)
    nl = NeighborList(cutoffs, skin=0.0, self_interaction=False, bothways=True)
    nl.update(atoms)

    visited = np.zeros(n_atoms, dtype=bool)
    components: list[list[int]] = []

    for start in range(n_atoms):
        if visited[start]:
            continue
        comp: list[int] = []
        queue = deque([start])
        visited[start] = True
        while queue:
            curr = queue.popleft()
            comp.append(curr)
            neighbors, _ = nl.get_neighbors(curr)
            for nbr in neighbors:
                if not visited[nbr]:
                    visited[nbr] = True
                    queue.append(int(nbr))
        components.append(sorted(comp))

    target_set = set(target_formulas)
    is_guest = np.zeros(n_atoms, dtype=bool)
    guest_mol_id = np.full(n_atoms, -1, dtype=int)
    guest_groups: list[list[int]] = []

    for comp in components:
        if len(comp) <= max_guest_atoms:
            formula = atoms[comp].get_chemical_formula(mode="hill")
            if formula in target_set:
                mol_idx = len(guest_groups)
                guest_groups.append(comp)
                for idx in comp:
                    is_guest[idx] = True
                    guest_mol_id[idx] = mol_idx

    return is_guest, guest_mol_id, guest_groups


def min_interatomic_distance(atoms: Atoms) -> float:
    """Compute minimum pairwise interatomic distance under PBC."""
    if len(atoms) < 2:
        return float("inf")
    dists = atoms.get_all_distances(mic=True)
    np.fill_diagonal(dists, np.inf)
    return float(np.min(dists))


def min_host_guest_distance(
    atoms: Atoms,
    is_guest: np.ndarray,
    polar_only: bool = False,
) -> float:
    """Compute minimum PBC distance between guest atoms and host atoms."""
    guest_idx = np.where(is_guest)[0]
    host_idx = np.where(~is_guest)[0]
    if len(guest_idx) == 0 or len(host_idx) == 0:
        return float("inf")

    if polar_only:
        symbols = np.array(atoms.get_chemical_symbols())
        polar_host = [i for i in host_idx if symbols[i] in POLAR_ANCHOR_ELEMENTS]
        if polar_host:
            host_idx = np.array(polar_host, dtype=int)

    dists = atoms.get_all_distances(mic=True)
    sub = dists[np.ix_(guest_idx, host_idx)]
    return float(np.min(sub))


def validate_atoms_record(
    atoms: Atoms,
    require_pbc: bool = True,
    min_dist_threshold: float = 0.75,
) -> list[str]:
    """Validate required metadata, PBC, masks, and geometry sanity.

    Returns a list of error strings (empty if valid).
    """
    errors: list[str] = []

    for key in REQUIRED_INFO_KEYS:
        if key not in atoms.info or str(atoms.info[key]).strip() == "":
            errors.append(f"Missing required info key: '{key}'")

    cat = atoms.info.get("category")
    if cat is not None and str(cat) not in VALID_CATEGORIES:
        errors.append(f"Invalid category '{cat}'; expected one of {VALID_CATEGORIES}")

    if require_pbc and not np.all(atoms.get_pbc()):
        errors.append(f"Expected full 3D PBC, got pbc={atoms.get_pbc().tolist()}")

    if atoms.cell.volume <= 1e-6:
        errors.append("Unit cell volume is zero or invalid.")

    for arr_key in REQUIRED_ARRAY_KEYS:
        if arr_key not in atoms.arrays:
            errors.append(f"Missing required per-atom array: '{arr_key}'")

    if "is_guest" in atoms.arrays and "guest_mol_id" in atoms.arrays:
        is_g = atoms.arrays["is_guest"].astype(bool)
        mol_id = atoms.arrays["guest_mol_id"]
        if np.any((is_g) & (mol_id < 0)) or np.any((~is_g) & (mol_id >= 0)):
            errors.append("Inconsistent 'is_guest' and 'guest_mol_id' masks.")

    d_min = min_interatomic_distance(atoms)
    if d_min < min_dist_threshold:
        errors.append(f"Atomic overlap detected: min_dist={d_min:.3f} A < {min_dist_threshold:.2f} A")

    return errors
