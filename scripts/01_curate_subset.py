"""Curate the D1-D2 36-configuration MOF + polar guest benchmark subset.

Usage:
    python scripts/01_curate_subset.py --config configs/subset_spec.yaml
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path
from typing import Any

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import numpy as np
import pandas as pd
import yaml
from ase import Atoms
from ase.io import read, write

from mof_polar.io.schema import (
    detect_guest_molecules,
    min_host_guest_distance,
    min_interatomic_distance,
    unwrap_molecule_pbc,
    validate_atoms_record,
)

SUPPORTED_EXTENSIONS = {".extxyz", ".xyz", ".traj", ".cif"}


def _get_fmax(atoms: Atoms) -> float | None:
    """Extract reference max atomic force (eV/A) if available."""
    try:
        forces = atoms.get_forces()
        return float(np.max(np.linalg.norm(forces, axis=1)))
    except Exception:
        if "forces" in atoms.arrays:
            forces = atoms.arrays["forces"]
            return float(np.max(np.linalg.norm(forces, axis=1)))
        return None


def _get_energy(atoms: Atoms) -> float | None:
    """Extract reference total energy (eV) if available."""
    try:
        return float(atoms.get_potential_energy())
    except Exception:
        if "energy" in atoms.info:
            return float(atoms.info["energy"])
        return None


def _rotation_matrix_axis_angle(axis: np.ndarray, angle_deg: float) -> np.ndarray:
    """Rodrigues' rotation matrix for a 3D unit axis and angle in degrees."""
    axis = axis / np.linalg.norm(axis)
    theta = np.deg2rad(angle_deg)
    k = np.array([
        [0.0, -axis[2], axis[1]],
        [axis[2], 0.0, -axis[0]],
        [-axis[1], axis[0], 0.0],
    ])
    return np.eye(3) + np.sin(theta) * k + (1.0 - np.cos(theta)) * (k @ k)


def load_raw_candidates(raw_dirs: list[str], spec: dict[str, Any]) -> list[dict[str, Any]]:
    """Scan raw directories and annotate each frame with host/guest and geometry metadata."""
    candidates: list[dict[str, Any]] = []
    gd_cfg = spec["guest_detection"]
    geom_cfg = spec["geometry_checks"]

    for dir_str in raw_dirs:
        root = Path(dir_str)
        if not root.exists():
            continue
        for file_path in sorted(root.rglob("*")):
            if file_path.suffix.lower() not in SUPPORTED_EXTENSIONS:
                continue
            try:
                frames = read(file_path, index=":")
            except Exception as exc:
                print(f"[WARN] Skipping unreadable file {file_path}: {exc}")
                continue
            if isinstance(frames, Atoms):
                frames = [frames]

            system_id = file_path.stem
            for frame_idx, atoms in enumerate(frames):
                if geom_cfg.get("require_pbc", True) and not np.all(atoms.get_pbc()):
                    continue
                if min_interatomic_distance(atoms) < geom_cfg["min_interatomic_dist_A"]:
                    continue

                is_guest, guest_mol_id, guest_groups = detect_guest_molecules(
                    atoms,
                    target_formulas=gd_cfg["target_formulas"],
                    bond_scale=gd_cfg["bond_scale"],
                    max_guest_atoms=gd_cfg["max_guest_atoms"],
                )
                atoms.arrays["is_guest"] = is_guest
                atoms.arrays["guest_mol_id"] = guest_mol_id

                guest_formulas = [
                    atoms[grp].get_chemical_formula(mode="hill") for grp in guest_groups
                ]
                fmax = _get_fmax(atoms)
                energy = _get_energy(atoms)
                d_polar = min_host_guest_distance(atoms, is_guest, polar_only=True)
                d_all = min_host_guest_distance(atoms, is_guest, polar_only=False)

                forces_arr = None
                try:
                    forces_arr = np.asarray(atoms.get_forces(), dtype=float)
                except Exception:
                    if "forces" in atoms.arrays:
                        forces_arr = np.asarray(atoms.arrays["forces"], dtype=float)

                candidates.append({
                    "atoms": atoms,
                    "system_id": str(atoms.info.get("system_id", system_id)),
                    "source_file": str(file_path),
                    "source_frame_idx": frame_idx,
                    "n_atoms": len(atoms),
                    "n_guests": len(guest_groups),
                    "guest_groups": guest_groups,
                    "guest_formula": "+".join(sorted(set(guest_formulas))) if guest_formulas else "none",
                    "fmax": fmax,
                    "energy": energy,
                    "forces_arr": forces_arr,
                    "min_polar_dist_A": d_polar,
                    "min_host_guest_dist_A": d_all,
                })
    return candidates


def generate_category_b_perturbations(
    base_records: list[dict[str, Any]],
    spec: dict[str, Any],
    rng: np.random.Generator,
) -> list[dict[str, Any]]:
    """Generate rigid-body rotation and translation perturbations from Category A complexes."""
    b_cfg = spec["category_b_perturbations"]
    min_dist_allowed = spec["geometry_checks"]["min_interatomic_dist_A"]
    rotations = b_cfg["rotations_deg"]
    translations = b_cfg["translations_A"]
    target_count = spec["quotas"]["B_perturbed"]

    bound_bases = [r for r in base_records if r["n_guests"] >= 1][: b_cfg["num_base_configs"]]
    perturbed: list[dict[str, Any]] = []

    for base in bound_bases:
        base_atoms: Atoms = base["atoms"]
        guest_idx = base["guest_groups"][0]  # Perturb primary guest molecule
        unwrapped_guest = unwrap_molecule_pbc(base_atoms, guest_idx)
        masses = base_atoms.get_masses()[guest_idx]
        com = np.average(unwrapped_guest, axis=0, weights=masses)

        # Axis pointing from nearest host atom toward guest COM
        host_idx = np.where(~base_atoms.arrays["is_guest"])[0]
        host_pos = base_atoms.get_positions()[host_idx]
        dists = np.linalg.norm(host_pos - com, axis=1)
        nearest_host = host_pos[int(np.argmin(dists))]
        radial_axis = com - nearest_host
        if np.linalg.norm(radial_axis) < 1e-6:
            radial_axis = np.array([0.0, 0.0, 1.0])
        radial_axis = radial_axis / np.linalg.norm(radial_axis)

        # Orthogonal axis for rotation
        ortho_axis = np.cross(radial_axis, np.array([1.0, 0.0, 0.0]))
        if np.linalg.norm(ortho_axis) < 1e-3:
            ortho_axis = np.cross(radial_axis, np.array([0.0, 1.0, 0.0]))
        ortho_axis = ortho_axis / np.linalg.norm(ortho_axis)

        # 1. Rigid rotations
        for deg in rotations:
            if len(perturbed) >= target_count:
                break
            new_atoms = base_atoms.copy()
            # Clear stale DFT energy/forces since geometry changed
            new_atoms.calc = None
            new_atoms.info.pop("energy", None)
            new_atoms.arrays.pop("forces", None)

            rot = _rotation_matrix_axis_angle(ortho_axis, float(deg))
            shifted = (unwrapped_guest - com) @ rot.T + com
            pos = new_atoms.get_positions()
            pos[guest_idx] = shifted
            new_atoms.set_positions(pos)
            new_atoms.wrap()

            if min_interatomic_distance(new_atoms) >= min_dist_allowed:
                perturbed.append({
                    **base,
                    "atoms": new_atoms,
                    "sub_type": f"rot_{int(deg)}deg",
                    "fmax": None,
                    "energy": None,
                    "min_polar_dist_A": min_host_guest_distance(
                        new_atoms, new_atoms.arrays["is_guest"], polar_only=True
                    ),
                    "min_host_guest_dist_A": min_host_guest_distance(
                        new_atoms, new_atoms.arrays["is_guest"], polar_only=False
                    ),
                })

        # 2. Rigid translations
        for shift_a in translations:
            if len(perturbed) >= target_count:
                break
            new_atoms = base_atoms.copy()
            new_atoms.calc = None
            new_atoms.info.pop("energy", None)
            new_atoms.arrays.pop("forces", None)

            pos = new_atoms.get_positions()
            pos[guest_idx] = unwrapped_guest + float(shift_a) * radial_axis
            new_atoms.set_positions(pos)
            new_atoms.wrap()

            if min_interatomic_distance(new_atoms) >= min_dist_allowed:
                perturbed.append({
                    **base,
                    "atoms": new_atoms,
                    "sub_type": f"trans_{shift_a:+.2f}A",
                    "fmax": None,
                    "energy": None,
                    "min_polar_dist_A": min_host_guest_distance(
                        new_atoms, new_atoms.arrays["is_guest"], polar_only=True
                    ),
                    "min_host_guest_dist_A": min_host_guest_distance(
                        new_atoms, new_atoms.arrays["is_guest"], polar_only=False
                    ),
                })

    rng.shuffle(perturbed)
    return perturbed[:target_count]


def curate_subset(spec: dict[str, Any]) -> tuple[list[Atoms], pd.DataFrame]:
    """Select A/C/D records, synthesize B perturbations, and tag D2 relaxation picks."""
    rng = np.random.default_rng(spec["seed"])
    candidates = load_raw_candidates(spec["input"]["raw_dirs"], spec)
    if not candidates:
        raise RuntimeError(
            "No valid structures found in raw_dirs. Place ODAC23/QMOF files in data/raw/ first."
        )

    quotas = spec["quotas"]
    thresh = spec["classification_thresholds"]
    used_keys: set[tuple[str, int]] = set()

    def _mark_used(rec: dict[str, Any]) -> None:
        used_keys.add((rec["source_file"], rec["source_frame_idx"]))

    def _is_unused(rec: dict[str, Any]) -> bool:
        return (rec["source_file"], rec["source_frame_idx"]) not in used_keys

    # Category A: empty hosts + low-force single-guest equilibrium states
    empty_hosts = [r for r in candidates if r["n_guests"] == 0]
    eq_bound = [
        r for r in candidates
        if r["n_guests"] == 1
        and (r["fmax"] is None or r["fmax"] <= thresh["eq_fmax_eV_A"])
    ]
    eq_bound.sort(key=lambda r: (r["fmax"] if r["fmax"] is not None else 0.0))
    cat_a = empty_hosts[: max(1, quotas["A_equilibrium"] // 3)] + eq_bound
    cat_a = cat_a[: quotas["A_equilibrium"]]
    for r in cat_a:
        r["category"] = "A"
        r["sub_type"] = "empty_host" if r["n_guests"] == 0 else "low_energy_bound"
        _mark_used(r)

    # Category B: rigid perturbations from Category A bound complexes
    cat_b = generate_category_b_perturbations(cat_a, spec, rng)
    for r in cat_b:
        r["category"] = "B"

    # Category C: close-contact / high-polarization states
    cat_c_pool = [
        r for r in candidates
        if _is_unused(r)
        and r["n_guests"] >= 1
        and r["min_polar_dist_A"] <= thresh["close_contact_max_A"]
    ]
    cat_c_pool.sort(key=lambda r: r["min_polar_dist_A"])
    cat_c = cat_c_pool[: quotas["C_close_contact"]]
    for r in cat_c:
        r["category"] = "C"
        r["sub_type"] = "close_contact_polar"
        _mark_used(r)

    # Category D: multi-guest loading or pore-center spatial comparisons
    cat_d_multi = [r for r in candidates if _is_unused(r) and r["n_guests"] >= 2]
    cat_d_center = [
        r for r in candidates
        if _is_unused(r)
        and r["n_guests"] == 1
        and r["min_host_guest_dist_A"] >= thresh["pore_center_min_A"]
    ]
    cat_d = (cat_d_multi + cat_d_center)[: quotas["D_multi_or_spatial"]]
    for r in cat_d:
        r["category"] = "D"
        r["sub_type"] = "multi_guest" if r["n_guests"] >= 2 else "pore_center"
        _mark_used(r)

    all_selected = cat_a + cat_b + cat_c + cat_d

    # Tag D2 relaxation representatives
    d2_quotas = spec["d2_relaxation_selection"]
    d2_counts = {"A": 0, "B": 0, "C": 0, "D": 0}
    d2_limits = {
        "A": d2_quotas["A_equilibrium"],
        "B": d2_quotas["B_perturbed"],
        "C": d2_quotas["C_close_contact"],
        "D": 0,
    }

    curated_atoms: list[Atoms] = []
    manifest_rows: list[dict[str, Any]] = []
    inspect_root = Path(spec["output"]["inspect_dir"])

    for idx, rec in enumerate(all_selected, start=1):
        cat = rec["category"]
        config_id = f"{cat}_{idx:03d}_{rec['system_id']}"
        atoms: Atoms = rec["atoms"].copy()
        atoms.calc = None
        if rec.get("energy") is not None:
            atoms.info["energy"] = float(rec["energy"])
        if rec.get("forces_arr") is not None and rec.get("energy") is not None:
            atoms.arrays["forces"] = np.asarray(rec["forces_arr"], dtype=float)
        atoms.info["config_id"] = config_id
        atoms.info["system_id"] = rec["system_id"]
        atoms.info["category"] = cat
        atoms.info["sub_type"] = rec["sub_type"]
        atoms.info["source"] = Path(rec["source_file"]).parts[2] if len(Path(rec["source_file"]).parts) > 2 else "raw"
        atoms.info["dft_functional"] = spec["input"]["default_dft_functional"]

        is_d2 = False
        if d2_counts[cat] < d2_limits[cat] and rec["n_guests"] >= 1:
            is_d2 = True
            d2_counts[cat] += 1
        atoms.info["d2_relax_candidate"] = is_d2

        errs = validate_atoms_record(
            atoms,
            require_pbc=spec["geometry_checks"]["require_pbc"],
            min_dist_threshold=spec["geometry_checks"]["min_interatomic_dist_A"],
        )
        if errs:
            raise ValueError(f"Validation failed for {config_id}: {errs}")

        curated_atoms.append(atoms)

        # Export per-category CIF for effortless visual inspection in VESTA/OVITO/ASE GUI
        cat_dir = inspect_root / f"cat_{cat}"
        cat_dir.mkdir(parents=True, exist_ok=True)
        write(cat_dir / f"{config_id}.cif", atoms)

        manifest_rows.append({
            "config_id": config_id,
            "system_id": rec["system_id"],
            "category": cat,
            "sub_type": rec["sub_type"],
            "n_atoms": rec["n_atoms"],
            "n_guests": rec["n_guests"],
            "guest_formula": rec["guest_formula"],
            "min_host_guest_dist_A": round(rec["min_host_guest_dist_A"], 3)
            if np.isfinite(rec["min_host_guest_dist_A"]) else None,
            "min_polar_dist_A": round(rec["min_polar_dist_A"], 3)
            if np.isfinite(rec["min_polar_dist_A"]) else None,
            "ref_fmax_eV_A": round(rec["fmax"], 4) if rec["fmax"] is not None else None,
            "needs_dft_ref": rec["energy"] is None or rec["fmax"] is None,
            "d2_relax_candidate": is_d2,
            "source_file": rec["source_file"],
            "source_frame_idx": rec["source_frame_idx"],
            "manual_verified": False,
        })

    return curated_atoms, pd.DataFrame(manifest_rows)


def main() -> None:
    parser = argparse.ArgumentParser(description="Curate D1-D2 MOF + polar guest subset.")
    parser.add_argument("--config", default="configs/subset_spec.yaml", help="Path to subset_spec.yaml")
    args = parser.parse_args()

    with open(args.config, "r", encoding="utf-8") as f:
        spec = yaml.safe_load(f)

    atoms_list, manifest_df = curate_subset(spec)
    out_extxyz = Path(spec["output"]["extxyz_path"])
    out_manifest = Path(spec["output"]["manifest_path"])
    out_extxyz.parent.mkdir(parents=True, exist_ok=True)

    write(out_extxyz, atoms_list, format="extxyz")
    manifest_df.to_csv(out_manifest, index=False)
    print(f"Curated {len(atoms_list)} configurations -> {out_extxyz}")
    print(f"Manifest saved -> {out_manifest}")
    print(manifest_df["category"].value_counts().sort_index())


if __name__ == "__main__":
    main()
