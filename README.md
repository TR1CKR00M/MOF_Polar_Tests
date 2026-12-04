# MOF_Polar

Reproducible diagnostic benchmark for evaluating machine-learning interatomic potentials (MLIPs) on **polar guest adsorption, orientation/displacement perturbations, structural relaxation, and dipole/polarization response** in metal-organic frameworks (MOFs).

## 1. Research Objective & Diagnostic Scope

Short-range, charge-agnostic MLIPs often struggle in nanoporous MOF environments where polar guests (such as $\text{H}_2\text{O}$) experience steep local electric-field gradients near metal nodes or polar functional groups. This repository implements a structured **D1–D2 baseline diagnostic pipeline** designed to:

1. **Benchmark end-to-end inference and relaxation** under locked environments, unified units (`eV`, `Å`, `eV/Å`, `e·Å`), and verified 3D periodic boundary conditions (PBC).
2. **Slice errors across physical regimes** — comparing near-equilibrium states vs. rigid orientation/displacement perturbations vs. strong close-contact polarization vs. multi-guest loading, as well as **Host Framework vs. Guest Molecule** atomic forces.
3. **Quantify relaxation stability and structural drift** using fixed optimizer criteria (`BFGS`, `fmax <= 0.05 eV/Å`, `max_steps = 100`), minimum-image PBC RMSD, and automated Top-K outlier identification.

## 2. Benchmark Dataset Design (36 Configurations)

All reference structures and labels are curated from **ODAC25 Val-Filtered** ([arXiv:2508.03162](https://arxiv.org/abs/2508.03162), VASP 6.3 `PBE+D3(BJ)`, `ISPIN=2`, CC BY 4.0) via `scripts/00_fetch_and_verify_odac25.sh` and `scripts/01_curate_subset.py` (`configs/subset_spec.yaml`).

| Category | Count | Guest Composition | Selection / Generation Rule | Diagnostic Purpose |
| --- | ---: | --- | --- | --- |
| **A — Equilibrium & Empty Host** | 8 | 2 empty hosts + 1 $\text{H}_2\text{O}$ + 5 $\text{CO}_2$ | Empty frameworks (`val/mof`) + lowest-force bound complexes (`fmax <= 0.05 eV/Å`) | Baseline accuracy on relaxed frameworks and low-energy adsorption sites |
| **B — Rigid Perturbations** | 12 | 5 $\text{H}_2\text{O}$ + 7 $\text{CO}_2$ | Fixed host; rigid guest rotations ($30^\circ, 90^\circ, 180^\circ$) and radial translations ($-0.50, +0.60\text{ Å}$) from Category A | Anisotropy of the potential energy surface and relaxation recovery from perturbed orientations |
| **C — Close-Contact / High Polarization** | 10 | 10 $\text{H}_2\text{O}$ | Guest polar atoms within `1.548–2.358 Å` of host metal/polar sites (`<= 3.00 Å` threshold) | Stress-test force direction, curvature, and convergence under strong local electric fields |
| **D — Multi-Guest Co-Adsorption** | 6 | 5 (`2×H2O`) + 1 (`CO2+H2O`) | Two-guest configurations (`n_guests = 2`) across multiple MOFs | Multi-guest dipole coupling and spatial interaction errors |

**Data Integrity Rules:**
- **No cross-supercell total energy comparisons:** Energy errors are normalized to `meV/atom`, and relative energy errors (`meV`) are computed strictly within identical `(system_id, n_atoms)` groups.
- **Explicit Host/Guest Tagging:** Every structure carries per-atom `is_guest` and `guest_mol_id` arrays (`src/mof_polar/io/schema.py`) and passes 3D PBC and `>= 0.75 Å` interatomic distance checks.
- **D2 Relaxation Subset:** 9 representative configurations (`A: 2`, `B: 4`, `C: 3`) are tagged with `d2_relax_candidate = True`.

## 3. Baseline Model Matrix & D1–D2 Results

The model registry (`src/mof_polar/models/registry.py`) supports short-range universal, domain-specialized, and explicit charge/polarizable MLIPs:

| Model | Config | Charge / Polarization Strategy | D1 Overall Energy MAE (`meV/atom`) | D1 Overall Force MAE (`eV/Å`) | D1 Force Cosine Sim (`All` / `Guest`) | D2 Convergence |
| --- | --- | --- | ---: | ---: | ---: | --- |
| **MACE-MP-0 (small)** | `configs/env_lock.yaml` | Short-range local message passing (`PBE+U` + D3), no explicit charge/dipole | `62.19` | `0.1579` | `0.044` / `0.228` | `7/9` (`C_021`, `C_023` failed) |
| **eSEN-ODAC25 (full)** | `configs/env_esen_odac25.yaml` | Domain-aligned short-range (`ODAC25 PBE+D3`), no explicit charge/dipole | `0.254` | `0.0033` | `0.776` / `0.947` | Pending GPU run |
| **MACE-POLAR-1-M** | `configs/env_polar_1m.yaml` | Explicit long-range electrostatics, charge/spin equilibration, dipole output | Planned | Planned | Planned | Planned |

### Key Diagnostic Findings

- **MACE-MP-0 (small)** (`results/reports/d1_d2_diagnosis_mace_mp0_small.md`):
  - Exhibits large framework force errors (`f_mae_host = 0.1585 eV/Å`, `f_cos_all = 0.044`) due to `PBE+U` vs. `PBE+D3(BJ)` functional mismatch on amine-functionalized MOFs.
  - Equilibrium complexes (`A_003`, `A_004`) drift by `0.51–0.66 Å` over 51–89 relaxation steps, and both D2 convergence failures (`C_021`, `C_023`) occur in strong close-contact $\text{H}_2\text{O}$ configurations (`rmsd_guest = 0.81–0.91 Å`).
- **eSEN-ODAC25 (full)** (`results/reports/d1_d2_diagnosis_esen_odac25_full.md`):
  - Reduces overall force MAE by ~48× (`0.1579` → `0.0033 eV/Å`) at ~24× higher CPU inference cost (`14.90 s` vs. `0.62 s` per frame).
  - Despite training on 70M ODAC25 frames, its sharpest guest-force directional drop still occurs in **Category C close-contact $\text{H}_2\text{O}$** (`f_mae_guest = 0.0042 eV/Å`, `f_cos_guest = 0.905` vs. `0.0026 eV/Å`, `0.984` in Category A).

| `MACE-MP-0` Host vs. Guest Forces | `MACE-MP-0` D2 Guest RMSD | `eSEN-ODAC25` Host vs. Guest Forces |
| :---: | :---: | :---: |
| ![MACE-MP-0 Forces](results/figures/mace_mp0_small/host_vs_guest_forces.png) | ![MACE-MP-0 RMSD](results/figures/mace_mp0_small/relaxation_rmsd.png) | ![eSEN-ODAC25 Forces](results/figures/esen_odac25_full/host_vs_guest_forces.png) |

## 4. Repository Structure

```text
MOF_Polar/
├── .github/workflows/ci.yml        # CPU CI: ruff lint + pytest
├── configs/
│   ├── env_lock.yaml               # MACE-MP-0 baseline environment lock
│   ├── env_esen_odac25.yaml        # eSEN-ODAC25 configuration
│   ├── env_polar_1m.yaml           # MACE-POLAR-1-M configuration
│   ├── subset_spec.yaml            # A/B/C/D quotas, thresholds, and D2 picks
│   ├── d1_singlepoint.yaml         # D1 single-point evaluation config
│   └── d2_relax.yaml               # D2 BFGS relaxation and outlier config
├── src/mof_polar/
│   ├── io/schema.py                # PBC-aware guest detection & record validation
│   ├── models/registry.py          # Unified ASE calculator & metadata lock
│   └── metrics/
│       ├── singlepoint.py          # Energy/force slicing (A-D & Host vs. Guest)
│       ├── relaxation.py           # Minimum-image PBC RMSD & guest axis shift
│       └── dipole.py               # Dipole magnitude, angle, and Δμ metrics
├── scripts/
│   ├── 00_fetch_and_verify_odac25.sh
│   ├── 01_curate_subset.py
│   ├── 02_smoke_check.py
│   ├── 03_run_d1_singlepoint.py
│   ├── 04_run_d2_relax.py
│   └── 05_build_d2_report.py
├── results/
│   ├── figures/                    # Diagnostic plots per run_id
│   └── reports/                    # Markdown diagnostic summaries per run_id
├── tests/
│   ├── test_schema_and_units.py
│   └── test_metrics.py
└── pyproject.toml
```

## 5. Quickstart & Reproduction

### Installation

```bash
pip install -e ".[dev]"
# Install baseline MLIP backends as needed:
pip install mace-torch                 # For MACE-MP-0
pip install fairchem-core              # For eSEN-ODAC25 / UMA (requires HF access)
# For MACE-POLAR-1-M:
pip install -U "mace-torch>=0.3.16"
pip install git+https://github.com/WillBaldwin0/graph_electrostatics.git@v0.4.4
```

### Running the D1–D2 Pipeline

```bash
# 1. Download ODAC25 Val-Filtered (12 GB), extract 130 raw frames, and audit schema
./scripts/00_fetch_and_verify_odac25.sh --max-frames 120

# 2. Curate the 36-configuration A/B/C/D benchmark & export per-category CIFs
python3 scripts/01_curate_subset.py --config configs/subset_spec.yaml

# 3. Smoke check (1 frame per category + 3-step relaxation)
python3 scripts/02_smoke_check.py --env configs/env_lock.yaml

# 4. Run D1 single-point, D2 relaxation, and generate diagnostic report
python3 scripts/03_run_d1_singlepoint.py --env configs/env_lock.yaml --run-id mace_mp0_small
python3 scripts/04_run_d2_relax.py --env configs/env_lock.yaml --run-id mace_mp0_small
python3 scripts/05_build_d2_report.py --run-id mace_mp0_small
```

### Development Checks

```bash
ruff check src tests scripts
bash -n scripts/00_fetch_and_verify_odac25.sh
pytest
```
