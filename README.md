# MOF_Polar

Reproducible diagnostic benchmark for evaluating machine-learning interatomic potentials (MLIPs) on **polar guest adsorption, orientation/displacement perturbations, structural relaxation, and dipole/polarization response** in metal-organic frameworks (MOFs).

## 1. Quick Navigation: Where Everything Lives

### Scripts (`scripts/`)
| Script | Purpose | Primary Config |
| --- | --- | --- |
| `scripts/fetch_odac25_sample.sh` | Download `ODAC25 Val-Filtered`, extract balanced $\text{H}_2\text{O}$/$\text{CO}_2$ + empty-MOF sample, and audit schema | — |
| `scripts/curate_subset.py` | Curate the 36-config A/B/C/D benchmark, synthesize rigid perturbations, and export per-category CIFs | `configs/subset_spec.yaml` |
| `scripts/smoke_check.py` | Minimal end-to-end check (1 frame per category + 3-step relaxation) | `configs/env_lock.yaml`, `configs/singlepoint.yaml` |
| `scripts/run_singlepoint.py` | Full single-point energy/force/dipole inference and Host-vs.-Guest error slicing | `configs/singlepoint.yaml` |
| `scripts/run_relaxation.py` | Fixed-criterion `BFGS` structure relaxation (`--resume` and `--config-ids` supported) and outlier ranking | `configs/relaxation.yaml` |
| `scripts/build_run_report.py` | Per-run diagnostic figures and Markdown report (including Category B dipole shifts when available) | — |
| `scripts/compare_models.py` | Cross-model unified-scale comparison using Scheme A (relative energy) and Scheme B (element-shift alignment) | — |

### Configs (`configs/`) & Data (`data/`)
| Path | Contents |
| --- | --- |
| `configs/env_lock.yaml` | `MACE-MP-0 (small)` baseline lock (`PBE+U` + D3, `float32`, CPU) |
| `configs/env_esen_odac25.yaml` | `eSEN-ODAC25 (full)` lock (`fairchem`, `esen-sm-full-odac25`, CPU) |
| `configs/env_polar_1m.yaml` | `MACE-POLAR-1-M` lock (`mace_polar`, `polar-1-m`, explicit electrostatics & dipole output) |
| `configs/subset_spec.yaml` | A/B/C/D quotas, force/distance thresholds, perturbation angles/shifts, and D2 picks |
| `configs/singlepoint.yaml` & `configs/relaxation.yaml` | Single-point evaluation and `BFGS` relaxation settings (`fmax <= 0.05 eV/Å`, `max_steps = 100`) |
| `data/raw/` & `data/processed/` | Local-only (gitignored) ODAC25 subsets, `d1_d2_subset.extxyz`, `subset_manifest.csv`, and `inspect/cat_{A,B,C,D}/*.cif` |

### Results & Reports (`results/`)
| Artifact | Description |
| --- | --- |
| [`results/reports/cross_model_d1_d2_summary.md`](results/reports/cross_model_d1_d2_summary.md) | **Main comparison report** across all 3 models (raw, element-aligned Scheme B, and relative Scheme A metrics) |
| [`results/reports/d1_d2_diagnosis_mace_mp0_small.md`](results/reports/d1_d2_diagnosis_mace_mp0_small.md) | `MACE-MP-0 (small)` single-point, D2 relaxation, and Top-5 outlier report |
| [`results/reports/d1_d2_diagnosis_esen_odac25_full.md`](results/reports/d1_d2_diagnosis_esen_odac25_full.md) | `eSEN-ODAC25 (full)` single-point, D2 relaxation (`9/9` converged), and Top-5 outlier report |
| [`results/reports/d1_d2_diagnosis_mace_polar_1m.md`](results/reports/d1_d2_diagnosis_mace_polar_1m.md) | `MACE-POLAR-1-M` single-point, D2 relaxation, and Top-5 outlier report |
| `results/figures/cross_model/` | Unified-scale comparison plots (`aligned_energy_mae.png`, `force_and_cosine_comparison.png`) |
| `results/figures/<run_id>/` | Per-model `host_vs_guest_forces.png` and `relaxation_rmsd.png` |

## 2. Benchmark Dataset Design (36 Configurations)

Curated from **ODAC25 Val-Filtered** ([arXiv:2508.03162](https://arxiv.org/abs/2508.03162), VASP 6.3 `PBE+D3(BJ)`, `ISPIN=2`, CC BY 4.0):

| Category | Count | Guest Composition | Selection / Generation Rule | Diagnostic Purpose |
| --- | ---: | --- | --- | --- |
| **A — Equilibrium & Empty Host** | 8 | 2 empty hosts + 1 $\text{H}_2\text{O}$ + 5 $\text{CO}_2$ | Empty frameworks (`val/mof`) + lowest-force bound complexes (`fmax <= 0.05 eV/Å`) | Baseline accuracy on relaxed frameworks and low-energy adsorption sites |
| **B — Rigid Perturbations** | 12 | 5 $\text{H}_2\text{O}$ + 7 $\text{CO}_2$ | Fixed host; rigid guest rotations ($30^\circ, 90^\circ, 180^\circ$) and radial translations ($-0.50, +0.60\text{ Å}$) from Category A | PES anisotropy, dipole response, and relaxation recovery |
| **C — Close-Contact / High Polarization** | 10 | 10 $\text{H}_2\text{O}$ | Guest polar atoms within `1.548–2.358 Å` of host metal/polar sites (`<= 3.00 Å`) | Force direction, curvature, and convergence under strong local electric fields |
| **D — Multi-Guest Co-Adsorption** | 6 | 5 (`2×H2O`) + 1 (`CO2+H2O`) | Two-guest configurations (`n_guests = 2`) | Multi-guest dipole coupling and long-range interaction errors |

## 3. Baseline Results Summary

| Model | Strategy & Level of Theory | Scheme B Aligned Energy MAE (`meV/atom`) | Scheme A Relative Energy MAE (`meV`) | Force MAE All / Guest (`eV/Å`) | Guest Force Cosine Sim | D2 Convergence | Mean Time / Frame |
| --- | --- | ---: | ---: | ---: | ---: | :---: | ---: |
| **MACE-MP-0 (small)** | Short-range (`PBE+U` + D3), no explicit charge/dipole | `1.81` | `144.5` | `0.1579` / `0.0962` | `0.228` | `7/9` | `0.62 s` |
| **eSEN-ODAC25 (full)** | Domain-aligned short-range (`ODAC25 PBE+D3`), no explicit charge/dipole | **`0.14`** | **`63.4`** | **`0.0033` / `0.0033`** | **`0.947`** | **`9/9`** | `14.90 s` |
| **MACE-POLAR-1-M** | Explicit long-range electrostatics (`OMol25 ωB97M-V`) + dipole output | `11.21` | `204.5` | `0.3832` / `0.3644` | `0.097` | `6/9` | `7.46 s` |

- **Domain alignment dominates framework accuracy:** `eSEN-ODAC25` reduces overall force MAE by ~48× vs. `MACE-MP-0` and achieves `9/9` D2 relaxation convergence (including `0.0000–0.0004 Å` guest drift on `A_003`/`A_004` and full recovery of perturbed `B_009`–`B_012`), whereas `MACE-MP-0` and `MACE-POLAR-1-M` suffer from out-of-domain framework errors (`f_mae_host = 0.1585` and `0.3829 eV/Å`) and stall on close-contact `C_021`/`C_023`.
- **Short-range limits remain visible in Categories C and D:** Even with 70M ODAC25 frames, `eSEN-ODAC25` experiences its sharpest guest-force directional drop in close-contact $\text{H}_2\text{O}$ (`Category_C`: `f_cos_guest = 0.905` vs. `0.984` in `Category_A`) and a ~3× jump in relative energy error on dual-guest `Category_D` (`115.2 meV` vs. `31.7–38.7 meV`).
- **Dipole response consistency (`MACE-POLAR-1-M`):** In Category B, $\text{H}_2\text{O}$ rotations ($30^\circ \to 90^\circ \to 180^\circ$) monotonically increase $|\Delta\boldsymbol{\mu}_{\text{pred}}|$ (`0.254` $\to$ `0.562` $\to$ `1.252 e·Å`), while nonpolar $\text{CO}_2$ shows near-zero rotational change (`0.035–0.076 e·Å`) and clear translation-induced polarization (`1.371 e·Å`).

| Unified Energy Scale (Schemes A & B) | Guest Force MAE & Direction by Category |
| :---: | :---: |
| ![Unified Energy](results/figures/cross_model/aligned_energy_mae.png) | ![Forces and Cosine](results/figures/cross_model/force_and_cosine_comparison.png) |

## 4. Quickstart & Reproduction

```bash
# 1. Install package and dev tools
pip install -e ".[dev]"

# 2. Curate 36-config benchmark from ODAC25 Val-Filtered
./scripts/fetch_odac25_sample.sh --max-frames 120
python3 scripts/curate_subset.py --config configs/subset_spec.yaml

# 3. Run smoke check, single-point, relaxation, and per-run report
python3 scripts/smoke_check.py --env configs/env_lock.yaml
python3 scripts/run_singlepoint.py --env configs/env_lock.yaml --run-id mace_mp0_small
python3 scripts/run_relaxation.py --env configs/env_lock.yaml --run-id mace_mp0_small
python3 scripts/build_run_report.py --run-id mace_mp0_small

# 4. Generate unified cross-model comparison
python3 scripts/compare_models.py --run-ids mace_mp0_small esen_odac25_full mace_polar_1m

# 5. Run local CI checks
ruff check src tests scripts
bash -n scripts/fetch_odac25_sample.sh
pytest
```
