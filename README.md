# MOF_Polar

Reproducible diagnostic benchmark for evaluating machine-learning interatomic potentials (MLIPs) on **polar guest adsorption, orientation/displacement perturbations, structural relaxation, and 600 K dynamics** in metal-organic frameworks (MOFs).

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
| `scripts/compare_models.py` | Cross-model unified-scale comparison using Scheme A, Scheme B, and correlation metrics (`rho`, `r`) | — |
| `scripts/run_md.py` | Fixed-seed (`1100`) 600 K Langevin NVT MD runner with physical early-stopping criteria | `configs/md.yaml` |
| `scripts/analyze_md.py` | Cross-model MD trajectory analysis (`--tag` supported for 2 ps vs. 200 ps outputs) | `configs/md.yaml` |
| `scripts/submit_md_slurm.sh` | Slurm GPU batch launcher for running all 6 models at 600 K / 2 ps on HPC | `configs/md.yaml` |
| `scripts/submit_md_200ps_slurm.sh` | Slurm GPU array launcher (`--array=0-5`) for 600 K / 200 ps MD on HPC | `configs/md_200ps.yaml` |

### Configs (`configs/`) & Data (`data/`)
| Path | Contents |
| --- | --- |
| `configs/env_lock.yaml` | `MACE-MP-0 (small)` baseline lock (`PBE+U` + D3, `float32`, CPU/auto) |
| `configs/env_mpa_0.yaml` | `MACE-MPA-0 (medium)` foundation lock (`medium-mpa-0` + D3, `float32`) |
| `configs/env_mp_0b3.yaml` | `MACE-MP-0b3 (medium)` foundation lock (`medium-0b3` + D3, `float32`) |
| `configs/env_omat_0.yaml` | `MACE-OMAT-0 (medium)` foundation lock (`medium-omat-0` + D3, `float32`) |
| `configs/env_esen_odac25.yaml` | `eSEN-ODAC25 (full)` lock (`fairchem`, `esen-sm-full-odac25`) |
| `configs/env_polar_1m.yaml` | `MACE-POLAR-1-M` lock (`mace_polar`, `polar-1-m`, explicit electrostatics & dipole output) |
| `configs/subset_spec.yaml` | A/B/C/D quotas, force/distance thresholds, perturbation angles/shifts, and D2 picks |
| `configs/singlepoint.yaml` & `configs/relaxation.yaml` | Single-point evaluation and `BFGS` relaxation settings (`fmax <= 0.05 eV/Å`, `max_steps = 100`) |
| `configs/md.yaml` & `configs/md_200ps.yaml` | 600 K Langevin NVT MD settings (`1.0 fs`, `2000` / `200000` steps, `friction = 0.01`, `seed = 1100`) |
| `data/raw/` & `data/processed/` | Local-only (gitignored) ODAC25 subsets, `d1_d2_subset.extxyz`, `subset_manifest.csv`, and `inspect/cat_{A,B,C,D}/*.cif` |

### Results & Reports (`results/`)
| Artifact | Description |
| --- | --- |
| [`results/reports/cross_model_d1_d2_summary.md`](results/reports/cross_model_d1_d2_summary.md) | **Main comparison report** across all 6 models (raw, element-aligned Scheme B, Scheme A, and correlation metrics) |
| [`results/reports/d1_d2_diagnosis_mace_mp0_small.md`](results/reports/d1_d2_diagnosis_mace_mp0_small.md) | `MACE-MP-0 (small)` single-point, D2 relaxation (`7/9` converged), and Top-5 outlier report |
| [`results/reports/d1_d2_diagnosis_mace_mpa_0.md`](results/reports/d1_d2_diagnosis_mace_mpa_0.md) | `MACE-MPA-0 (medium)` single-point, D2 relaxation (`4/9` converged), and Top-5 outlier report |
| [`results/reports/d1_d2_diagnosis_mace_mp_0b3.md`](results/reports/d1_d2_diagnosis_mace_mp_0b3.md) | `MACE-MP-0b3 (medium)` single-point, D2 relaxation (`5/9` converged), and Top-5 outlier report |
| [`results/reports/d1_d2_diagnosis_mace_omat_0.md`](results/reports/d1_d2_diagnosis_mace_omat_0.md) | `MACE-OMAT-0 (medium)` single-point, D2 relaxation (`6/9` converged), and Top-5 outlier report |
| [`results/reports/d1_d2_diagnosis_esen_odac25_full.md`](results/reports/d1_d2_diagnosis_esen_odac25_full.md) | `eSEN-ODAC25 (full)` single-point, D2 relaxation (`9/9` converged), and Top-5 outlier report |
| [`results/reports/d1_d2_diagnosis_mace_polar_1m.md`](results/reports/d1_d2_diagnosis_mace_polar_1m.md) | `MACE-POLAR-1-M` single-point, D2 relaxation (`6/9` converged), and Top-5 outlier report |
| [`results/reports/cross_model_md200ps_summary.md`](results/reports/cross_model_md200ps_summary.md) | **600 K / 200 ps MD comparison** across all 6 models (survival, host RMSD, guest MSD, RDF, ACF) |
| [`results/reports/cross_model_md_5mace_summary.md`](results/reports/cross_model_md_5mace_summary.md) | **600 K / 2 ps MD comparison** across the 5 completed MACE models |
| `results/figures/cross_model/` | Unified-scale D1–D2 comparison plots (`aligned_energy_mae.png`, `force_and_cosine_comparison.png`) |
| `results/figures/cross_model_md200ps/` | 600 K / 200 ps MD plots (`md_thermo_survival.png`, `md_guest_msd_and_reorient.png`, `md_host_guest_rdf.png`) |
| `results/figures/<run_id>/` | Per-model `host_vs_guest_forces.png` and `relaxation_rmsd.png` |

## 2. Benchmark Dataset Design (36 Configurations)

Curated from **ODAC25 Val-Filtered** ([arXiv:2508.03162](https://arxiv.org/abs/2508.03162), VASP 6.3 `PBE+D3(BJ)`, `ISPIN=2`, CC BY 4.0):

| Category | Count | Guest Composition | Selection / Generation Rule | Diagnostic Purpose |
| --- | ---: | --- | --- | --- |
| **A — Equilibrium & Empty Host** | 8 | 2 empty hosts + 1 $\text{H}_2\text{O}$ + 5 $\text{CO}_2$ | Empty frameworks (`val/mof`) + lowest-force bound complexes (`fmax <= 0.05 eV/Å`) | Baseline accuracy on relaxed frameworks and low-energy adsorption sites |
| **B — Rigid Perturbations** | 12 | 5 $\text{H}_2\text{O}$ + 7 $\text{CO}_2$ | Fixed host; rigid guest rotations ($30^\circ, 90^\circ, 180^\circ$) and radial translations ($-0.50, +0.60\text{ Å}$) from Category A | PES anisotropy, dipole response, and relaxation recovery |
| **C — Close-Contact / High Polarization** | 10 | 10 $\text{H}_2\text{O}$ | Guest polar atoms within `1.548–2.358 Å` of host metal/polar sites (`<= 3.00 Å`) | Force direction, curvature, and convergence under strong local electric fields |
| **D — Multi-Guest Co-Adsorption** | 6 | 5 (`2×H2O`) + 1 (`CO2+H2O`) | Two-guest configurations (`n_guests = 2`) | Multi-guest dipole coupling and long-range interaction errors |

## 3. Baseline Results Summary (6 Models)

| Model | Strategy & Level of Theory | Scheme B Aligned E MAE (`meV/atom`) | Scheme A Rel E MAE (`meV`) | Force RMSE (`meV/Å`) | Force MAE All / Guest (`eV/Å`) | Guest Force Cos | D2 Converged |
| --- | --- | ---: | ---: | ---: | ---: | ---: | :---: |
| **eSEN-ODAC25 (full)** | Domain-aligned short-range (`ODAC25 PBE+D3`) | **`0.143`** | **`63.35`** | **`5.78`** | **`0.0033` / `0.0033`** | **`0.9471`** | **`9/9`** |
| **MACE-MP-0 (small)** | Short-range (`PBE+U` + D3) | `1.811` | `144.50` | `220.75` | `0.1579` / `0.0962` | `0.2277` | `7/9` |
| **MACE-OMAT-0 (medium)** | Short-range (`OMAT24 PBE/PBE+U` + D3) | `3.336` | `208.66` | `264.69` | `0.1889` / `0.0924` | `0.2845` | `6/9` |
| **MACE-POLAR-1-M** | Long-range electrostatics (`OMol25 ωB97M-V`) + dipole | `11.210` | `204.46` | `557.29` | `0.3832` / `0.3644` | `0.0975` | `6/9` |
| **MACE-MP-0b3 (medium)** | Updated `MPtrj` (`PBE+U` + D3) | `2.676` | `188.00` | `183.81` | `0.1246` / `0.0664` | `0.4067` | `5/9` |
| **MACE-MPA-0 (medium)** | `MPtrj + Alexandria` (`PBE+U` + D3) | `1.848` | `232.84` | `179.85` | `0.1261` / `0.0824` | `0.4191` | `4/9` |

- **Static force accuracy decouples from relaxation convergence:** Among universal MACE checkpoints, `MACE-MPA-0` and `MACE-MP-0b3` achieve the lowest force RMSE (`179.85` and `183.81 meV/Å`) and highest guest force cosine (`0.4191` and `0.4067`), yet converge on only `4/9` and `5/9` D2 relaxations—fewer than `MACE-OMAT-0` (`6/9`) and `MACE-MP-0 (small)` (`7/9`).
- **Domain alignment dominates framework accuracy:** `eSEN-ODAC25` achieves `9/9` D2 convergence (`0.0000–0.0004 Å` drift on equilibrium A; full recovery on perturbed B), whereas universal potentials still exhibit large host force errors (`0.125–0.383 eV/Å`) and stall on close-contact Category C structures.
- **Dipole response consistency (`MACE-POLAR-1-M`):** In Category B, $\text{H}_2\text{O}$ rotations ($30^\circ \to 90^\circ \to 180^\circ$) monotonically increase $|\Delta\boldsymbol{\mu}_{\text{pred}}|$ (`0.254` $\to$ `0.562` $\to$ `1.252 e·Å`), while nonpolar $\text{CO}_2$ shows near-zero rotational change (`0.035–0.076 e·Å`) and clear translation-induced polarization (`1.371 e·Å`).

| Unified Energy Scale (Schemes A & B) | Guest Force MAE & Direction by Category |
| :---: | :---: |
| ![Unified Energy](results/figures/cross_model/aligned_energy_mae.png) | ![Forces and Cosine](results/figures/cross_model/force_and_cosine_comparison.png) |

### 600 K / 200 ps Langevin NVT MD (`A_004_ja300034j_si_002_eeen_16`, `seed=1100`)

| Model | Survival / Status | Host RMSD Mean / Max (`Å`) | Min Dist (`Å`) | Mean HG Coord | RDF Peak (`Å` / $g$) | Guest MSD Final / Max (`Å²`) | $D_{\text{eff}}$ (`Å²/ps`) |
| :--- | :--- | :---: | ---: | ---: | :---: | :---: | ---: |
| **MACE-MP-0 (small)** | `200.0 ps` (`completed`) | `2.152` / `2.841` | `0.9163` | `1.18` | `4.75` / `0.782` | `742.18` / `1027.43` | `0.4201` |
| **MACE-MPA-0 (medium)** | `200.0 ps` (`completed`) | `1.507` / `1.999` | `0.9020` | `3.23` | `4.25` / `1.390` | `16.93` / `19.64` | `0.0000` |
| **MACE-MP-0b3 (medium)** | `200.0 ps` (`completed`) | `1.277` / `1.907` | `0.9105` | `3.72` | `4.05` / `1.466` | `19.37` / `166.40` | `0.0000` |
| **MACE-OMAT-0 (medium)** | `200.0 ps` (`completed`) | `2.081` / `4.193` | `0.9199` | `1.88` | `4.15` / `1.333` | `216.85` / `379.17` | `0.2230` |
| **MACE-POLAR-1-M** | `200.0 ps` (`completed`) | `1.602` / `2.777` | `0.9133` | `2.18` | `4.35` / `0.959` | `319.39` / `605.11` | `0.0000` |
| **eSEN-ODAC25 (full)** | `139.0 ps` (`overlap_0.750A`) | `1.582` / `2.657` | `0.7496` | `1.15` | `4.75` / `0.706` | `568.89` / `639.41` | `0.2050` |

- **Static accuracy does not guarantee 600 K dynamical survival:** Despite achieving `9/9` D2 convergence and `5.78 meV/Å` force RMSE, `eSEN-ODAC25` hits an unphysical `0.7496 Å` interatomic overlap at `139.0 ps`, whereas all 5 MACE models complete `200.0 ps` (`min_dist >= 0.902 Å`).
- **Three-way guest mobility split:** `MACE-MPA-0` and `MACE-MP-0b3` keep the guest tightly bound (`coord = 3.23–3.72`, MSD `< 20 Å²` at `200 ps`), `MACE-POLAR-1-M` and `MACE-OMAT-0` show intermediate hopping (`217–319 Å²`), and `MACE-MP-0 (small)` / `eSEN-ODAC25` exhibit weak coordination (`1.15–1.18`) and high pore mobility (`569–742 Å²`).

| 200 ps Thermo & Host Drift | 200 ps Guest Mobility & ACF |
| :---: | :---: |
| ![200 ps Thermo](results/figures/cross_model_md200ps/md_thermo_survival.png) | ![200 ps MSD and ACF](results/figures/cross_model_md200ps/md_guest_msd_and_reorient.png) |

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

# 4. Generate unified cross-model comparison (all 6 models)
python3 scripts/compare_models.py

# 5. Run 600 K MD (2 ps or 200 ps on Slurm GPU array)
sbatch scripts/submit_md_200ps_slurm.sh
PYTHONPATH=src python3 scripts/analyze_md.py --md configs/md_200ps.yaml --tag md200ps \
  --run-ids md200ps_mace_mp0_small md200ps_mace_mpa_0 md200ps_mace_mp_0b3 md200ps_mace_omat_0 md200ps_mace_polar_1m md200ps_esen_odac25_full

# 6. Run local CI checks
ruff check src tests scripts
bash -n scripts/fetch_odac25_sample.sh scripts/submit_md_slurm.sh scripts/submit_md_200ps_slurm.sh
pytest
```
