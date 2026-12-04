# MOF_Polar

Baseline diagnostic benchmark for machine-learning interatomic potentials (MLIPs) on polar guest molecules in metal-organic frameworks (MOFs), focusing on adsorption energetics, guest orientation/displacement perturbations, relaxation behavior, and dipole/polarization response.

## Repository Layout

- `Plans/`: Experiment design specifications (D1–D2 baseline diagnostics).
- `configs/`: Environment locks, subset sampling specifications, and D1/D2 run configurations.
- `data/`: Raw external subsets (`data/raw/`) and curated `extxyz` benchmarks (`data/processed/`).
- `src/mof_polar/`: Core Python package (`io/`, `models/`, `metrics/`).
- `scripts/`: Step-by-step D1–D2 execution and reporting scripts.
- `results/`: Run-isolated outputs (`raw/`, `processed/`, `figures/`, `reports/`).
- `tests/`: Unit tests for schema validation, unit consistency, and metric calculations.

## Development Checks

```bash
ruff check src tests scripts
pytest
```
