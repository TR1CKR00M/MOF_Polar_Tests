#!/usr/bin/env bash
#SBATCH --job-name=mof_polar_md_600k
#SBATCH --partition=a100
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=02:00:00
#SBATCH --output=results/logs/md_600k_%j.out
#SBATCH --error=results/logs/md_600k_%j.err

set -euo pipefail

# Adjust these two Python paths to match your HPC conda/venv environments:
#   MACE_PYTHON     : env with mace-torch==0.3.16, graph_longrange==0.4.0, torch-dftd
#   FAIRCHEM_PYTHON : env with fairchem-core (ODAC25 / eSEN)
MACE_PYTHON="${MACE_PYTHON:-python3}"
FAIRCHEM_PYTHON="${FAIRCHEM_PYTHON:-/scratch/jhu/pclancy3/elliot/envs/fairchem/bin/python}"

mkdir -p results/logs
export PYTHONPATH=src
export TORCH_FORCE_NO_WEIGHTS_ONLY_LOAD=1

# 1. MACE family models (GPU via --device auto)
"$MACE_PYTHON" scripts/run_md.py --env configs/env_lock.yaml --md configs/md.yaml --run-id mace_mp0_small --device auto
"$MACE_PYTHON" scripts/run_md.py --env configs/env_mpa_0.yaml --md configs/md.yaml --run-id mace_mpa_0 --device auto
"$MACE_PYTHON" scripts/run_md.py --env configs/env_mp_0b3.yaml --md configs/md.yaml --run-id mace_mp_0b3 --device auto
"$MACE_PYTHON" scripts/run_md.py --env configs/env_omat_0.yaml --md configs/md.yaml --run-id mace_omat_0 --device auto
"$MACE_PYTHON" scripts/run_md.py --env configs/env_polar_1m.yaml --md configs/md.yaml --run-id mace_polar_1m --device auto

# 2. eSEN-ODAC25-Full (GPU via --device auto)
"$FAIRCHEM_PYTHON" scripts/run_md.py --env configs/env_esen_odac25.yaml --md configs/md.yaml --run-id esen_odac25_full --device auto

# 3. Cross-model MD analysis and plots
"$MACE_PYTHON" scripts/analyze_md.py --md configs/md.yaml
