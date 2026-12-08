#!/usr/bin/env bash
#SBATCH --job-name=mof_polar_md_200ps
#SBATCH --partition=a100
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=24:00:00
#SBATCH --array=0-5
#SBATCH --output=results/logs/md_200ps_%A_%a.out
#SBATCH --error=results/logs/md_200ps_%A_%a.err

set -euo pipefail

MACE_PYTHON="${MACE_PYTHON:-/home/jhu/ywu366/venvs/mace-md/bin/python}"
FAIRCHEM_PYTHON="${FAIRCHEM_PYTHON:-/scratch/jhu/pclancy3/elliot/envs/fairchem311/bin/python}"

mkdir -p results/logs
export PYTHONPATH=src
export TORCH_FORCE_NO_WEIGHTS_ONLY_LOAD=1

RUN_IDS=(
  "md200ps_mace_mp0_small"
  "md200ps_mace_mpa_0"
  "md200ps_mace_mp_0b3"
  "md200ps_mace_omat_0"
  "md200ps_mace_polar_1m"
  "md200ps_esen_odac25_full"
)
ENV_CFGS=(
  "configs/env_lock.yaml"
  "configs/env_mpa_0.yaml"
  "configs/env_mp_0b3.yaml"
  "configs/env_omat_0.yaml"
  "configs/env_polar_1m.yaml"
  "configs/env_esen_odac25.yaml"
)
PY_BINS=(
  "$MACE_PYTHON"
  "$MACE_PYTHON"
  "$MACE_PYTHON"
  "$MACE_PYTHON"
  "$MACE_PYTHON"
  "$FAIRCHEM_PYTHON"
)

IDX="${SLURM_ARRAY_TASK_ID}"
echo "[INFO] Array task $IDX -> run_id=${RUN_IDS[$IDX]}, env=${ENV_CFGS[$IDX]}"

"${PY_BINS[$IDX]}" scripts/run_md.py \
  --env "${ENV_CFGS[$IDX]}" \
  --md configs/md_200ps.yaml \
  --run-id "${RUN_IDS[$IDX]}" \
  --device auto
