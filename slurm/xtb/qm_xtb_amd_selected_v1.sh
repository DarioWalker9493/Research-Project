#!/usr/bin/env bash
#SBATCH --partition=pibu_el8
#SBATCH --job-name=amd_xtb_sel
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=10:00:00
#SBATCH --output=logs/qm/production/amd_xtb_sel_%A_%a.out
#SBATCH --error=logs/qm/production/amd_xtb_sel_%A_%a.err

set -euo pipefail

cd /data/users/dwalker/Research-Project

export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-4}"
export MKL_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1

PY="/data/users/dwalker/conda-envs/research-project/bin/python"

SCRIPT="src/qm/xTB_DFT_production/scripts/run_amd_linear_selected_xtb_v1.py"

"$PY" "$SCRIPT" "${SLURM_ARRAY_TASK_ID:?}"
