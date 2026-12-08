#!/usr/bin/env bash
#SBATCH --job-name=amd12_restart_v3
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=01:00:00
#SBATCH --output=logs/qm/production/amd12_restart_v3_%A_%a.out
#SBATCH --error=logs/qm/production/amd12_restart_v3_%A_%a.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=dario.walker@students.unibe.ch

set -euo pipefail

cd /data/users/dwalker/Research-Project

export OMP_NUM_THREADS=4
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

/data/users/dwalker/conda-envs/research-project/bin/python \
  src/qm/xTB_DFT_production/scripts/run_amd22_restart_last_v3.py \
  "${SLURM_ARRAY_TASK_ID:?}"
