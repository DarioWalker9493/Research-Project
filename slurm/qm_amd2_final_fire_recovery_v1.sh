#!/usr/bin/env bash
#SBATCH --job-name=amd2_final_fire
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=07:00:00
#SBATCH --array=0-1%2
#SBATCH --output=logs/qm/recovery/amd2_final_fire_%A_%a.out
#SBATCH --error=logs/qm/recovery/amd2_final_fire_%A_%a.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=dario.walker@students.unibe.ch

set -euo pipefail
cd /data/users/dwalker/Research-Project

export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK}"
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

/data/users/dwalker/conda-envs/research-project/bin/python -u \
  src/qm/xTB_DFT_production/scripts/run_amd2_final_fire_recovery_v1.py \
  "${SLURM_ARRAY_TASK_ID}"
