#!/usr/bin/env bash
#SBATCH --job-name=unmod3_prepare
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=03:00:00
#SBATCH --output=logs/qm/production/unmod3_prepare_%A_%a.out
#SBATCH --error=logs/qm/production/unmod3_prepare_%A_%a.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=dario.walker@students.unibe.ch

set -euo pipefail

cd /data/users/dwalker/Research-Project

export OMP_NUM_THREADS=2
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

PY="/data/users/dwalker/conda-envs/research-project/bin/python"

"$PY" \
  src/qm/xTB_DFT_production/scripts/prepare_three_unmodified_repair_v1.py \
  --index "${SLURM_ARRAY_TASK_ID:?}"
