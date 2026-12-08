#!/usr/bin/env bash
#SBATCH --job-name=unmod3_xtb
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=12:00:00
#SBATCH --output=logs/qm/production/unmod3_xtb_%A_%a.out
#SBATCH --error=logs/qm/production/unmod3_xtb_%A_%a.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=dario.walker@students.unibe.ch

set -euo pipefail

cd /data/users/dwalker/Research-Project

export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-4}"
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

PY="/data/users/dwalker/conda-envs/research-project/bin/python"

echo "===== THREE UNMODIFIED xTB RECOVERIES ====="
echo "Job: ${SLURM_JOB_ID}"
echo "Array index: ${SLURM_ARRAY_TASK_ID:?}"
echo "Start: $(date -Is)"

"$PY" \
  src/qm/xTB_DFT_production/scripts/run_three_unmodified_xtb_v1.py \
  "${SLURM_ARRAY_TASK_ID}"

echo "End: $(date -Is)"
