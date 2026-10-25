#!/usr/bin/env bash
#SBATCH --job-name=unmod_scc_v1
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=1-00:00:00
#SBATCH --output=logs/qm/production/unmod_scc_v1_%A_%a.out
#SBATCH --error=logs/qm/production/unmod_scc_v1_%A_%a.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=dario.walker@students.unibe.ch

set -euo pipefail

cd /data/users/dwalker/Research-Project

export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-4}"
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

PY="/data/users/dwalker/conda-envs/research-project/bin/python"

echo "===== UNMODIFIED SCC RECOVERY ====="
echo "Job: ${SLURM_JOB_ID}"
echo "Array index: ${SLURM_ARRAY_TASK_ID:?}"
echo "Started: $(date -Is)"

"$PY" \
  src/qm/xTB_DFT_production/scripts/run_unmodified_trajectory_scc_array_v1.py \
  "$SLURM_ARRAY_TASK_ID"

echo "Finished: $(date -Is)"
