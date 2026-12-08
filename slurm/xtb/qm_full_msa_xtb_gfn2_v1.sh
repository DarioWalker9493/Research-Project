#!/usr/bin/env bash
#SBATCH --job-name=fullmsa_gfn2_v1
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=24:00:00
#SBATCH --output=logs/qm/production/fullmsa_gfn2_v1_%A_%a.out
#SBATCH --error=logs/qm/production/fullmsa_gfn2_v1_%A_%a.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=dario.walker@students.unibe.ch

set -euo pipefail
cd /data/users/dwalker/Research-Project

PY=/data/users/dwalker/conda-envs/research-project/bin/python
RUNNER=src/qm/xTB_DFT_production/scripts/run_full_msa_xtb_gfn2_v1.py

test -x "$PY"
test -s "$RUNNER"
test -n "${SLURM_ARRAY_TASK_ID:-}"

export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-4}"
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1
export XTB_TIMEOUT_SECONDS="${XTB_TIMEOUT_SECONDS:-82800}"

echo "START FULL_MSA_GFN2 job=${SLURM_JOB_ID} task=${SLURM_ARRAY_TASK_ID} host=$(hostname) date=$(date -Is)"
"$PY" -u "$RUNNER" --task-id "$SLURM_ARRAY_TASK_ID"
echo "END FULL_MSA_GFN2 job=${SLURM_JOB_ID} task=${SLURM_ARRAY_TASK_ID} date=$(date -Is)"
