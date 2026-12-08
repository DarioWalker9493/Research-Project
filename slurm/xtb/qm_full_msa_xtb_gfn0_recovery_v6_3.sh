#!/usr/bin/env bash
#SBATCH --job-name=fullmsa_gfn0_v6_3
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=96G
#SBATCH --time=1-00:00:00
#SBATCH --array=0-83%84
#SBATCH --output=logs/qm/production/fullmsa_gfn0_v6_3_%A_%a.out
#SBATCH --error=logs/qm/production/fullmsa_gfn0_v6_3_%A_%a.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=dario.walker@students.unibe.ch

set -euo pipefail

cd /data/users/dwalker/Research-Project

PY=/data/users/dwalker/conda-envs/research-project/bin/python
XTB=/data/users/dwalker/conda-envs/research-project/bin/xtb

RUNNER=src/qm/xTB_DFT_production/scripts/plan_run_full_msa_xtb_gfn0_recovery_v6_3.py

[[ -x "$PY" && -x "$XTB" && -s "$RUNNER" ]] || {
    echo "Missing Python/xTB/runner" >&2
    exit 2
}

: "${SLURM_ARRAY_TASK_ID:?Array task ID required}"

ulimit -s unlimited

export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-8}"
export OMP_MAX_ACTIVE_LEVELS=1
export OMP_STACKSIZE=4G
export MKL_NUM_THREADS="${SLURM_CPUS_PER_TASK:-8}"
export OPENBLAS_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1
export XTB_TIMEOUT_SECONDS=82800

exec "$PY" -u "$RUNNER" \
  --task-id "$SLURM_ARRAY_TASK_ID"
