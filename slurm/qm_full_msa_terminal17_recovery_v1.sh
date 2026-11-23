#!/usr/bin/env bash
#SBATCH --job-name=fullmsa_recovery17
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=00:30:00
#SBATCH --array=12,27,44,49,57,63,64,65,69,79,87,98,108,116,121,122%4
#SBATCH --output=logs/qm/production/fullmsa_recovery17_%A_%a.out
#SBATCH --error=logs/qm/production/fullmsa_recovery17_%A_%a.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=dario.walker@students.unibe.ch

set -euo pipefail

PROJECT="/data/users/dwalker/Research-Project"
PYTHON="/data/users/dwalker/conda-envs/research-project/bin/python"

SCRIPT="$PROJECT/src/qm/xTB_DFT_production/scripts/recover_full_msa_terminal17_v1.py"

cd "$PROJECT"

test -x "$PYTHON"
test -s "$SCRIPT"

export OMP_NUM_THREADS=2
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1

echo "===== FULL-MSA TERMINAL RECOVERY ====="
echo "Job: ${SLURM_JOB_ID}"
echo "Task: ${SLURM_ARRAY_TASK_ID}"
echo "Host: $(hostname)"
echo "Start: $(date -Is)"

"$PYTHON" -u "$SCRIPT" \
    --task-id "$SLURM_ARRAY_TASK_ID" \
    --tries 4

echo "End: $(date -Is)"
echo "NO_XTB_EXECUTED"
