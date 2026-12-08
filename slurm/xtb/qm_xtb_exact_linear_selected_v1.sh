#!/usr/bin/env bash
#SBATCH --job-name=exact_xtb_v1
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=10:00:00
#SBATCH --output=logs/qm/production/exact_xtb_v1_%A_%a.out
#SBATCH --error=logs/qm/production/exact_xtb_v1_%A_%a.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=dario.walker@students.unibe.ch

set -euo pipefail

PROJECT="/data/users/dwalker/Research-Project"
PYTHON="/data/users/dwalker/conda-envs/research-project/bin/python"

cd "$PROJECT"

export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-4}"
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

SCRIPT="src/qm/xTB_DFT_production/scripts/run_exact_linear_selected_xtb_v1.py"

echo "===== EXACT LINEAR GFN2-xTB RECOVERY ====="
echo "JOB: ${SLURM_JOB_ID}"
echo "ARRAY TASK: ${SLURM_ARRAY_TASK_ID:?}"
echo "START: $(date -Is)"

"$PYTHON" "$SCRIPT" "$SLURM_ARRAY_TASK_ID"

echo "END: $(date -Is)"
