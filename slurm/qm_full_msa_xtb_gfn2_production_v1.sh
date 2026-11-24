#!/usr/bin/env bash
#SBATCH --job-name=fullmsa_gfn2_prod
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=03:00:00
#SBATCH --array=0-86,90-167,169-399,401-997,999-1051,1053-1080,1082-1224%20
#SBATCH --output=logs/qm/production/fullmsa_gfn2_prod_%A_%a.out
#SBATCH --error=logs/qm/production/fullmsa_gfn2_prod_%A_%a.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=dario.walker@students.unibe.ch

set -euo pipefail

PROJECT="/data/users/dwalker/Research-Project"
PYTHON="/data/users/dwalker/conda-envs/research-project/bin/python"
RUNNER="src/qm/xTB_DFT_production/scripts/run_full_msa_xtb_gfn2_v1.py"

cd "$PROJECT"

export OMP_NUM_THREADS=4
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1

# 7.5 h xTB timeout; 8 h SLURM walltime
export XTB_TIMEOUT_SECONDS=27000

echo "===== FULL-MSA GFN2-xTB PRODUCTION ====="
echo "Job: ${SLURM_JOB_ID}"
echo "Task: ${SLURM_ARRAY_TASK_ID}"
echo "Host: $(hostname)"
echo "Start: $(date -Is)"

"$PYTHON" -u "$RUNNER" \
    --task-id "${SLURM_ARRAY_TASK_ID}"

echo "Finished: $(date -Is)"
