#!/usr/bin/env bash
#SBATCH --job-name=fullmsa_term150_prep
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=12G
#SBATCH --time=06:00:00
#SBATCH --array=0-149%10
#SBATCH --output=logs/qm/production/fullmsa_term150_prep_%A_%a.out
#SBATCH --error=logs/qm/production/fullmsa_term150_prep_%A_%a.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=dario.walker@students.unibe.ch

set -euo pipefail
PROJECT=/data/users/dwalker/Research-Project
PY=/data/users/dwalker/conda-envs/research-project/bin/python
SCRIPT="$PROJECT/src/qm/xTB_DFT_production/scripts/prepare_full_msa_terminal150_v1.py"

cd "$PROJECT"
[[ -x "$PY" && -s "$SCRIPT" ]] || { echo "Missing interpreter or script" >&2; exit 2; }
: "${SLURM_ARRAY_TASK_ID:?Missing array task ID}"
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-2}"
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1

"$PY" -u "$SCRIPT" --task-id "$SLURM_ARRAY_TASK_ID"
