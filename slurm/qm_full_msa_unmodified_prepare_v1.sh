#!/usr/bin/env bash

#SBATCH --job-name=fullmsa_unmod_prep
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=12G
#SBATCH --time=02:00:00
#SBATCH --array=0-1021%30
#SBATCH --output=logs/qm/production/fullmsa_unmod_prep_%A_%a.out
#SBATCH --error=logs/qm/production/fullmsa_unmod_prep_%A_%a.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=dario.walker@students.unibe.ch

set -euo pipefail

PROJECT="/data/users/dwalker/Research-Project"
PY="/data/users/dwalker/conda-envs/research-project/bin/python"

MANIFEST="$PROJECT/src/qm/xTB_DFT_production/manifests/full_msa_qm_prescreen_v1.csv"
CHECKSUM="${MANIFEST%.csv}.sha256"

SCRIPT="$PROJECT/src/qm/xTB_DFT_production/scripts/prepare_full_msa_unmodified_v1.py"

: "${SLURM_ARRAY_TASK_ID:?Missing SLURM array task ID}"

[[ -x "$PY" ]] || {
    echo "Missing Python environment"
    exit 2
}

cd "$(dirname "$MANIFEST")"
sha256sum -c "$(basename "$CHECKSUM")"

cd "$PROJECT"

export OMP_NUM_THREADS=2
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

echo "FULL-MSA unmodified structure preparation"
echo "Task: $SLURM_ARRAY_TASK_ID"
echo "Job: ${SLURM_JOB_ID:-unknown}"
echo "Host: $(hostname)"
echo "Start: $(date -Is)"

"$PY" -u "$SCRIPT" \
    --task-id "$SLURM_ARRAY_TASK_ID"

echo "End: $(date -Is)"
