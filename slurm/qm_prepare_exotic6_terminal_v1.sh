#!/usr/bin/env bash
#SBATCH --job-name=exotic6_prep
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=12G
#SBATCH --time=00:10:00
#SBATCH --array=0-4%5
#SBATCH --output=logs/qm/production/exotic6_prep_%A_%a.out
#SBATCH --error=logs/qm/production/exotic6_prep_%A_%a.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=dario.walker@students.unibe.ch

set -euo pipefail

PROJECT="/data/users/dwalker/Research-Project"
PY="/data/users/dwalker/conda-envs/research-project/bin/python"

cd "$PROJECT"

export OMP_NUM_THREADS=2
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1

IDS=(
    dbaasps_12462
    dbaasps_12465
    dbaasps_13733
    dbaasps_18183
    dbaasps_3344
)

PID="${IDS[${SLURM_ARRAY_TASK_ID:?}]}"

SCRIPT="src/qm/xTB_DFT_production/scripts/prepare_exotic6_terminal_v1.py"
DEST="data/qm/msa_free/xtb_recovery/exotic6_terminal_prep_v1/$PID"

echo "===== EXOTIC6 PREPARATION ====="
echo "Job: ${SLURM_JOB_ID}"
echo "Task: ${SLURM_ARRAY_TASK_ID}"
echo "Peptide: $PID"
echo "Start: $(date -Is)"

test -f "$SCRIPT"

if [[ -e "$DEST" ]]; then
    echo "EXISTS_NO_OVERWRITE $PID"
    exit 0
fi

"$PY" -u "$SCRIPT" --peptide-id "$PID"

echo "END $PID $(date -Is)"
