#!/bin/bash

#SBATCH --job-name=dft_global_qc
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=02:00:00
#SBATCH --output=logs/qm/production/%x_%j.out
#SBATCH --error=logs/qm/production/%x_%j.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=dario.walker@students.unibe.ch

set -euo pipefail

PROJECT="/data/users/dwalker/Research-Project"

PYTHON="/data/users/dwalker/conda-envs/research-project/bin/python"

MODE="${DFT_QC_MODE:-pilot}"

cd "$PROJECT"

export PYTHONNOUSERSITE=1
export PYTHONDONTWRITEBYTECODE=1

unset PYTHONPATH PYTHONHOME

"$PYTHON" -B -u \
    src/qm/xTB_DFT_production/scripts/global_dft_qc.py \
    --mode "$MODE" \
    --workers "$SLURM_CPUS_PER_TASK"
