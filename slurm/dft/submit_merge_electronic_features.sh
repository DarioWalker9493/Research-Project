#!/bin/bash

#SBATCH --job-name=dft_features_merge
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --output=logs/qm/production/%x_%j.out
#SBATCH --error=logs/qm/production/%x_%j.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=dario.walker@students.unibe.ch

set -euo pipefail

PROJECT="/data/users/dwalker/Research-Project"

PYTHON="/data/users/dwalker/conda-envs/research-project/bin/python"

export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1

export PYTHONNOUSERSITE=1
export PYTHONDONTWRITEBYTECODE=1

unset PYTHONPATH PYTHONHOME

cd "$PROJECT"

echo "===== GLOBAL DFT FEATURE MERGE AND QC ====="

hostname
date

"$PYTHON" -B -u \
    src/qm/xTB_DFT_production/scripts/merge_electronic_features.py

date
