#!/bin/bash

#SBATCH --job-name=dft_descriptive
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:30:00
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

unset PYTHONPATH PYTHONHOME

cd "$PROJECT"

"$PYTHON" -B -u \
    figures/dft/01_collect_dft_properties.py
