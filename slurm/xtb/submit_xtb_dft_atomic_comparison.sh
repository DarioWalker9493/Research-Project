#!/bin/bash

#SBATCH --job-name=xtb_dft_atomic
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --time=00:30:00
#SBATCH --output=logs/qm/production/%x_%j.out
#SBATCH --error=logs/qm/production/%x_%j.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=dario.walker@students.unibe.ch

set -euo pipefail

cd /data/users/dwalker/Research-Project

export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export PYTHONNOUSERSITE=1
export PYTHONDONTWRITEBYTECODE=1

unset PYTHONPATH PYTHONHOME

/data/users/dwalker/conda-envs/research-project/bin/python -B -u \
    figures/xtb_vs_dft/03_compare_atomic_properties.py
