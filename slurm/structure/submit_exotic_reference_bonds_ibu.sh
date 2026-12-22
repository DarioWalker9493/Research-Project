#!/usr/bin/env bash
#SBATCH --job-name=exotic_bonds
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:30:00
#SBATCH --output=logs/gnn/exotic_bonds_%j.out
#SBATCH --error=logs/gnn/exotic_bonds_%j.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=dario.walker@students.unibe.ch

set -euo pipefail

cd /data/users/dwalker/Research-Project

export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1

/data/users/dwalker/conda-envs/research-project/bin/python \
    -u src/structure/data/export_exotic_reference_bonds.py
