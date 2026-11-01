#!/usr/bin/env bash
#SBATCH --job-name=fullmsa_force_diag
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=12G
#SBATCH --time=00:30:00
#SBATCH --output=logs/qm/production/fullmsa_force_diag_%j.out
#SBATCH --error=logs/qm/production/fullmsa_force_diag_%j.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=dario.walker@students.unibe.ch

set -euo pipefail

cd /data/users/dwalker/Research-Project

export OMP_NUM_THREADS=2
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

/data/users/dwalker/conda-envs/research-project/bin/python -u \
    src/qm/xTB_DFT_production/scripts/diagnose_full_msa_recovery_force_precision_v1.py
