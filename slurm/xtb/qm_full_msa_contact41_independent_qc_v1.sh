#!/usr/bin/env bash
#SBATCH --job-name=fullmsa_contact41_qc
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=12G
#SBATCH --time=01:00:00
#SBATCH --output=logs/qm/production/fullmsa_contact41_qc_%j.out
#SBATCH --error=logs/qm/production/fullmsa_contact41_qc_%j.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=dario.walker@students.unibe.ch

set -euo pipefail

cd /data/users/dwalker/Research-Project

export OMP_NUM_THREADS=2
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

/data/users/dwalker/conda-envs/research-project/bin/python -u \
  src/qm/xTB_DFT_production/scripts/qc_full_msa_contact41_relaxed_v1.py \
  --write
