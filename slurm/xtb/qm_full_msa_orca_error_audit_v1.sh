#!/usr/bin/env bash
#SBATCH --job-name=fullmsa_audit
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=02:00:00
#SBATCH --output=logs/qm/production/fullmsa_error_audit_%j.out
#SBATCH --error=logs/qm/production/fullmsa_error_audit_%j.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=dario.walker@students.unibe.ch

set -euo pipefail

cd /data/users/dwalker/Research-Project

export PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS=1

echo "AUDIT START: $(date -Is)"

 /data/users/dwalker/conda-envs/research-project/bin/python -u \
  src/qm/xTB_DFT_production/scripts/audit_full_msa_orca_failures_v1.py

echo "AUDIT FINISHED: $(date -Is)"
