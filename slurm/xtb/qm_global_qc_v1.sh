#!/usr/bin/env bash
#SBATCH --job-name=global_qc
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --time=04:00:00
#SBATCH --output=logs/qm/production/global_qc_%j.out
#SBATCH --error=logs/qm/production/global_qc_%j.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=dario.walker@students.unibe.ch

set -euo pipefail

cd /data/users/dwalker/Research-Project

export PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1

PYTHON="/data/users/dwalker/conda-envs/research-project/bin/python"

echo "===== GLOBAL CHEMISTRY QC ====="
echo "Job: ${SLURM_JOB_ID}"
echo "Host: $(hostname)"
echo "Workers: ${SLURM_CPUS_PER_TASK}"
echo "Started: $(date)"

(
    cd artifacts/qm_global/global_audit_v1
    sha256sum -c SHA256SUMS
)

(
    cd artifacts/qm_global/opened_cycle_audit_v1
    sha256sum -c SHA256SUMS
)

sha256sum src/qm/xTB_DFT_production/scripts/global_qc.py

"$PYTHON" -u \
    src/qm/xTB_DFT_production/scripts/global_qc.py \
    --all \
    --workers "${SLURM_CPUS_PER_TASK}"

(
    cd artifacts/qm_global/global_qc_v1
    sha256sum -c SHA256SUMS
)

echo "Finished: $(date)"
echo "GLOBAL_QC_JOB_COMPLETE"
