#!/bin/bash
#SBATCH --job-name=af3_assessment
#SBATCH --account=gratis
#SBATCH --partition=epyc2
#SBATCH --qos=job_gratis
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=02:00:00
#SBATCH --output=logs/af3/assessment_%j.out
#SBATCH --error=logs/af3/assessment_%j.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=dario.walker@students.unibe.ch

set -euo pipefail

cd "${SLURM_SUBMIT_DIR:?Submit from repository root}"

PYTHON="/storage/homefs/dw18d007/conda-envs/research-project/bin/python"

unset PYTHONPATH PYTHONHOME

export PYTHONNOUSERSITE=1
export PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1

echo "===== AF3 STRUCTURAL ASSESSMENT ====="
echo "Job: ${SLURM_JOB_ID}"
echo "Host: $(hostname)"

"$PYTHON" -B -u \
    figures/af3/01_extract_af3_metrics.py \
    --mode full

echo "AF3_PRODUCTION_COMPLETE"
