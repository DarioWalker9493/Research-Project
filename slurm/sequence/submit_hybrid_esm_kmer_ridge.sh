#!/bin/bash
#SBATCH --partition=epyc2
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --output=logs/hybrid/%x_%j.out
#SBATCH --error=logs/hybrid/%x_%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=dario.walker@students.unibe.ch

set -euo pipefail

PROJECT_DIR="/storage/homefs/dw18d007/Research-Project"
CONDA_ENV="/storage/homefs/dw18d007/conda-envs/research-project"

cd "$PROJECT_DIR"

module load Anaconda3
eval "$(conda shell.bash hook)"
conda activate "$CONDA_ENV"

export PYTHONUNBUFFERED=1
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-4}"

mkdir -p logs/hybrid

CONTEXTS=("none" "gram" "species")

echo "========================================"
echo "Frozen ESM + k-mer Ridge hybrid"
echo "========================================"
echo "Date:    $(date)"
echo "Host:    $(hostname)"
echo "Job ID:  ${SLURM_JOB_ID}"
echo "========================================"

for CONTEXT in "${CONTEXTS[@]}"; do

    echo
    echo "========================================"
    echo "Context: ${CONTEXT}"
    echo "Start:   $(date)"
    echo "========================================"

    python src/sequence/hybrid/hybrid_esm_kmer_ridge.py \
        --context "$CONTEXT"

    echo
    echo "Finished context=${CONTEXT}"
    echo "Time: $(date)"

done

echo
echo "========================================"
echo "ALL CONTEXTS FINISHED"
echo "========================================"
echo "Date: $(date)"