#!/bin/bash
#SBATCH --job-name=homology_pairwise
#SBATCH --partition=pibu_el8
#SBATCH --output=logs/homology_pairwise_%A_%a.out
#SBATCH --error=logs/homology_pairwise_%A_%a.err
#SBATCH --array=0-201%32
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=01:00:00
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=dario.walker@students.unibe.ch

set -euo pipefail

# Prevent external Python packages from shadowing the conda environment.
unset PYTHONPATH
unset PYTHONHOME
export PYTHONNOUSERSITE=1

cd /data/users/dwalker/Research-Project
PYTHON="/data/users/dwalker/conda-envs/research-project/bin/python"

"$PYTHON" -u src/data/09_homology_split/02_compute_pairwise_identity.py worker \
    --chunk-id "${SLURM_ARRAY_TASK_ID}"
