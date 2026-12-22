#!/usr/bin/env bash
#SBATCH --job-name=xtb_graph_prod
#SBATCH --account=gratis
#SBATCH --partition=epyc2
#SBATCH --qos=job_gratis
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=04:00:00
#SBATCH --output=logs/gnn/xtb_graph_prod_%j.out
#SBATCH --error=logs/gnn/xtb_graph_prod_%j.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=dario.walker@students.unibe.ch

set -euo pipefail

cd "${SLURM_SUBMIT_DIR:?Submit from repository root}"

PYTHON="/storage/homefs/dw18d007/conda-envs/research-project/bin/python"

export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1

echo "===== XTB ALL-ATOM GRAPH PRODUCTION ====="
echo "Job: ${SLURM_JOB_ID}"
echo "Host: $(hostname)"

"$PYTHON" -c 'import openmm, rdkit, numpy, scipy; print("DEPENDENCIES PASS")'

"$PYTHON" -u \
    src/structure/data/build_xtb_all_atom_graphs.py \
    --production

echo "GRAPH_PRODUCTION_COMPLETE"
