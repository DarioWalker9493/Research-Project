#!/bin/bash
#SBATCH --job-name=af3_backbone_build
#SBATCH --partition=epyc2
#SBATCH --qos=job_gratis
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=03:00:00
#SBATCH --output=logs/gnn/af3_backbone_build_%j.out
#SBATCH --error=logs/gnn/af3_backbone_build_%j.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=dario.walker@students.unibe.ch

set -euo pipefail
cd /storage/homefs/dw18d007/Research-Project
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
PYTHON=/storage/homefs/dw18d007/conda-envs/research-project/bin/python
"$PYTHON" src/structure/data/build_backbone_graphs.py --limit 0 --cutoff 5.0
