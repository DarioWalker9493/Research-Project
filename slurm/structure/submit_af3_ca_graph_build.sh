#!/usr/bin/env bash
#SBATCH --job-name=af3_ca_graphs
#SBATCH --partition=epyc2
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --output=logs/gnn/af3_ca_graphs_%j.out
#SBATCH --error=logs/gnn/af3_ca_graphs_%j.err
#SBATCH --nodes=1
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=dario.walker@students.unibe.ch

set -euo pipefail
cd /storage/homefs/dw18d007/Research-Project

PYTHON=/storage/homefs/dw18d007/conda-envs/research-project/bin/python
"$PYTHON" --version
"$PYTHON" src/structure/data/build_ca_graphs.py --limit 0 --cutoff 8.0
