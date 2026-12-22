#!/bin/bash
#SBATCH --job-name=xtb19134_gas
#SBATCH --partition=pibu_el8
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --time=01:00:00
#SBATCH --output=logs/qm/xtb19134_gas_%j.out
#SBATCH --error=logs/qm/xtb19134_gas_%j.err

set -euo pipefail

XTB="/data/users/dwalker/conda-envs/research-project/bin/xtb"
INPUT="/data/users/dwalker/Research-Project/src/qm/xTB_DFT_test/prepared/dbaasps_19134/dbaasps_19134_pH7.4.xyz"

WORK="/data/users/dwalker/Research-Project/src/qm/xTB_DFT_test/xtb/debug_19134_sp_gas"
mkdir -p "$WORK"
cd "$WORK"

cp "$INPUT" input.xyz

export OMP_NUM_THREADS=1
export OMP_STACKSIZE=2G

"$XTB" input.xyz \
  --gfn 2 \
  --chrg 4 \
  --uhf 0 \
  > xtb_sp.out 2>&1

echo "Gas-phase GFN2-xTB SP completed."
