#!/bin/bash
#SBATCH --job-name=orca_nxtb_opt
#SBATCH --partition=pibu_el8
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --time=12:00:00
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --output=logs/qm/orca_nxtb_opt_%j.out
#SBATCH --error=logs/qm/orca_nxtb_opt_%j.err

set -euo pipefail

ORCA="/data/users/dwalker/software/orca/orca_6_1_1_linux_x86-64_shared_openmpi418_nodmrg/orca"
OPENMPI="/data/users/dwalker/software/openmpi/4.1.8"

export PATH="${OPENMPI}/bin:$PATH"
export LD_LIBRARY_PATH="${OPENMPI}/lib:${LD_LIBRARY_PATH:-}"

WORK="/data/users/dwalker/Research-Project/src/qm/xTB_DFT_test/orca_native_xtb/dbaasps_19134/optimization"
cd "$WORK"

"$ORCA" native_xtb_opt.inp > native_xtb_opt.out

echo "ORCA Native-GFN2-xTB optimization completed."
