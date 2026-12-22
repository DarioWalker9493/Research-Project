#!/bin/bash

#SBATCH --job-name=orca_test
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:15:00
#SBATCH --output=logs/qm/%x_%j.out
#SBATCH --error=logs/qm/%x_%j.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=dario.walker@students.unibe.ch

set -euo pipefail


# ============================================================
# Paths
# ============================================================

PROJECT_DIR="/data/users/dwalker/Research-Project"

ORCA_DIR="/data/users/dwalker/software/orca/orca_6_1_1_linux_x86-64_shared_openmpi418_nodmrg"

MPI_DIR="/data/users/dwalker/software/openmpi/4.1.8"

TEST_DIR="${PROJECT_DIR}/src/qm/xTB_DFT_test/dft/orca_test"


# ============================================================
# Environment
# ============================================================

module purge
module load GCC/10.3.0

export PATH="${ORCA_DIR}:${MPI_DIR}/bin:${PATH}"

export LD_LIBRARY_PATH="${MPI_DIR}/lib:${ORCA_DIR}:${LD_LIBRARY_PATH:-}"

export OMP_NUM_THREADS=1


# ============================================================
# Working directory
# ============================================================

mkdir -p "${TEST_DIR}"

cd "${TEST_DIR}"


# ============================================================
# ORCA input
# ============================================================

cat > water.inp <<'EOF'
! r2SCAN-3c TightSCF

%pal
    nprocs 8
end

%maxcore 500

* xyz 0 1
O    0.000000    0.000000    0.000000
H    0.758602    0.000000    0.504284
H   -0.758602    0.000000    0.504284
*
EOF


# ============================================================
# Information
# ============================================================

echo "============================================================"
echo "ORCA parallel test"
echo "============================================================"
echo "Date:      $(date)"
echo "Host:      $(hostname)"
echo "Job ID:    ${SLURM_JOB_ID}"
echo "CPUs:      ${SLURM_CPUS_PER_TASK}"
echo

echo "ORCA:"
echo "  ${ORCA_DIR}/orca"

echo
echo "MPI:"
"${MPI_DIR}/bin/mpirun" --version | head -1

echo
echo "Input:"
cat water.inp

echo "============================================================"
echo


# ============================================================
# Run ORCA
# ============================================================

START_TIME=$(date +%s)

"${ORCA_DIR}/orca" water.inp > water.out

END_TIME=$(date +%s)

ELAPSED=$((END_TIME - START_TIME))


# ============================================================
# Validation
# ============================================================

if grep -q "ORCA TERMINATED NORMALLY" water.out; then

    echo
    echo "============================================================"
    echo "ORCA TEST SUCCESSFUL"
    echo "============================================================"
    echo "Runtime: ${ELAPSED} seconds"

else

    echo
    echo "ERROR: ORCA did not terminate normally."
    echo
    tail -100 water.out

    exit 1
fi
