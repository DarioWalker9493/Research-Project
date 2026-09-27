#!/bin/bash

#SBATCH --job-name=orca_klklkl
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --time=12:00:00
#SBATCH --output=logs/qm/%x_%j.out
#SBATCH --error=logs/qm/%x_%j.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=dario.walker@students.unibe.ch

set -euo pipefail


# ============================================================
# Peptide
# ============================================================

ID="dbaasps_16034"
SEQUENCE="KLKLKL"

CHARGE=3
MULTIPLICITY=1


# ============================================================
# Paths
# ============================================================

PROJECT_DIR="/data/users/dwalker/Research-Project"

QM_DIR="${PROJECT_DIR}/src/qm/xTB_DFT_test"

XTB_INPUT="${QM_DIR}/xtb/gfn2_alpb_water/${ID}/xtbopt.xyz"

OUTPUT_DIR="${QM_DIR}/dft/r2scan3c_same_xtb_geometry/${ID}"

ORCA_DIR="/data/users/dwalker/software/orca/orca_6_1_1_linux_x86-64_shared_openmpi418_nodmrg"

MPI_DIR="/data/users/dwalker/software/openmpi/4.1.8"

ORCA="${ORCA_DIR}/orca"


# ============================================================
# Environment
# ============================================================

module purge
module load GCC/10.3.0

export PATH="${ORCA_DIR}:${MPI_DIR}/bin:${PATH}"

export LD_LIBRARY_PATH="${MPI_DIR}/lib:${ORCA_DIR}:${LD_LIBRARY_PATH:-}"

# ORCA uses MPI here.
export OMP_NUM_THREADS=1


# ============================================================
# Sanity checks
# ============================================================

if [[ ! -f "${XTB_INPUT}" ]]; then
    echo "ERROR: xTB optimized geometry not found:"
    echo "  ${XTB_INPUT}"
    exit 1
fi

if [[ ! -x "${ORCA}" ]]; then
    echo "ERROR: ORCA executable not found:"
    echo "  ${ORCA}"
    exit 1
fi


# ============================================================
# Working directory
# ============================================================

rm -rf "${OUTPUT_DIR}"

mkdir -p "${OUTPUT_DIR}"

cp "${XTB_INPUT}" \
   "${OUTPUT_DIR}/${ID}_xtbopt.xyz"

cd "${OUTPUT_DIR}"


# ============================================================
# Check XYZ
# ============================================================

N_ATOMS=$(head -1 "${ID}_xtbopt.xyz")

echo "============================================================"
echo "ORCA r2SCAN-3c benchmark"
echo "============================================================"
echo "Date:          $(date)"
echo "Host:          $(hostname)"
echo "Job ID:        ${SLURM_JOB_ID}"
echo
echo "ID:            ${ID}"
echo "Sequence:      ${SEQUENCE}"
echo "Atoms:         ${N_ATOMS}"
echo "Charge:        ${CHARGE}"
echo "Multiplicity:  ${MULTIPLICITY}"
echo
echo "Geometry:      GFN2-xTB optimized"
echo "DFT method:    r2SCAN-3c"
echo "Solvent:       CPCM water"
echo "Calculation:   Single point"
echo
echo "MPI tasks:     ${SLURM_NTASKS}"
echo "CPUs/task:     ${SLURM_CPUS_PER_TASK}"
echo "Memory:        32 GB"
echo
echo "ORCA:"
echo "  ${ORCA}"
echo
echo "MPI:"
"${MPI_DIR}/bin/mpirun" --version | head -1
echo "============================================================"
echo


# ============================================================
# ORCA input
#
# %maxcore is MB PER MPI process.
# 3000 MB x 8 ranks = ~24 GB maximum ORCA allocation,
# leaving headroom inside the 32 GB Slurm allocation.
# ============================================================

cat > "${ID}.inp" <<EOF
! r2SCAN-3c TightSCF CPCM(Water)

%pal
    nprocs 8
end

%maxcore 3000

* xyzfile ${CHARGE} ${MULTIPLICITY} ${ID}_xtbopt.xyz
EOF


echo "ORCA input:"
echo
cat "${ID}.inp"
echo
echo "============================================================"


# ============================================================
# Run ORCA
# ============================================================

START_TIME=$(date +%s.%N)

"${ORCA}" "${ID}.inp" > "${ID}.out"

END_TIME=$(date +%s.%N)

ELAPSED=$(awk \
    -v start="${START_TIME}" \
    -v end="${END_TIME}" \
    'BEGIN {printf "%.3f", end-start}')


# ============================================================
# Validation
# ============================================================

if ! grep -q "ORCA TERMINATED NORMALLY" "${ID}.out"; then

    echo
    echo "============================================================"
    echo "ERROR: ORCA did not terminate normally"
    echo "============================================================"
    echo

    tail -100 "${ID}.out"

    exit 1
fi


# ============================================================
# Extract basic result
# ============================================================

FINAL_ENERGY=$(
    grep "FINAL SINGLE POINT ENERGY" "${ID}.out" \
    | tail -1 \
    | awk '{print $5}'
)


# ============================================================
# Store metadata
# ============================================================

cat > runtime.txt <<EOF
id=${ID}
sequence=${SEQUENCE}
atoms=${N_ATOMS}
charge=${CHARGE}
multiplicity=${MULTIPLICITY}
method=r2SCAN-3c
solvent=CPCM_water
geometry=GFN2-xTB_optimized
mpi_tasks=${SLURM_NTASKS}
walltime_seconds=${ELAPSED}
final_energy_Eh=${FINAL_ENERGY}
EOF


touch _COMPLETE


# ============================================================
# Summary
# ============================================================

echo
echo "============================================================"
echo "ORCA CALCULATION SUCCESSFUL"
echo "============================================================"
echo
echo "ID:                 ${ID}"
echo "Sequence:           ${SEQUENCE}"
echo "Atoms:              ${N_ATOMS}"
echo "Final energy:       ${FINAL_ENERGY} Eh"
echo "Walltime:           ${ELAPSED} s"
echo
echo "Wavefunction:"
echo "  ${OUTPUT_DIR}/${ID}.gbw"
echo
echo "Output:"
echo "  ${OUTPUT_DIR}/${ID}.out"
echo
echo "Finished:"
echo "  $(date)"
echo
echo "============================================================"