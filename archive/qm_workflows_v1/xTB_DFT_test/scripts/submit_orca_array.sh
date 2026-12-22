#!/bin/bash

#SBATCH --job-name=orca_dft_array
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks=16
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --time=24:00:00
#SBATCH --array=0-7%2
#SBATCH --output=logs/qm/%x_%A_%a.out
#SBATCH --error=logs/qm/%x_%A_%a.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=dario.walker@students.unibe.ch

set -euo pipefail


# ============================================================
# Paths
# ============================================================

PROJECT_DIR="/data/users/dwalker/Research-Project"
QM_DIR="${PROJECT_DIR}/src/qm/xTB_DFT_test"

MANIFEST="${QM_DIR}/benchmark_peptides.csv"

XTB_ROOT="${QM_DIR}/xtb/gfn2_alpb_water"

OUTPUT_ROOT="${QM_DIR}/dft/r2scan3c_same_xtb_geometry"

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

# ORCA parallelization is MPI-based.
export OMP_NUM_THREADS=1


# ============================================================
# Read peptide from manifest
#
# CSV columns:
# id,sequence,length,nominal_charge,panel
#
# Array task 0 -> first data row
# Array task 7 -> eighth data row
# ============================================================

LINE_NUMBER=$((SLURM_ARRAY_TASK_ID + 2))

ROW=$(
    awk -F',' -v n="${LINE_NUMBER}" \
        'NR == n {print; exit}' \
        "${MANIFEST}" \
    | tr -d '\r'
)

if [[ -z "${ROW}" ]]; then
    echo "ERROR: no manifest row for array task ${SLURM_ARRAY_TASK_ID}"
    exit 1
fi

IFS=',' read -r ID SEQUENCE LENGTH CHARGE PANEL <<< "${ROW}"

# Current benchmark peptides are all closed-shell.
MULTIPLICITY=1


# ============================================================
# Input / output
# ============================================================

XTB_INPUT="${XTB_ROOT}/${ID}/xtbopt.xyz"

OUTPUT_DIR="${OUTPUT_ROOT}/${ID}"

COMPLETE_MARKER="${OUTPUT_DIR}/_COMPLETE"


# ============================================================
# Skip calculations already completed
#
# This means the existing KLKLKL calculation will not be
# repeated when task 2 is encountered.
# ============================================================

if [[ -f "${COMPLETE_MARKER}" ]]; then

    echo "============================================================"
    echo "Calculation already complete -- skipping"
    echo "============================================================"
    echo "ID:       ${ID}"
    echo "Sequence: ${SEQUENCE}"
    echo "Output:   ${OUTPUT_DIR}"

    exit 0
fi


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

N_ATOMS=$(head -1 "${ID}_xtbopt.xyz")


# ============================================================
# Information
# ============================================================

echo "============================================================"
echo "ORCA r2SCAN-3c benchmark"
echo "============================================================"

echo "Date:          $(date)"
echo "Host:          $(hostname)"
echo "Job ID:        ${SLURM_JOB_ID}"
echo "Array task:    ${SLURM_ARRAY_TASK_ID}"

echo
echo "ID:            ${ID}"
echo "Sequence:      ${SEQUENCE}"
echo "Length:        ${LENGTH}"
echo "Atoms:         ${N_ATOMS}"
echo "Charge:        ${CHARGE}"
echo "Multiplicity:  ${MULTIPLICITY}"
echo "Panel:         ${PANEL}"

echo
echo "Geometry:      GFN2-xTB optimized"
echo "DFT method:    r2SCAN-3c"
echo "Solvent:       CPCM water"
echo "Calculation:   Single point"

echo
echo "MPI tasks:     ${SLURM_NTASKS}"
echo "CPUs/task:     ${SLURM_CPUS_PER_TASK}"
echo "Total CPUs:    ${SLURM_NTASKS}"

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
# %maxcore is MB PER MPI rank.
#
# 16 x 1500 MB = 24 GB
# Slurm allocation = 32 GB
# ============================================================

cat > "${ID}.inp" <<EOF
! r2SCAN-3c TightSCF CPCM(Water)

%pal
    nprocs 16
end

%maxcore 1500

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

ELAPSED=$(
    awk \
        -v start="${START_TIME}" \
        -v end="${END_TIME}" \
        'BEGIN {printf "%.3f", end-start}'
)


# ============================================================
# Validate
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
# Extract final energy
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
length=${LENGTH}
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


# ============================================================
# Complete marker
# ============================================================

touch "${COMPLETE_MARKER}"


# ============================================================
# Summary
# ============================================================

echo
echo "============================================================"
echo "ORCA CALCULATION SUCCESSFUL"
echo "============================================================"

echo "ID:                 ${ID}"
echo "Sequence:           ${SEQUENCE}"
echo "Atoms:              ${N_ATOMS}"
echo "Charge:             ${CHARGE}"
echo "MPI ranks:          ${SLURM_NTASKS}"
echo
echo "Final energy:       ${FINAL_ENERGY} Eh"
echo "Walltime:           ${ELAPSED} s"

echo
echo "Wavefunction:"
echo "  ${OUTPUT_DIR}/${ID}.gbw"

echo
echo "Finished:"
echo "  $(date)"

echo "============================================================"