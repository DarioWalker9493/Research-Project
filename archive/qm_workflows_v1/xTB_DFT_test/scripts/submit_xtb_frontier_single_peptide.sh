#!/bin/bash

#SBATCH --job-name=xtb_frontier
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=8G
#SBATCH --time=01:00:00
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
CHARGE="3"


# ============================================================
# Paths
# ============================================================

PROJECT_DIR="/data/users/dwalker/Research-Project"
QM_DIR="${PROJECT_DIR}/src/qm/xTB_DFT_test"

XTB_SOURCE_DIR="${QM_DIR}/xtb/gfn2_alpb_water/${ID}"
INPUT_XYZ="${XTB_SOURCE_DIR}/xtbopt.xyz"

OUTPUT_DIR="${QM_DIR}/xtb/frontier_orbitals/${ID}"

XTB="/data/users/dwalker/conda-envs/research-project/bin/xtb"


# ============================================================
# Environment
# ============================================================

export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK}"
export MKL_NUM_THREADS="${SLURM_CPUS_PER_TASK}"


# ============================================================
# Checks
# ============================================================

if [[ ! -f "${INPUT_XYZ}" ]]; then
    echo "ERROR: xTB optimized geometry not found:"
    echo "  ${INPUT_XYZ}"
    exit 1
fi

if [[ ! -x "${XTB}" ]]; then
    echo "ERROR: xTB executable not found:"
    echo "  ${XTB}"
    exit 1
fi


# ============================================================
# Setup
# ============================================================

mkdir -p "${OUTPUT_DIR}"

rm -rf "${OUTPUT_DIR:?}"/*

cp "${INPUT_XYZ}" \
   "${OUTPUT_DIR}/input.xyz"

cd "${OUTPUT_DIR}"

N_ATOMS=$(head -1 input.xyz)


# ============================================================
# Info
# ============================================================

echo "============================================================"
echo "xTB frontier orbital generation"
echo "============================================================"

echo "Date:          $(date)"
echo "Host:          $(hostname)"
echo "Job ID:        ${SLURM_JOB_ID}"

echo
echo "ID:            ${ID}"
echo "Sequence:      ${SEQUENCE}"
echo "Charge:        ${CHARGE}"
echo "Atoms:         ${N_ATOMS}"

echo
echo "Input:"
echo "  ${INPUT_XYZ}"

echo
echo "Output:"
echo "  ${OUTPUT_DIR}"

echo
echo "xTB:"
echo "  ${XTB}"

echo
echo "Threads:       ${SLURM_CPUS_PER_TASK}"

echo "============================================================"
echo


# ============================================================
# Run xTB single point
#
# Same GFN2-xTB method and ALPB water model as before.
# Geometry is already optimized, so this is only a single point.
#
# --molden requests orbital information in Molden format.
# ============================================================

START_TIME=$(date +%s.%N)

"${XTB}" input.xyz \
    --gfn 2 \
    --alpb water \
    --chrg "${CHARGE}" \
    --molden \
    --parallel "${SLURM_CPUS_PER_TASK}" \
    > xtb_frontier.out 2>&1

END_TIME=$(date +%s.%N)

ELAPSED=$(
    awk \
        -v start="${START_TIME}" \
        -v end="${END_TIME}" \
        'BEGIN {printf "%.3f", end-start}'
)


# ============================================================
# Validate xTB
# ============================================================

if ! grep -qi "normal termination of xtb" xtb_frontier.out; then

    echo
    echo "============================================================"
    echo "ERROR: xTB did not terminate normally"
    echo "============================================================"
    echo

    tail -100 xtb_frontier.out

    exit 1
fi


# ============================================================
# Validate Molden orbital file
# ============================================================

if [[ ! -s "molden.input" ]]; then

    echo
    echo "ERROR: molden.input was not generated or is empty."
    echo

    ls -lah

    exit 1
fi


# ============================================================
# Store metadata
# ============================================================

cat > runtime.txt <<EOF
id=${ID}
sequence=${SEQUENCE}
charge=${CHARGE}
atoms=${N_ATOMS}
method=GFN2-xTB
solvent=ALPB_water
geometry=GFN2-xTB_optimized
threads=${SLURM_CPUS_PER_TASK}
walltime_seconds=${ELAPSED}
orbital_file=${OUTPUT_DIR}/molden.input
EOF


# ============================================================
# Complete marker
# ============================================================

touch _COMPLETE


# ============================================================
# Summary
# ============================================================

echo
echo "============================================================"
echo "xTB FRONTIER ORBITAL JOB SUCCESSFUL"
echo "============================================================"

echo
echo "ID:           ${ID}"
echo "Sequence:     ${SEQUENCE}"
echo "Atoms:        ${N_ATOMS}"
echo "Charge:       ${CHARGE}"
echo "Runtime:      ${ELAPSED} s"

echo
echo "Important orbital file:"
echo "  ${OUTPUT_DIR}/molden.input"

echo
echo "Generated files:"
ls -lh

echo
echo "Finished:"
echo "  $(date)"

echo "============================================================"