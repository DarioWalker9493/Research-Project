#!/bin/bash

#SBATCH --job-name=xtb_qm_test
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --array=0-7%4
#SBATCH --output=logs/qm/%x_%A_%a.out
#SBATCH --error=logs/qm/%x_%A_%a.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=dario.walker@students.unibe.ch
#!/bin/bash

set -euo pipefail


# ============================================================
# Paths
# ============================================================

PROJECT_DIR="/data/users/dwalker/Research-Project"
QM_DIR="${PROJECT_DIR}/src/qm/xTB_DFT_test"

MANIFEST="${QM_DIR}/benchmark_peptides.csv"
PREPARED_ROOT="${QM_DIR}/prepared"

XTB="/data/users/dwalker/conda-envs/research-project/bin/xtb"

METHOD="gfn2_alpb_water"
OUTPUT_ROOT="${QM_DIR}/xtb/${METHOD}"


# ============================================================
# Read peptide from manifest
#
# Array task:
#   0 = DEDLDE
#   1 = CKKKRC
#   2 = KLKLKL
#   ...
#   7 = FKKLKKLFKKILKLK
# ============================================================

LINE_NUMBER=$((SLURM_ARRAY_TASK_ID + 2))

ROW=$(awk -F',' -v n="${LINE_NUMBER}" \
    'NR == n {print; exit}' "${MANIFEST}")

if [[ -z "${ROW}" ]]; then
    echo "ERROR: no manifest row for array task ${SLURM_ARRAY_TASK_ID}"
    exit 1
fi

IFS=',' read -r ID SEQUENCE LENGTH CHARGE PANEL <<< "${ROW}"


# ============================================================
# Input / output
# ============================================================

INPUT_XYZ="${PREPARED_ROOT}/${ID}/${ID}_pH7.4.xyz"

OUTPUT_DIR="${OUTPUT_ROOT}/${ID}"
COMPLETE_MARKER="${OUTPUT_DIR}/_COMPLETE"


if [[ ! -f "${INPUT_XYZ}" ]]; then
    echo "ERROR: prepared XYZ not found:"
    echo "  ${INPUT_XYZ}"
    exit 1
fi

if [[ ! -x "${XTB}" ]]; then
    echo "ERROR: xTB executable not found:"
    echo "  ${XTB}"
    exit 1
fi


# ============================================================
# Skip completed calculation
# ============================================================

if [[ -f "${COMPLETE_MARKER}" ]]; then
    echo "Calculation already complete:"
    echo "  ${ID}"
    exit 0
fi


# ============================================================
# Clean working directory
# ============================================================

rm -rf "${OUTPUT_DIR}"
mkdir -p "${OUTPUT_DIR}"

cp "${INPUT_XYZ}" "${OUTPUT_DIR}/input.xyz"

cd "${OUTPUT_DIR}"


# ============================================================
# Parallel settings
# ============================================================

export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK}"

# Prevent BLAS libraries from spawning additional thread pools.
export MKL_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1


# ============================================================
# Information
# ============================================================

echo "============================================================"
echo "GFN2-xTB peptide benchmark"
echo "============================================================"
echo "Date:          $(date)"
echo "Host:          $(hostname)"
echo "Job ID:        ${SLURM_JOB_ID}"
echo "Array task:    ${SLURM_ARRAY_TASK_ID}"
echo
echo "ID:            ${ID}"
echo "Sequence:      ${SEQUENCE}"
echo "Length:        ${LENGTH}"
echo "Charge:        ${CHARGE}"
echo "Panel:         ${PANEL}"
echo
echo "Method:        GFN2-xTB"
echo "Solvent:       ALPB water"
echo "Optimization:  tight"
echo "CPUs:          ${SLURM_CPUS_PER_TASK}"
echo
"${XTB}" --version
echo "============================================================"
echo


# ============================================================
# Geometry optimization
# ============================================================

START_TIME=$(date +%s.%N)

"${XTB}" input.xyz \
    --gfn 2 \
    --chrg "${CHARGE}" \
    --uhf 0 \
    --alpb water \
    --opt tight \
    --parallel "${SLURM_CPUS_PER_TASK}" \
    > xtb_opt.out 2>&1

OPT_END=$(date +%s.%N)

OPT_SECONDS=$(awk -v start="${START_TIME}" -v end="${OPT_END}" \
    'BEGIN {printf "%.3f", end-start}')


if [[ ! -f "xtbopt.xyz" ]]; then
    echo "ERROR: xTB optimization did not generate xtbopt.xyz"
    exit 1
fi


# ============================================================
# Final single-point calculation on optimized geometry
#
# Population analysis and Wiberg bond orders are requested so
# that electronic descriptors are available for later
# xTB-vs-DFT comparison.
# ============================================================

"${XTB}" xtbopt.xyz \
    --gfn 2 \
    --chrg "${CHARGE}" \
    --uhf 0 \
    --alpb water \
    --pop \
    --wbo \
    --dipole \
    --parallel "${SLURM_CPUS_PER_TASK}" \
    > xtb_sp.out 2>&1

END_TIME=$(date +%s.%N)

SP_SECONDS=$(awk -v start="${OPT_END}" -v end="${END_TIME}" \
    'BEGIN {printf "%.3f", end-start}')

TOTAL_SECONDS=$(awk -v start="${START_TIME}" -v end="${END_TIME}" \
    'BEGIN {printf "%.3f", end-start}')


# ============================================================
# Store benchmark metadata
# ============================================================

cat > runtime.txt <<EOF
id=${ID}
sequence=${SEQUENCE}
length=${LENGTH}
charge=${CHARGE}
method=GFN2-xTB
solvent=ALPB_water
cpus=${SLURM_CPUS_PER_TASK}
optimization_seconds=${OPT_SECONDS}
singlepoint_seconds=${SP_SECONDS}
total_seconds=${TOTAL_SECONDS}
EOF


touch "${COMPLETE_MARKER}"


echo
echo "============================================================"
echo "xTB calculation complete"
echo "============================================================"
echo "ID:                   ${ID}"
echo "Optimization seconds: ${OPT_SECONDS}"
echo "Single-point seconds: ${SP_SECONDS}"
echo "Total seconds:        ${TOTAL_SECONDS}"
echo
echo "Optimized structure:"
echo "  ${OUTPUT_DIR}/xtbopt.xyz"
echo
echo "Finished:"
echo "  $(date)"
echo "============================================================"