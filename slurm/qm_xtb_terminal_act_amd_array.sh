#!/bin/bash

#SBATCH --job-name=qm_xtb_actamd
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=08:00:00
#SBATCH --array=0-207%8
#SBATCH --output=logs/qm/production/xtb_%A_%a.out
#SBATCH --error=logs/qm/production/xtb_%A_%a.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=dario.walker@students.unibe.ch

set -euo pipefail

PROJECT="/data/users/dwalker/Research-Project"

PYTHON="/data/users/dwalker/conda-envs/research-project/bin/python"
XTB="/data/users/dwalker/conda-envs/research-project/bin/xtb"

MANIFEST="${PROJECT}/src/qm/xTB_DFT_production/manifests/terminal_act_amd_manifest.csv"

PREPARED_ROOT="${PROJECT}/data/qm/msa_free/prepared"
OUTPUT_ROOT="${PROJECT}/data/qm/msa_free/xtb/gfn2_alpb_water"

mkdir -p "${PROJECT}/logs/qm/production"
mkdir -p "${OUTPUT_ROOT}"

# ============================================================
# Read corresponding peptide safely from CSV
# ============================================================

ROW=$(
"${PYTHON}" - "${MANIFEST}" "${SLURM_ARRAY_TASK_ID}" <<'PY'
import csv
import sys

manifest = sys.argv[1]
task_id = int(sys.argv[2])

with open(manifest, newline="") as f:
    for row in csv.DictReader(f):
        if int(row["terminal_task_id"]) == task_id:
            print("\t".join([
                row["peptide_id"],
                row["sequence"],
                row["length"],
                row["charge"],
                row["multiplicity"],
            ]))
            break
    else:
        raise SystemExit(
            f"No manifest row for terminal_task_id={task_id}"
        )
PY
)

IFS=$'\t' read -r ID SEQUENCE LENGTH CHARGE MULTIPLICITY <<< "${ROW}"

INPUT_DIR="${PREPARED_ROOT}/${ID}"
INPUT_XYZ="${INPUT_DIR}/${ID}_pH7.4.xyz"
PREP_MARKER="${INPUT_DIR}/_PREP_COMPLETE"

OUTPUT_DIR="${OUTPUT_ROOT}/${ID}"
COMPLETE_MARKER="${OUTPUT_DIR}/_XTB_COMPLETE"

# ============================================================
# Validate upstream preparation
# ============================================================

if [[ ! -f "${PREP_MARKER}" ]]; then
    echo "ERROR: prep marker missing:"
    echo "${PREP_MARKER}"
    exit 1
fi

if [[ ! -s "${INPUT_XYZ}" ]]; then
    echo "ERROR: prepared XYZ missing:"
    echo "${INPUT_XYZ}"
    exit 1
fi

if [[ ! -x "${XTB}" ]]; then
    echo "ERROR: xTB executable missing:"
    echo "${XTB}"
    exit 1
fi

# ============================================================
# Safe rerun
# ============================================================

if [[ -f "${COMPLETE_MARKER}" ]]; then
    echo "${ID}: xTB already complete"
    exit 0
fi

rm -rf "${OUTPUT_DIR}"
mkdir -p "${OUTPUT_DIR}"

cp "${INPUT_XYZ}" "${OUTPUT_DIR}/input.xyz"

cd "${OUTPUT_DIR}"

# ============================================================
# Parallel settings
# ============================================================

export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK}"
export MKL_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1

echo "============================================================"
echo "GFN2-xTB production"
echo "============================================================"
echo "Date:          $(date)"
echo "Host:          $(hostname)"
echo "Job:           ${SLURM_JOB_ID}"
echo "Array task:    ${SLURM_ARRAY_TASK_ID}"
echo "ID:            ${ID}"
echo "Sequence:      ${SEQUENCE}"
echo "Length:        ${LENGTH}"
echo "Charge:        ${CHARGE}"
echo "Multiplicity:  ${MULTIPLICITY}"
echo "Atoms:         $(head -1 input.xyz)"
echo "CPUs:          ${SLURM_CPUS_PER_TASK}"
echo

"${XTB}" --version

# All current exact-production molecules are singlets.
if [[ "${MULTIPLICITY}" != "1" ]]; then
    echo "ERROR: unsupported multiplicity ${MULTIPLICITY}"
    exit 1
fi

# ============================================================
# GFN2-xTB geometry optimization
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

if [[ ! -s xtbopt.xyz ]]; then
    echo "ERROR: xtbopt.xyz was not generated"
    tail -100 xtb_opt.out
    exit 1
fi

if ! grep -qi "normal termination of xtb" xtb_opt.out; then
    echo "ERROR: xTB optimization did not terminate normally"
    tail -100 xtb_opt.out
    exit 1
fi

# ============================================================
# Electronic single point on optimized geometry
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

if ! grep -qi "normal termination of xtb" xtb_sp.out; then
    echo "ERROR: xTB single point did not terminate normally"
    tail -100 xtb_sp.out
    exit 1
fi

if [[ ! -s charges ]]; then
    echo "ERROR: xTB charges file missing"
    exit 1
fi

if [[ ! -s wbo ]]; then
    echo "ERROR: xTB WBO file missing"
    exit 1
fi

# ============================================================
# Runtime metadata
# ============================================================

OPT_SECONDS=$(
awk -v start="${START_TIME}" -v end="${OPT_END}" \
    'BEGIN {printf "%.3f", end-start}'
)

SP_SECONDS=$(
awk -v start="${OPT_END}" -v end="${END_TIME}" \
    'BEGIN {printf "%.3f", end-start}'
)

TOTAL_SECONDS=$(
awk -v start="${START_TIME}" -v end="${END_TIME}" \
    'BEGIN {printf "%.3f", end-start}'
)

cat > runtime.txt <<EOF
terminal_task_id=${SLURM_ARRAY_TASK_ID}
id=${ID}
sequence=${SEQUENCE}
length=${LENGTH}
charge=${CHARGE}
multiplicity=${MULTIPLICITY}
atoms=$(head -1 input.xyz)
method=GFN2-xTB
solvent=ALPB_water
optimization=tight
cpus=${SLURM_CPUS_PER_TASK}
optimization_seconds=${OPT_SECONDS}
singlepoint_seconds=${SP_SECONDS}
total_seconds=${TOTAL_SECONDS}
EOF

touch "${COMPLETE_MARKER}"

echo
echo "============================================================"
echo "xTB SUCCESS"
echo "============================================================"
echo "ID:            ${ID}"
echo "Opt seconds:   ${OPT_SECONDS}"
echo "SP seconds:    ${SP_SECONDS}"
echo "Total seconds: ${TOTAL_SECONDS}"
echo "Output:        ${OUTPUT_DIR}"
echo "============================================================"
