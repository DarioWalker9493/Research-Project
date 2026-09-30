#!/bin/bash

#SBATCH --job-name=orca_mo_cubes
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=02:00:00
#SBATCH --array=0-7%4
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

DFT_ROOT="${QM_DIR}/dft/r2scan3c_same_xtb_geometry"

ORCA_DIR="/data/users/dwalker/software/orca/orca_6_1_1_linux_x86-64_shared_openmpi418_nodmrg"
MPI_DIR="/data/users/dwalker/software/openmpi/4.1.8"

ORCA_PLOT="${ORCA_DIR}/orca_plot"


# ============================================================
# Environment
# ============================================================

module purge
module load GCC/10.3.0

export PATH="${ORCA_DIR}:${MPI_DIR}/bin:${PATH}"
export LD_LIBRARY_PATH="${MPI_DIR}/lib:${ORCA_DIR}:${LD_LIBRARY_PATH:-}"

export OMP_NUM_THREADS=1


# ============================================================
# Read peptide from manifest
#
# Columns:
# id,sequence,length,nominal_charge,panel
# ============================================================

LINE_NUMBER=$((SLURM_ARRAY_TASK_ID + 2))

ROW=$(
    awk -F',' -v n="${LINE_NUMBER}" \
        'NR == n {print; exit}' \
        "${MANIFEST}" \
    | tr -d '\r'
)

if [[ -z "${ROW}" ]]; then
    echo "ERROR: no manifest row for task ${SLURM_ARRAY_TASK_ID}"
    exit 1
fi

IFS=',' read -r ID SEQUENCE LENGTH CHARGE PANEL <<< "${ROW}"


# ============================================================
# Files
# ============================================================

DFT_DIR="${DFT_ROOT}/${ID}"

GBW="${DFT_DIR}/${ID}.gbw"
OUT="${DFT_DIR}/${ID}.out"

ORBITAL_DIR="${DFT_DIR}/orbitals"

mkdir -p "${ORBITAL_DIR}"


# ============================================================
# Checks
# ============================================================

if [[ ! -s "${GBW}" ]]; then
    echo "ERROR: GBW missing:"
    echo "  ${GBW}"
    exit 1
fi

if [[ ! -s "${OUT}" ]]; then
    echo "ERROR: ORCA output missing:"
    echo "  ${OUT}"
    exit 1
fi

if ! grep -q "ORCA TERMINATED NORMALLY" "${OUT}"; then
    echo "ERROR: parent ORCA calculation did not terminate normally"
    exit 1
fi

if [[ ! -x "${ORCA_PLOT}" ]]; then
    echo "ERROR: orca_plot not found:"
    echo "  ${ORCA_PLOT}"
    exit 1
fi


# ============================================================
# Skip if all four cubes already exist
# ============================================================

EXPECTED=(
    "${ORBITAL_DIR}/${ID}_HOMO-1.cube"
    "${ORBITAL_DIR}/${ID}_HOMO.cube"
    "${ORBITAL_DIR}/${ID}_LUMO.cube"
    "${ORBITAL_DIR}/${ID}_LUMO+1.cube"
)

ALL_PRESENT=true

for FILE in "${EXPECTED[@]}"; do
    if [[ ! -s "${FILE}" ]]; then
        ALL_PRESENT=false
        break
    fi
done

if [[ "${ALL_PRESENT}" == true ]]; then
    echo "All frontier cubes already exist -- skipping."
    echo "ID:       ${ID}"
    echo "Sequence: ${SEQUENCE}"
    exit 0
fi


# ============================================================
# Determine HOMO and LUMO automatically
# from final ORBITAL ENERGIES section
# ============================================================

read HOMO LUMO <<< "$(
/data/users/dwalker/conda-envs/research-project/bin/python - "${OUT}" <<'PY'
import re
import sys
from pathlib import Path

path = Path(sys.argv[1])
lines = path.read_text(errors="replace").splitlines()

starts = [
    i for i, line in enumerate(lines)
    if "ORBITAL ENERGIES" in line
]

if not starts:
    raise SystemExit("ERROR: ORBITAL ENERGIES section not found")

start = starts[-1]

pattern = re.compile(
    r"^\s*(\d+)\s+"
    r"([0-9.]+)\s+"
    r"([+-]?\d+(?:\.\d+)?)\s+"
    r"([+-]?\d+(?:\.\d+)?)"
)

orbitals = []

for line in lines[start + 1:]:

    m = pattern.match(line)

    if m:
        orbitals.append(
            (
                int(m.group(1)),
                float(m.group(2)),
                float(m.group(3)),
                float(m.group(4)),
            )
        )

    elif orbitals and line.strip() == "":
        break


occupied = [
    o for o in orbitals
    if o[1] > 0.1
]

virtual = [
    o for o in orbitals
    if o[1] < 0.1
]

if not occupied:
    raise SystemExit("ERROR: no occupied orbitals")

if not virtual:
    raise SystemExit("ERROR: no virtual orbitals")

print(
    occupied[-1][0],
    virtual[0][0]
)
PY
)"

HOMO_MINUS_1=$((HOMO - 1))
LUMO_PLUS_1=$((LUMO + 1))


# ============================================================
# Information
# ============================================================

echo "============================================================"
echo "ORCA frontier orbital cubes"
echo "============================================================"

echo "Date:        $(date)"
echo "Host:        $(hostname)"
echo "Job ID:      ${SLURM_JOB_ID}"
echo "Array task:  ${SLURM_ARRAY_TASK_ID}"

echo
echo "ID:          ${ID}"
echo "Sequence:    ${SEQUENCE}"
echo "Length:      ${LENGTH}"
echo "Charge:      ${CHARGE}"

echo
echo "HOMO-1:      ${HOMO_MINUS_1}"
echo "HOMO:        ${HOMO}"
echo "LUMO:        ${LUMO}"
echo "LUMO+1:      ${LUMO_PLUS_1}"

echo
echo "Grid:        80 x 80 x 80"
echo "Format:      Gaussian Cube"

echo "============================================================"


# ============================================================
# Generate cube
# ============================================================

cd "${DFT_DIR}"

generate_cube() {

    local MO="$1"
    local LABEL="$2"

    local GENERATED="${ID}.mo${MO}a.cube"
    local TARGET="${ORBITAL_DIR}/${ID}_${LABEL}.cube"

    rm -f "${GENERATED}"

    echo
    echo "Generating ${LABEL}"
    echo "MO index: ${MO}"

    "${ORCA_PLOT}" "${GBW}" -i <<EOF
1
1
2
${MO}
3
0
4
80
5
7
8
0
11
12
EOF

    if [[ ! -s "${GENERATED}" ]]; then
        echo "ERROR: cube not generated:"
        echo "  ${GENERATED}"
        exit 1
    fi

    mv "${GENERATED}" "${TARGET}"

    echo "Created:"
    echo "  ${TARGET}"
}


# ============================================================
# Four frontier orbitals
# ============================================================

generate_cube "${HOMO_MINUS_1}" "HOMO-1"
generate_cube "${HOMO}"         "HOMO"
generate_cube "${LUMO}"         "LUMO"
generate_cube "${LUMO_PLUS_1}"  "LUMO+1"


# ============================================================
# Metadata
# ============================================================

cat > "${ORBITAL_DIR}/frontier_orbitals.txt" <<EOF
id=${ID}
sequence=${SEQUENCE}
length=${LENGTH}
charge=${CHARGE}
method=r2SCAN-3c
solvent=CPCM_water
geometry=GFN2-xTB_optimized
HOMO_minus_1=${HOMO_MINUS_1}
HOMO=${HOMO}
LUMO=${LUMO}
LUMO_plus_1=${LUMO_PLUS_1}
grid=80
format=Gaussian_Cube
EOF


# ============================================================
# Final validation
# ============================================================

for FILE in "${EXPECTED[@]}"; do

    if [[ ! -s "${FILE}" ]]; then
        echo "ERROR: missing or empty cube:"
        echo "  ${FILE}"
        exit 1
    fi

done

touch "${ORBITAL_DIR}/_CUBES_COMPLETE"


# ============================================================
# Summary
# ============================================================

echo
echo "============================================================"
echo "DFT FRONTIER CUBES COMPLETE"
echo "============================================================"

ls -lh \
    "${ORBITAL_DIR}/${ID}_HOMO-1.cube" \
    "${ORBITAL_DIR}/${ID}_HOMO.cube" \
    "${ORBITAL_DIR}/${ID}_LUMO.cube" \
    "${ORBITAL_DIR}/${ID}_LUMO+1.cube"

echo
cat "${ORBITAL_DIR}/frontier_orbitals.txt"

echo
echo "Finished: $(date)"
echo "============================================================"