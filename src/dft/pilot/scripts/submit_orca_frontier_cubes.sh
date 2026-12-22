#!/bin/bash

#SBATCH --job-name=orca_orbitals
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=02:00:00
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


# ============================================================
# Paths
# ============================================================

PROJECT_DIR="/data/users/dwalker/Research-Project"

QM_DIR="${PROJECT_DIR}/src/qm/xTB_DFT_test"

DFT_DIR="${QM_DIR}/dft/r2scan3c_same_xtb_geometry/${ID}"

ORBITAL_DIR="${DFT_DIR}/orbitals"

ORCA_DIR="/data/users/dwalker/software/orca/orca_6_1_1_linux_x86-64_shared_openmpi418_nodmrg"

ORCA_PLOT="${ORCA_DIR}/orca_plot"

GBW="${DFT_DIR}/${ID}.gbw"

OUT="${DFT_DIR}/${ID}.out"


# ============================================================
# Environment
# ============================================================

module purge
module load GCC/10.3.0

export PATH="${ORCA_DIR}:${PATH}"
export LD_LIBRARY_PATH="${ORCA_DIR}:${LD_LIBRARY_PATH:-}"


# ============================================================
# Sanity checks
# ============================================================

if [[ ! -f "${GBW}" ]]; then
    echo "ERROR: GBW file not found:"
    echo "  ${GBW}"
    exit 1
fi

if [[ ! -f "${OUT}" ]]; then
    echo "ERROR: ORCA output not found:"
    echo "  ${OUT}"
    exit 1
fi

if [[ ! -x "${ORCA_PLOT}" ]]; then
    echo "ERROR: orca_plot not found:"
    echo "  ${ORCA_PLOT}"
    exit 1
fi


# ============================================================
# Output directory
# ============================================================

mkdir -p "${ORBITAL_DIR}"

cd "${DFT_DIR}"


# ============================================================
# Determine HOMO and LUMO automatically
#
# We use the final ORBITAL ENERGIES section from the ORCA
# output.
# ============================================================

read HOMO LUMO <<< "$(
python - "${OUT}" <<'PY'
import re
import sys
from pathlib import Path

path = Path(sys.argv[1])

lines = path.read_text(
    errors="replace"
).splitlines()

# Find final ORBITAL ENERGIES section.
starts = [
    i
    for i, line in enumerate(lines)
    if "ORBITAL ENERGIES" in line
]

if not starts:
    raise SystemExit(
        "ERROR: ORBITAL ENERGIES section not found"
    )

start = starts[-1]

orbitals = []

pattern = re.compile(
    r"^\s*"
    r"(\d+)"
    r"\s+"
    r"([0-9.]+)"
    r"\s+"
    r"([+-]?\d+(?:\.\d+)?)"
    r"\s+"
    r"([+-]?\d+(?:\.\d+)?)"
)

for line in lines[start + 1:]:

    match = pattern.match(line)

    if match:

        orbital = int(
            match.group(1)
        )

        occupation = float(
            match.group(2)
        )

        energy_eh = float(
            match.group(3)
        )

        energy_ev = float(
            match.group(4)
        )

        orbitals.append(
            (
                orbital,
                occupation,
                energy_eh,
                energy_ev,
            )
        )

    elif orbitals:
        # Once orbital rows have begun, stop when the table ends.
        if line.strip() == "":
            break


occupied = [
    orbital
    for orbital in orbitals
    if orbital[1] > 0.1
]

virtual = [
    orbital
    for orbital in orbitals
    if orbital[1] < 0.1
]


if not occupied:
    raise SystemExit(
        "ERROR: no occupied orbitals found"
    )

if not virtual:
    raise SystemExit(
        "ERROR: no virtual orbitals found"
    )


homo = occupied[-1][0]
lumo = virtual[0][0]

print(
    homo,
    lumo,
)
PY
)"


HOMO_MINUS_1=$((HOMO - 1))
LUMO_PLUS_1=$((LUMO + 1))


# ============================================================
# Information
# ============================================================

echo "============================================================"
echo "ORCA frontier orbital cube generation"
echo "============================================================"

echo "Date:       $(date)"
echo "Host:       $(hostname)"
echo "Job ID:     ${SLURM_JOB_ID}"

echo
echo "ID:         ${ID}"
echo "Sequence:   ${SEQUENCE}"

echo
echo "HOMO-1:     ${HOMO_MINUS_1}"
echo "HOMO:       ${HOMO}"
echo "LUMO:       ${LUMO}"
echo "LUMO+1:     ${LUMO_PLUS_1}"

echo
echo "Grid:       80 x 80 x 80"
echo "Format:     Gaussian Cube"

echo "============================================================"
echo


# ============================================================
# Function: generate one MO cube
#
# orca_plot interactive menu:
#
# 1 -> plot type
#      1 -> molecular orbital
#
# 2 -> orbital number
#
# 3 -> orbital operator
#      0 -> alpha
#
# 4 -> grid resolution
#
# 5 -> output format
#      7 -> Gaussian Cube
#
# 8 -> AO/MO
#      0 -> MO
#
# 11 -> generate plot
# 12 -> exit
# ============================================================

generate_cube() {

    local orbital_index="$1"
    local label="$2"

    echo
    echo "------------------------------------------------------------"
    echo "Generating ${label}"
    echo "Orbital index: ${orbital_index}"
    echo "------------------------------------------------------------"

    # Expected automatic filename created by ORCA.
    local generated_cube="${ID}.mo${orbital_index}a.cube"

    # Remove an old cube with this MO number if present.
    rm -f "${generated_cube}"

    "${ORCA_PLOT}" "${GBW}" -i <<EOF
1
1
2
${orbital_index}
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

    if [[ ! -f "${generated_cube}" ]]; then

        echo "ERROR: expected cube file was not generated:"
        echo "  ${generated_cube}"

        exit 1
    fi

    mv \
        "${generated_cube}" \
        "${ORBITAL_DIR}/${ID}_${label}.cube"

    echo "Created:"
    echo "  ${ORBITAL_DIR}/${ID}_${label}.cube"
}


# ============================================================
# Generate four frontier orbital cubes
# ============================================================

generate_cube \
    "${HOMO_MINUS_1}" \
    "HOMO-1"

generate_cube \
    "${HOMO}" \
    "HOMO"

generate_cube \
    "${LUMO}" \
    "LUMO"

generate_cube \
    "${LUMO_PLUS_1}" \
    "LUMO+1"


# ============================================================
# Save orbital indices
# ============================================================

cat > "${ORBITAL_DIR}/frontier_orbitals.txt" <<EOF
id=${ID}
sequence=${SEQUENCE}
HOMO_minus_1=${HOMO_MINUS_1}
HOMO=${HOMO}
LUMO=${LUMO}
LUMO_plus_1=${LUMO_PLUS_1}
grid=80
format=Gaussian_Cube
method=r2SCAN-3c
geometry=GFN2-xTB_optimized
EOF


# ============================================================
# Validation
# ============================================================

EXPECTED=(
    "${ORBITAL_DIR}/${ID}_HOMO-1.cube"
    "${ORBITAL_DIR}/${ID}_HOMO.cube"
    "${ORBITAL_DIR}/${ID}_LUMO.cube"
    "${ORBITAL_DIR}/${ID}_LUMO+1.cube"
)

for cube in "${EXPECTED[@]}"; do

    if [[ ! -s "${cube}" ]]; then

        echo "ERROR: missing or empty cube:"
        echo "  ${cube}"

        exit 1
    fi

done


touch "${ORBITAL_DIR}/_COMPLETE"


# ============================================================
# Summary
# ============================================================

echo
echo "============================================================"
echo "FRONTIER ORBITAL CUBES COMPLETE"
echo "============================================================"

echo
echo "Generated:"
echo

ls -lh "${ORBITAL_DIR}"/*.cube

echo
echo "Orbital metadata:"
cat "${ORBITAL_DIR}/frontier_orbitals.txt"

echo
echo "Finished:"
echo "  $(date)"

echo "============================================================"