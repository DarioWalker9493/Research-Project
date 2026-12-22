#!/bin/bash

#SBATCH --job-name=xtb_mo_cubes
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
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

HOMO_MINUS_1=150
HOMO=151
LUMO=152
LUMO_PLUS_1=153


# ============================================================
# Paths
# ============================================================

PROJECT_DIR="/data/users/dwalker/Research-Project"
QM_DIR="${PROJECT_DIR}/src/qm/xTB_DFT_test"

XTB_DIR="${QM_DIR}/xtb/frontier_orbitals/${ID}"
MOLDEN_INPUT="${XTB_DIR}/molden.input"

DFT_DIR="${QM_DIR}/dft/r2scan3c_same_xtb_geometry/${ID}"
DFT_TEMPLATE="${DFT_DIR}/orbitals/${ID}_HOMO.cube"

CUBE_DIR="${XTB_DIR}/cubes"

MULTIWFN_DIR="/data/users/dwalker/software/multiwfn/Multiwfn_3.8_bin_Linux_noGUI"
MULTIWFN="${MULTIWFN_DIR}/Multiwfn_noGUI"
SETTINGS="${MULTIWFN_DIR}/settings.ini"


# ============================================================
# Environment
# ============================================================

export Multiwfnpath="${MULTIWFN_DIR}"
export OMP_STACKSIZE=1G
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK}"


# ============================================================
# Checks
# ============================================================

if [[ ! -s "${MOLDEN_INPUT}" ]]; then
    echo "ERROR: Molden file missing:"
    echo "  ${MOLDEN_INPUT}"
    exit 1
fi

if [[ ! -s "${DFT_TEMPLATE}" ]]; then
    echo "ERROR: DFT cube template missing:"
    echo "  ${DFT_TEMPLATE}"
    exit 1
fi

if [[ ! -x "${MULTIWFN}" ]]; then
    echo "ERROR: Multiwfn executable missing:"
    echo "  ${MULTIWFN}"
    exit 1
fi

if [[ ! -s "${SETTINGS}" ]]; then
    echo "ERROR: Multiwfn settings.ini missing:"
    echo "  ${SETTINGS}"
    exit 1
fi


# ============================================================
# Working directory
#
# Rename/copy molden.input to *.molden so Multiwfn can
# recognize the file type cleanly from its extension.
# ============================================================

mkdir -p "${CUBE_DIR}"

rm -f "${CUBE_DIR}"/*.cub
rm -f "${CUBE_DIR}"/*.cube
rm -f "${CUBE_DIR}/_CUBES_COMPLETE"

cp "${MOLDEN_INPUT}" \
   "${CUBE_DIR}/${ID}_xtb.molden"

cd "${CUBE_DIR}"


# ============================================================
# Information
# ============================================================

echo "============================================================"
echo "xTB frontier orbital cube generation with Multiwfn"
echo "============================================================"

echo "Date:          $(date)"
echo "Host:          $(hostname)"
echo "Job ID:        ${SLURM_JOB_ID}"
echo
echo "ID:            ${ID}"
echo "Sequence:      ${SEQUENCE}"
echo
echo "HOMO-1:        ${HOMO_MINUS_1}"
echo "HOMO:          ${HOMO}"
echo "LUMO:          ${LUMO}"
echo "LUMO+1:        ${LUMO_PLUS_1}"
echo
echo "Grid template:"
echo "  ${DFT_TEMPLATE}"
echo
echo "Multiwfn:"
echo "  ${MULTIWFN}"
echo
echo "Threads:       ${SLURM_CPUS_PER_TASK}"
echo "============================================================"


# ============================================================
# Multiwfn
#
# 200 -> Other functions (Part 2)
#   3 -> Generate cube for multiple orbital wavefunctions
#
# orbital list:
#   150,151,152,153
#
# grid mode:
#   8 -> use existing cube file grid exactly
#
# output:
#   1 -> separate cube file for every orbital
#
# Multiwfn produces:
#   orb000150.cub
#   orb000151.cub
#   orb000152.cub
#   orb000153.cub
# ============================================================

START_TIME=$(date +%s.%N)

"${MULTIWFN}" \
    "${ID}_xtb.molden" \
    -nt "${SLURM_CPUS_PER_TASK}" \
    -set "${SETTINGS}" \
    > multiwfn_frontier.out 2>&1 <<EOF
200
3
${HOMO_MINUS_1},${HOMO},${LUMO},${LUMO_PLUS_1}
8
${DFT_TEMPLATE}
1
0
q
EOF

END_TIME=$(date +%s.%N)

ELAPSED=$(
    awk \
        -v start="${START_TIME}" \
        -v end="${END_TIME}" \
        'BEGIN {printf "%.3f", end-start}'
)


# ============================================================
# Validate expected Multiwfn output
# ============================================================

declare -A ORBITALS

ORBITALS["${HOMO_MINUS_1}"]="HOMO-1"
ORBITALS["${HOMO}"]="HOMO"
ORBITALS["${LUMO}"]="LUMO"
ORBITALS["${LUMO_PLUS_1}"]="LUMO+1"


for ORBITAL in \
    "${HOMO_MINUS_1}" \
    "${HOMO}" \
    "${LUMO}" \
    "${LUMO_PLUS_1}"
do

    SOURCE=$(printf "orb%06d.cub" "${ORBITAL}")

    LABEL="${ORBITALS[${ORBITAL}]}"

    TARGET="${ID}_${LABEL}.cube"

    if [[ ! -s "${SOURCE}" ]]; then

        echo
        echo "ERROR: expected Multiwfn cube missing:"
        echo "  ${SOURCE}"
        echo
        echo "Last 100 Multiwfn lines:"
        tail -100 multiwfn_frontier.out

        exit 1
    fi

    mv "${SOURCE}" "${TARGET}"

done


# ============================================================
# Verify that xTB cubes use EXACTLY the same grid geometry
# as the DFT template.
# ============================================================

python - "${DFT_TEMPLATE}" \
    "${ID}_HOMO-1.cube" \
    "${ID}_HOMO.cube" \
    "${ID}_LUMO.cube" \
    "${ID}_LUMO+1.cube" <<'PY'

import sys
from pathlib import Path


def read_grid(path):
    lines = Path(path).read_text(
        errors="replace"
    ).splitlines()

    if len(lines) < 6:
        raise RuntimeError(
            f"Invalid cube file: {path}"
        )

    # line 3 = atom count + origin
    origin_fields = lines[2].split()

    natoms = abs(int(origin_fields[0]))

    origin = tuple(
        float(x)
        for x in origin_fields[1:4]
    )

    grid = []

    for line in lines[3:6]:
        fields = line.split()

        grid.append(
            (
                int(fields[0]),
                float(fields[1]),
                float(fields[2]),
                float(fields[3]),
            )
        )

    return natoms, origin, tuple(grid)


template = sys.argv[1]
reference = read_grid(template)

print("DFT template grid:")
print(reference)

for filename in sys.argv[2:]:

    current = read_grid(filename)

    if current != reference:
        raise SystemExit(
            f"ERROR: grid mismatch: {filename}"
        )

    print(
        f"Grid match: {Path(filename).name}"
    )

print(
    "All xTB cubes use the same grid as the DFT cube."
)

PY


# ============================================================
# Metadata
# ============================================================

cat > frontier_orbitals.txt <<EOF
id=${ID}
sequence=${SEQUENCE}
method=GFN2-xTB
geometry=GFN2-xTB_optimized
source=molden.input
cube_generator=Multiwfn_3.8
grid_template=${DFT_TEMPLATE}
HOMO_minus_1=${HOMO_MINUS_1}
HOMO=${HOMO}
LUMO=${LUMO}
LUMO_plus_1=${LUMO_PLUS_1}
multiwfn_threads=${SLURM_CPUS_PER_TASK}
walltime_seconds=${ELAPSED}
EOF


touch _CUBES_COMPLETE


# ============================================================
# Summary
# ============================================================

echo
echo "============================================================"
echo "xTB FRONTIER ORBITAL CUBES COMPLETE"
echo "============================================================"
echo
echo "Runtime: ${ELAPSED} s"
echo
echo "Generated:"
ls -lh \
    "${ID}_HOMO-1.cube" \
    "${ID}_HOMO.cube" \
    "${ID}_LUMO.cube" \
    "${ID}_LUMO+1.cube"
echo
echo "DFT grid template:"
echo "  ${DFT_TEMPLATE}"
echo
echo "Finished:"
echo "  $(date)"
echo "============================================================"