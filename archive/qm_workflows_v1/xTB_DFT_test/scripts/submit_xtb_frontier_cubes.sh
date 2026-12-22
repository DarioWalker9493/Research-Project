#!/bin/bash

#SBATCH --job-name=xtb_cubes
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
CHARGE=3
UHF=0


# ============================================================
# Paths
# ============================================================

PROJECT_DIR="/data/users/dwalker/Research-Project"
QM_DIR="${PROJECT_DIR}/src/qm/xTB_DFT_test"

INPUT_XYZ="${QM_DIR}/xtb/gfn2_alpb_water/${ID}/xtbopt.xyz"

OUTPUT_DIR="${QM_DIR}/xtb/frontier_orbitals/${ID}"
CUBE_DIR="${OUTPUT_DIR}/cubes"

XTB="/data/users/dwalker/conda-envs/research-project/bin/xtb"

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

export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK}"
export MKL_NUM_THREADS="${SLURM_CPUS_PER_TASK}"


# ============================================================
# Checks
# ============================================================

[[ -f "${INPUT_XYZ}" ]] || {
    echo "ERROR: geometry not found:"
    echo "${INPUT_XYZ}"
    exit 1
}

[[ -x "${XTB}" ]] || {
    echo "ERROR: xTB not found"
    exit 1
}

[[ -x "${ORCA_PLOT}" ]] || {
    echo "ERROR: orca_plot not found"
    exit 1
}


# ============================================================
# Setup
# ============================================================

mkdir -p "${OUTPUT_DIR}"
mkdir -p "${CUBE_DIR}"

cd "${OUTPUT_DIR}"

cp "${INPUT_XYZ}" input.xyz

rm -f ./*.gbw
rm -f molden.input
rm -f "${CUBE_DIR}"/*.cube

N_ATOMS=$(head -1 input.xyz)


# ============================================================
# xTB control
#
# Write:
#   - Molden file -> determine occupations automatically
#   - ORCA GBW    -> use with orca_plot
# ============================================================

cat > xtb_orbitals.inp <<'EOF'
$write
   mos=true
   gbw=true
$end
EOF


# ============================================================
# Run xTB SP
# ============================================================

echo "============================================================"
echo "GFN2-xTB frontier orbital cube generation"
echo "============================================================"
echo "ID:        ${ID}"
echo "Sequence:  ${SEQUENCE}"
echo "Atoms:     ${N_ATOMS}"
echo "Charge:    ${CHARGE}"
echo "Geometry:  GFN2-xTB optimized"
echo "Solvent:   ALPB water"
echo "============================================================"

START=$(date +%s.%N)

"${XTB}" input.xyz \
    --gfn 2 \
    --alpb water \
    --chrg "${CHARGE}" \
    --uhf "${UHF}" \
    --input xtb_orbitals.inp \
    --parallel "${SLURM_CPUS_PER_TASK}" \
    > xtb_cubes.out 2>&1

END=$(date +%s.%N)

ELAPSED=$(awk -v s="${START}" -v e="${END}" \
    'BEGIN {printf "%.3f", e-s}')


# ============================================================
# Validate xTB
# ============================================================

if ! grep -qi "normal termination of xtb" xtb_cubes.out; then
    echo "ERROR: xTB did not terminate normally"
    tail -100 xtb_cubes.out
    exit 1
fi

[[ -s molden.input ]] || {
    echo "ERROR: molden.input missing"
    exit 1
}


# ============================================================
# Find xTB-generated GBW
# ============================================================

shopt -s nullglob
GBW_FILES=( *.gbw )

if [[ ${#GBW_FILES[@]} -ne 1 ]]; then
    echo "ERROR: expected exactly one GBW file"
    echo "Found: ${#GBW_FILES[@]}"
    ls -lah
    exit 1
fi

GBW="${GBW_FILES[0]}"
GBW_BASE="${GBW%.gbw}"

echo
echo "GBW generated:"
echo "  ${GBW}"


# ============================================================
# Determine frontier orbitals from Molden occupations
#
# Molden numbering used here:
#   1, 2, 3, ...
#
# ORCA/orca_plot numbering:
#   0, 1, 2, ...
#
# Therefore subtract 1 before passing to orca_plot.
# ============================================================

read M_HOMO M_LUMO <<< "$(
python - <<'PY'
from pathlib import Path

lines = Path("molden.input").read_text(
    errors="ignore"
).splitlines()

energies = []
occupations = []

inside_mo = False

for line in lines:

    s = line.strip()

    if s == "[MO]":
        inside_mo = True
        continue

    if not inside_mo:
        continue

    if s.startswith("Ene="):
        energies.append(
            float(s.split("=", 1)[1])
        )

    elif s.startswith("Occup="):
        occupations.append(
            float(s.split("=", 1)[1])
        )


if len(energies) != len(occupations):
    raise SystemExit(
        "ERROR: Molden energy/occupation mismatch"
    )


occupied = [
    i
    for i, occ in enumerate(occupations, start=1)
    if occ > 1.0e-6
]

virtual = [
    i
    for i, occ in enumerate(occupations, start=1)
    if occ <= 1.0e-6
]


if not occupied or not virtual:
    raise SystemExit(
        "ERROR: unable to determine frontier orbitals"
    )


print(
    occupied[-1],
    virtual[0],
)
PY
)"


M_HOMO_MINUS_1=$((M_HOMO - 1))
M_LUMO_PLUS_1=$((M_LUMO + 1))


# Convert Molden 1-based -> ORCA 0-based
O_HOMO_MINUS_1=$((M_HOMO_MINUS_1 - 1))
O_HOMO=$((M_HOMO - 1))
O_LUMO=$((M_LUMO - 1))
O_LUMO_PLUS_1=$((M_LUMO_PLUS_1 - 1))


echo
echo "Frontier orbitals"
echo "------------------------------------------------------------"
echo "Molden HOMO-1: ${M_HOMO_MINUS_1}"
echo "Molden HOMO:   ${M_HOMO}"
echo "Molden LUMO:   ${M_LUMO}"
echo "Molden LUMO+1: ${M_LUMO_PLUS_1}"
echo
echo "orca_plot HOMO-1: ${O_HOMO_MINUS_1}"
echo "orca_plot HOMO:   ${O_HOMO}"
echo "orca_plot LUMO:   ${O_LUMO}"
echo "orca_plot LUMO+1: ${O_LUMO_PLUS_1}"
echo "------------------------------------------------------------"


# ============================================================
# Cube generation
#
# Same setup as DFT:
#   grid = 80
#   format = Gaussian Cube
#   operator = alpha
# ============================================================

generate_cube() {

    local orbital="$1"
    local label="$2"

    local generated="${GBW_BASE}.mo${orbital}a.cube"

    rm -f "${generated}"

    echo
    echo "Generating ${label} (MO ${orbital})"

    "${ORCA_PLOT}" "${GBW}" -i <<EOF
1
1
2
${orbital}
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

    if [[ ! -s "${generated}" ]]; then
        echo "ERROR: expected cube not generated:"
        echo "${generated}"
        exit 1
    fi

    mv \
        "${generated}" \
        "${CUBE_DIR}/${ID}_${label}.cube"
}


generate_cube "${O_HOMO_MINUS_1}" "HOMO-1"
generate_cube "${O_HOMO}"         "HOMO"
generate_cube "${O_LUMO}"         "LUMO"
generate_cube "${O_LUMO_PLUS_1}"  "LUMO+1"


# ============================================================
# Metadata
# ============================================================

cat > "${CUBE_DIR}/frontier_orbitals.txt" <<EOF
id=${ID}
sequence=${SEQUENCE}
method=GFN2-xTB
solvent=ALPB_water
geometry=GFN2-xTB_optimized
grid=80
format=Gaussian_Cube
molden_HOMO_minus_1=${M_HOMO_MINUS_1}
molden_HOMO=${M_HOMO}
molden_LUMO=${M_LUMO}
molden_LUMO_plus_1=${M_LUMO_PLUS_1}
orca_plot_HOMO_minus_1=${O_HOMO_MINUS_1}
orca_plot_HOMO=${O_HOMO}
orca_plot_LUMO=${O_LUMO}
orca_plot_LUMO_plus_1=${O_LUMO_PLUS_1}
xtb_runtime_seconds=${ELAPSED}
EOF


# ============================================================
# Validate
# ============================================================

for LABEL in HOMO-1 HOMO LUMO LUMO+1
do

    FILE="${CUBE_DIR}/${ID}_${LABEL}.cube"

    [[ -s "${FILE}" ]] || {
        echo "ERROR: missing ${FILE}"
        exit 1
    }

done

touch "${CUBE_DIR}/_COMPLETE"


# ============================================================
# Summary
# ============================================================

echo
echo "============================================================"
echo "xTB FRONTIER CUBES COMPLETE"
echo "============================================================"

ls -lh "${CUBE_DIR}"/*.cube

echo
cat "${CUBE_DIR}/frontier_orbitals.txt"

echo
echo "Finished: $(date)"
echo "============================================================"