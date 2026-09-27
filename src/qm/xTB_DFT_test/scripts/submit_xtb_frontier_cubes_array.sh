#!/bin/bash

#SBATCH --job-name=xtb_mo_array
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=01:00:00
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

XTB_GEOM_ROOT="${QM_DIR}/xtb/gfn2_alpb_water"
XTB_ORBITAL_ROOT="${QM_DIR}/xtb/frontier_orbitals"

DFT_ROOT="${QM_DIR}/dft/r2scan3c_same_xtb_geometry"

XTB="/data/users/dwalker/conda-envs/research-project/bin/xtb"

MULTIWFN_DIR="/data/users/dwalker/software/multiwfn/Multiwfn_3.8_bin_Linux_noGUI"
MULTIWFN="${MULTIWFN_DIR}/Multiwfn_noGUI"
SETTINGS="${MULTIWFN_DIR}/settings.ini"


# ============================================================
# Environment
# ============================================================

export Multiwfnpath="${MULTIWFN_DIR}"

export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK}"
export MKL_NUM_THREADS="${SLURM_CPUS_PER_TASK}"
export OMP_STACKSIZE=1G


# ============================================================
# Read peptide from manifest
#
# columns:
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

UHF=0


# ============================================================
# Peptide-specific paths
# ============================================================

INPUT_XYZ="${XTB_GEOM_ROOT}/${ID}/xtbopt.xyz"

OUTPUT_DIR="${XTB_ORBITAL_ROOT}/${ID}"
CUBE_DIR="${OUTPUT_DIR}/cubes"

DFT_ORBITAL_DIR="${DFT_ROOT}/${ID}/orbitals"
DFT_TEMPLATE="${DFT_ORBITAL_DIR}/${ID}_HOMO.cube"


# ============================================================
# Checks
# ============================================================

if [[ ! -s "${INPUT_XYZ}" ]]; then
    echo "ERROR: xTB optimized geometry missing:"
    echo "  ${INPUT_XYZ}"
    exit 1
fi

if [[ ! -s "${DFT_TEMPLATE}" ]]; then
    echo "ERROR: DFT HOMO cube template missing:"
    echo "  ${DFT_TEMPLATE}"
    exit 1
fi

if [[ ! -x "${XTB}" ]]; then
    echo "ERROR: xTB executable missing:"
    echo "  ${XTB}"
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
# Skip if cubes already complete
# ============================================================

if [[ -f "${CUBE_DIR}/_CUBES_COMPLETE" ]]; then

    N_CUBES=$(
        find "${CUBE_DIR}" \
            -maxdepth 1 \
            -type f \
            -name "${ID}_*.cube" \
        | wc -l
    )

    if [[ "${N_CUBES}" -eq 4 ]]; then
        echo "Already complete -- skipping."
        echo "ID:       ${ID}"
        echo "Sequence: ${SEQUENCE}"
        exit 0
    fi
fi


# ============================================================
# Setup
# ============================================================

mkdir -p "${OUTPUT_DIR}"
mkdir -p "${CUBE_DIR}"

rm -f "${CUBE_DIR}"/*.cub
rm -f "${CUBE_DIR}"/*.cube
rm -f "${CUBE_DIR}/_CUBES_COMPLETE"

cp "${INPUT_XYZ}" \
   "${OUTPUT_DIR}/input.xyz"

cd "${OUTPUT_DIR}"

N_ATOMS=$(head -1 input.xyz)


# ============================================================
# Information
# ============================================================

echo "============================================================"
echo "xTB + Multiwfn frontier orbital array"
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
echo "Panel:         ${PANEL}"

echo
echo "xTB method:    GFN2-xTB"
echo "Solvent:       ALPB water"
echo "Geometry:      GFN2-xTB optimized"

echo
echo "DFT grid template:"
echo "  ${DFT_TEMPLATE}"

echo "============================================================"


# ============================================================
# xTB single point + Molden orbitals
# ============================================================

rm -f molden.input

XTB_START=$(date +%s.%N)

"${XTB}" input.xyz \
    --gfn 2 \
    --alpb water \
    --chrg "${CHARGE}" \
    --uhf "${UHF}" \
    --molden \
    --parallel "${SLURM_CPUS_PER_TASK}" \
    > xtb_frontier.out 2>&1

XTB_END=$(date +%s.%N)

XTB_ELAPSED=$(
    awk \
        -v s="${XTB_START}" \
        -v e="${XTB_END}" \
        'BEGIN {printf "%.3f", e-s}'
)


# ============================================================
# Validate xTB
# ============================================================

if ! grep -qi "normal termination of xtb" xtb_frontier.out; then

    echo
    echo "ERROR: xTB did not terminate normally"
    echo

    tail -100 xtb_frontier.out

    exit 1
fi

if [[ ! -s molden.input ]]; then
    echo "ERROR: molden.input missing"
    exit 1
fi


# ============================================================
# Determine frontier orbitals + energies
#
# Molden numbering here is 1-based.
# ============================================================

FRONTIER_INFO=$(
python - <<'PY'
from pathlib import Path

HARTREE_TO_EV = 27.211386245988

lines = Path("molden.input").read_text(
    errors="replace"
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
        "ERROR: energy/occupation count mismatch"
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


if not occupied:
    raise SystemExit("ERROR: no occupied orbitals")

if not virtual:
    raise SystemExit("ERROR: no virtual orbitals")


homo = occupied[-1]
lumo = virtual[0]

hm1 = homo - 1
lp1 = lumo + 1


def energy(index):
    return energies[index - 1]


values = [
    hm1,
    homo,
    lumo,
    lp1,
    energy(hm1),
    energy(homo),
    energy(lumo),
    energy(lp1),
    energy(homo) * HARTREE_TO_EV,
    energy(lumo) * HARTREE_TO_EV,
    (energy(lumo) - energy(homo)) * HARTREE_TO_EV,
]

print(" ".join(str(x) for x in values))
PY
)

read \
    HOMO_MINUS_1 \
    HOMO \
    LUMO \
    LUMO_PLUS_1 \
    E_HM1_EH \
    E_HOMO_EH \
    E_LUMO_EH \
    E_LP1_EH \
    E_HOMO_EV \
    E_LUMO_EV \
    GAP_EV \
    <<< "${FRONTIER_INFO}"


echo
echo "Frontier orbitals:"
echo "------------------------------------------------------------"
echo "HOMO-1: ${HOMO_MINUS_1}   ${E_HM1_EH} Eh"
echo "HOMO:   ${HOMO}   ${E_HOMO_EH} Eh"
echo "LUMO:   ${LUMO}   ${E_LUMO_EH} Eh"
echo "LUMO+1: ${LUMO_PLUS_1}   ${E_LP1_EH} Eh"
echo
echo "HOMO:    ${E_HOMO_EV} eV"
echo "LUMO:    ${E_LUMO_EV} eV"
echo "Gap:     ${GAP_EV} eV"
echo "------------------------------------------------------------"


# ============================================================
# Prepare Multiwfn input
# ============================================================

cp molden.input \
   "${CUBE_DIR}/${ID}_xtb.molden"

cd "${CUBE_DIR}"


# ============================================================
# Multiwfn cube generation
#
# 200 -> Other functions Part 2
# 3   -> multiple orbital wavefunction cubes
#
# Grid mode 8:
# use existing cube geometry exactly.
#
# Separate cube output files.
# ============================================================

MW_START=$(date +%s.%N)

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

MW_END=$(date +%s.%N)

MW_ELAPSED=$(
    awk \
        -v s="${MW_START}" \
        -v e="${MW_END}" \
        'BEGIN {printf "%.3f", e-s}'
)


# ============================================================
# Rename Multiwfn output
# ============================================================

rename_cube() {

    local MO="$1"
    local LABEL="$2"

    local SOURCE
    SOURCE=$(printf "orb%06d.cub" "${MO}")

    local TARGET="${ID}_${LABEL}.cube"

    if [[ ! -s "${SOURCE}" ]]; then

        echo
        echo "ERROR: expected Multiwfn cube missing:"
        echo "  ${SOURCE}"

        echo
        echo "Last Multiwfn output:"
        tail -100 multiwfn_frontier.out

        exit 1
    fi

    mv "${SOURCE}" "${TARGET}"
}


rename_cube "${HOMO_MINUS_1}" "HOMO-1"
rename_cube "${HOMO}"         "HOMO"
rename_cube "${LUMO}"         "LUMO"
rename_cube "${LUMO_PLUS_1}"  "LUMO+1"


# ============================================================
# Verify exact DFT grid match
# ============================================================

python - "${DFT_TEMPLATE}" \
    "${ID}_HOMO-1.cube" \
    "${ID}_HOMO.cube" \
    "${ID}_LUMO.cube" \
    "${ID}_LUMO+1.cube" <<'PY'

import sys
from pathlib import Path


def cube_grid(path):

    lines = Path(path).read_text(
        errors="replace"
    ).splitlines()

    if len(lines) < 6:
        raise RuntimeError(
            f"Invalid cube file: {path}"
        )

    origin_fields = lines[2].split()

    origin = tuple(
        float(x)
        for x in origin_fields[1:4]
    )

    vectors = []

    for line in lines[3:6]:

        fields = line.split()

        vectors.append(
            (
                int(fields[0]),
                float(fields[1]),
                float(fields[2]),
                float(fields[3]),
            )
        )

    return origin, tuple(vectors)


reference = cube_grid(sys.argv[1])

for filename in sys.argv[2:]:

    current = cube_grid(filename)

    if current != reference:

        raise SystemExit(
            f"ERROR: cube grid mismatch: {filename}"
        )

    print(
        f"Grid match: {Path(filename).name}"
    )

print("All xTB cubes match DFT grid.")
PY


# ============================================================
# Metadata
# ============================================================

cat > frontier_orbitals.txt <<EOF
id=${ID}
sequence=${SEQUENCE}
length=${LENGTH}
charge=${CHARGE}
method=GFN2-xTB
solvent=ALPB_water
geometry=GFN2-xTB_optimized
cube_generator=Multiwfn_3.8
grid_template=${DFT_TEMPLATE}

HOMO_minus_1=${HOMO_MINUS_1}
HOMO=${HOMO}
LUMO=${LUMO}
LUMO_plus_1=${LUMO_PLUS_1}

HOMO_minus_1_Eh=${E_HM1_EH}
HOMO_Eh=${E_HOMO_EH}
LUMO_Eh=${E_LUMO_EH}
LUMO_plus_1_Eh=${E_LP1_EH}

HOMO_eV=${E_HOMO_EV}
LUMO_eV=${E_LUMO_EV}
HOMO_LUMO_gap_eV=${GAP_EV}

xtb_runtime_seconds=${XTB_ELAPSED}
multiwfn_runtime_seconds=${MW_ELAPSED}
EOF


# ============================================================
# Validate final cubes
# ============================================================

for LABEL in HOMO-1 HOMO LUMO LUMO+1
do

    FILE="${ID}_${LABEL}.cube"

    if [[ ! -s "${FILE}" ]]; then
        echo "ERROR: missing final cube:"
        echo "  ${FILE}"
        exit 1
    fi

done


touch _CUBES_COMPLETE


# ============================================================
# Summary
# ============================================================

echo
echo "============================================================"
echo "xTB FRONTIER CUBES COMPLETE"
echo "============================================================"

echo "ID:             ${ID}"
echo "Sequence:       ${SEQUENCE}"
echo "Atoms:          ${N_ATOMS}"
echo "Charge:         ${CHARGE}"

echo
echo "xTB runtime:    ${XTB_ELAPSED} s"
echo "Multiwfn:       ${MW_ELAPSED} s"
echo "xTB gap:        ${GAP_EV} eV"

echo
echo "Generated:"

ls -lh \
    "${ID}_HOMO-1.cube" \
    "${ID}_HOMO.cube" \
    "${ID}_LUMO.cube" \
    "${ID}_LUMO+1.cube"

echo
echo "Finished:"
echo "  $(date)"

echo "============================================================"