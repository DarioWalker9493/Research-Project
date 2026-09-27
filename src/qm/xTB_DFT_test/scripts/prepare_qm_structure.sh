#!/bin/bash

set -euo pipefail

PROJECT_DIR="/data/users/dwalker/Research-Project"
QM_DIR="${PROJECT_DIR}/src/qm/xTB_DFT_test"

ID="${1:-dbaasps_16034}"

CIF="${QM_DIR}/structures/${ID}_model.cif"
OUTDIR="${QM_DIR}/xtb/${ID}"

mkdir -p "${OUTDIR}"

module load OpenBabel/3.1.1-gompi-2021a

if [[ ! -f "${CIF}" ]]; then
    echo "ERROR: CIF not found:"
    echo "  ${CIF}"
    exit 1
fi

echo "============================================================"
echo "Preparing QM structure"
echo "============================================================"
echo "ID:       ${ID}"
echo "Input:    ${CIF}"
echo "Output:   ${OUTDIR}"
echo

# Add hydrogens / protonate approximately at physiological pH.
obabel "${CIF}" \
    -O "${OUTDIR}/${ID}_pH7.pdb" \
    -p 7.4

# Convert protonated structure to XYZ for xTB.
obabel "${OUTDIR}/${ID}_pH7.pdb" \
    -O "${OUTDIR}/${ID}.xyz"

echo
echo "Generated:"
ls -lh "${OUTDIR}"

echo
echo "OpenBabel molecular properties:"
obprop "${OUTDIR}/${ID}_pH7.pdb" || true

echo
echo "============================================================"
echo "Preparation complete"
echo "============================================================"

