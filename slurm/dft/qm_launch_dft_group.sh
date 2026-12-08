#!/bin/bash

#SBATCH --job-name=dft_launcher
#SBATCH --partition=pshort_el8
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:30:00
#SBATCH --output=logs/qm/production/%x_%j.out
#SBATCH --error=logs/qm/production/%x_%j.err
#SBATCH --mail-type=FAIL
#SBATCH --mail-user=dario.walker@students.unibe.ch

set -euo pipefail

PROJECT="/data/users/dwalker/Research-Project"

: "${GROUP:?GROUP missing}"
: "${MANIFEST:?MANIFEST missing}"
: "${TASK_KEY:?TASK_KEY missing}"

cd "${PROJECT}"

ASSIGNMENTS="${PROJECT}/src/qm/xTB_DFT_production/manifests/dft_tier_assignments.csv"
DFT_SCRIPT="${PROJECT}/slurm/dft/qm_dft_r2scan3c_opt_array.sh"
XTB_ROOT="${PROJECT}/data/qm/msa_free/xtb/gfn2_alpb_water"

mkdir -p logs/qm/production

get_ready_spec () {

    TIER="$1"

    python - \
        "${ASSIGNMENTS}" \
        "${XTB_ROOT}" \
        "${GROUP}" \
        "${TIER}" <<'PY'
import csv
import sys
from pathlib import Path

csv_file = Path(sys.argv[1])
xtb_root = Path(sys.argv[2])
group = sys.argv[3]
tier = sys.argv[4]

ids = []

with csv_file.open(newline="") as f:
    for r in csv.DictReader(f):

        if r["group"] != group:
            continue

        if r["tier"] != tier:
            continue

        pid = r["peptide_id"].strip().lower()

        if (
            xtb_root
            / pid
            / "_XTB_COMPLETE"
        ).exists():
            ids.append(int(r["task_id"]))

ids.sort()

if not ids:
    raise SystemExit(0)

parts = []
start = prev = ids[0]

for x in ids[1:]:

    if x == prev + 1:
        prev = x
        continue

    parts.append(
        str(start)
        if start == prev
        else f"{start}-{prev}"
    )

    start = prev = x

parts.append(
    str(start)
    if start == prev
    else f"{start}-{prev}"
)

print(",".join(parts))
PY
}


for TIER in 2h 4h 8h 12h
do

    case "${TIER}" in

        2h)
            TIME="02:00:00"
            MEM="64G"
            CAP=8
            ;;

        4h)
            TIME="04:00:00"
            MEM="128G"
            CAP=4
            ;;

        8h)
            TIME="08:00:00"
            MEM="220G"
            CAP=2
            ;;

        12h)
            TIME="12:00:00"
            MEM="220G"
            CAP=1
            ;;

    esac

    SPEC=$(get_ready_spec "${TIER}")

    if [[ -z "${SPEC}" ]]; then
        echo "${GROUP} ${TIER}: no successful xTB structures"
        continue
    fi

    echo "Submitting ${GROUP} ${TIER}"

    sbatch \
        --job-name="dft_${GROUP}_${TIER}" \
        --time="${TIME}" \
        --mem="${MEM}" \
        --array="${SPEC}%${CAP}" \
        --export="ALL,MANIFEST=${MANIFEST},TASK_KEY=${TASK_KEY}" \
        "${DFT_SCRIPT}"

done
