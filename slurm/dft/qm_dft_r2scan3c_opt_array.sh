#!/bin/bash

#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks=16
#SBATCH --cpus-per-task=1
#SBATCH --output=logs/qm/production/%x_%A_%a.out
#SBATCH --error=logs/qm/production/%x_%A_%a.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=dario.walker@students.unibe.ch

set -euo pipefail

PROJECT="/data/users/dwalker/Research-Project"
PYTHON="/data/users/dwalker/conda-envs/research-project/bin/python"

ORCA_DIR="/data/users/dwalker/software/orca/orca_6_1_1_linux_x86-64_shared_openmpi418_nodmrg"
MPI_DIR="/data/users/dwalker/software/openmpi/4.1.8"
ORCA="${ORCA_DIR}/orca"

: "${MANIFEST:?MANIFEST missing}"
: "${TASK_KEY:?TASK_KEY missing}"

module purge
module load GCC/10.3.0

export PATH="${ORCA_DIR}:${MPI_DIR}/bin:${PATH}"
export LD_LIBRARY_PATH="${MPI_DIR}/lib:${ORCA_DIR}:${LD_LIBRARY_PATH:-}"
export OMP_NUM_THREADS=1

cd "${PROJECT}"

PEPTIDE_ID=$(
"${PYTHON}" - "${MANIFEST}" "${TASK_KEY}" "${SLURM_ARRAY_TASK_ID}" <<'PY'
import csv, sys

manifest, task_key, task_id = sys.argv[1], sys.argv[2], int(sys.argv[3])

with open(manifest, newline="") as f:
    for row in csv.DictReader(f):
        if int(row[task_key]) == task_id:
            print(row["peptide_id"].strip().lower())
            raise SystemExit(0)

raise SystemExit(f"No row for {task_key}={task_id}")
PY
)

PREP="${PROJECT}/data/qm/msa_free/prepared/${PEPTIDE_ID}"
XTB="${PROJECT}/data/qm/msa_free/xtb/gfn2_alpb_water/${PEPTIDE_ID}"
DFT="${PROJECT}/data/qm/msa_free/dft/r2scan3c_cpcm_water_opt/${PEPTIDE_ID}"

if [[ -f "${DFT}/_DFT_COMPLETE" ]]; then
    echo "${PEPTIDE_ID}: already complete"
    exit 0
fi

[[ -f "${XTB}/_XTB_COMPLETE" ]] || {
    echo "ERROR: xTB incomplete"
    exit 1
}

[[ -s "${XTB}/xtbopt.xyz" ]] || {
    echo "ERROR: xtbopt.xyz missing"
    exit 1
}

CHARGE=$(tr -d '[:space:]' < "${PREP}/charge.txt")
MULT=$(tr -d '[:space:]' < "${PREP}/multiplicity.txt")

mkdir -p "${DFT}"
cd "${DFT}"

# ORCA can generate multi-GB temporary CPCM/scratch files.
# They are not part of the final result and must not accumulate.
cleanup_orca_tmp() {
    rm -f orca*.tmp 2>/dev/null || true
}
trap cleanup_orca_tmp EXIT
trap 'cleanup_orca_tmp; exit 143' TERM INT

rm -f _DFT_FAILED
rm -f orca.* start.xyz

cp "${XTB}/xtbopt.xyz" start.xyz

NATOMS=$(head -n1 start.xyz)

cat > orca.inp <<EOF
! r2SCAN-3c Opt TightSCF CPCM(Water)

%pal
  nprocs 16
end

%maxcore 1500

%scf
  MaxIter 300
end

%geom
  MaxIter 200
end

* xyzfile ${CHARGE} ${MULT} start.xyz
EOF

echo "============================================"
echo "DFT OPT"
echo "Peptide: ${PEPTIDE_ID}"
echo "Atoms:   ${NATOMS}"
echo "Charge:  ${CHARGE}"
echo "Start:   $(date)"
echo "============================================"

T0=$(date +%s)

if ! "${ORCA}" orca.inp > orca.out 2> orca.err; then
    touch _DFT_FAILED
    exit 1
fi

T1=$(date +%s)
RUNTIME=$((T1-T0))

if ! grep -q "ORCA TERMINATED NORMALLY" orca.out; then
    echo "ERROR: abnormal ORCA termination"
    touch _DFT_FAILED
    exit 1
fi

if ! grep -qi "OPTIMIZATION HAS CONVERGED" orca.out; then
    echo "ERROR: optimization not converged"
    touch _DFT_FAILED
    exit 1
fi

if [[ ! -s orca.xyz ]]; then
    echo "ERROR: final orca.xyz missing"
    touch _DFT_FAILED
    exit 1
fi

grep "FINAL SINGLE POINT ENERGY" orca.out \
    | tail -1 > final_energy.txt || true

cat > metadata.txt <<EOF
peptide_id=${PEPTIDE_ID}
task_id=${SLURM_ARRAY_TASK_ID}
atoms=${NATOMS}
charge=${CHARGE}
multiplicity=${MULT}
method=r2SCAN-3c
solvation=CPCM(Water)
optimization=Opt
runtime_seconds=${RUNTIME}
slurm_job_id=${SLURM_JOB_ID}
EOF

echo "${RUNTIME}" > runtime_seconds.txt

rm -f _DFT_FAILED
touch _DFT_COMPLETE

echo "DFT OPT SUCCESS"
echo "Runtime: ${RUNTIME} s"
