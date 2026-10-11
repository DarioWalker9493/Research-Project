#!/bin/bash
#SBATCH --job-name=xtb_orca_rec
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --mem=64G
#SBATCH --time=1-00:00:00
#SBATCH --output=logs/qm/production/orca_xtb_recovery_%A_%a.out
#SBATCH --error=logs/qm/production/orca_xtb_recovery_%A_%a.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=dario.walker@students.unibe.ch

set -euo pipefail

PROJECT="/data/users/dwalker/Research-Project"

ORCA_DIR="/data/users/dwalker/software/orca/orca_6_1_1_linux_x86-64_shared_openmpi418_nodmrg"
MPI_DIR="/data/users/dwalker/software/openmpi/4.1.8"

export PATH="${MPI_DIR}/bin:${PATH}"
export LD_LIBRARY_PATH="${MPI_DIR}/lib:${LD_LIBRARY_PATH:-}"

ORCA="${ORCA_DIR}/orca"
MANIFEST="${PROJECT}/artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv"

eval "$(
python - "$MANIFEST" "$SLURM_ARRAY_TASK_ID" <<'PY'
import csv, shlex, sys

manifest = sys.argv[1]
wanted = int(sys.argv[2])

with open(manifest, newline="") as f:
    row = next(
        r for r in csv.DictReader(f)
        if int(r["recovery_id"]) == wanted
    )

for key in ["peptide_id","charge","natoms","group","source_task_id"]:
    print(key.upper() + "=" + shlex.quote(str(row[key])))
PY
)"

SRC="${PROJECT}/data/qm/msa_free/xtb/gfn2_alpb_water/${PEPTIDE_ID}/input.xyz"
OUT="${PROJECT}/data/qm/msa_free/xtb_orca_native/crash_recovery/${PEPTIDE_ID}"

mkdir -p "$OUT"
cd "$OUT"

if [[ -f _ORCA_XTB_COMPLETE ]]; then
    echo "Already complete: ${PEPTIDE_ID}"
    exit 0
fi

rm -f _ORCA_XTB_FAILED
rm -f orca.* runtime_seconds.txt metadata.txt

cp "$SRC" input.xyz

cat > orca.inp <<EOF2
! Native-GFN2-xTB ALPB(Water) L-Opt LooseOpt

%pal
  nprocs ${SLURM_NTASKS}
end

%geom
  MaxIter 1800
end

* xyzfile ${CHARGE} 1 input.xyz
EOF2

cleanup_tmp() {
    rm -f orca.* runtime_seconds.txt metadata.txt 2>/dev/null || true
}

trap cleanup_tmp EXIT
trap 'cleanup_tmp; exit 143' TERM INT

START=$(date +%s)

echo "Peptide: ${PEPTIDE_ID}"
echo "Group: ${GROUP}"
echo "Original task: ${SOURCE_TASK_ID}"
echo "Atoms: ${NATOMS}"
echo "Charge: ${CHARGE}"
echo "MPI ranks: ${SLURM_NTASKS}"
echo "Started: $(date)"

set +e
"$ORCA" orca.inp > orca.out 2> orca.err
RC=$?
set -e

END=$(date +%s)
echo "$((END-START))" > runtime_seconds.txt

if [[ "$RC" -ne 0 ]]; then
    echo "ERROR: ORCA exit code ${RC}"
    touch _ORCA_XTB_FAILED
    exit "$RC"
fi

if ! grep -q "ORCA TERMINATED NORMALLY" orca.out; then
    echo "ERROR: ORCA did not terminate normally"
    touch _ORCA_XTB_FAILED
    exit 1
fi

if ! grep -qi "OPTIMIZATION HAS CONVERGED" orca.out; then
    echo "ERROR: geometry optimization did not converge"
    touch _ORCA_XTB_FAILED
    exit 1
fi

if [[ ! -s orca.xyz ]]; then
    echo "ERROR: optimized geometry missing"
    touch _ORCA_XTB_FAILED
    exit 1
fi

cat > metadata.txt <<EOF2
peptide_id=${PEPTIDE_ID}
group=${GROUP}
source_task_id=${SOURCE_TASK_ID}
natoms=${NATOMS}
charge=${CHARGE}
method=ORCA Native-GFN2-xTB ALPB(Water) L-Opt
mpi_ranks=${SLURM_NTASKS}
EOF2

touch _ORCA_XTB_COMPLETE

echo "SUCCESS: ${PEPTIDE_ID}"
echo "Finished: $(date)"
