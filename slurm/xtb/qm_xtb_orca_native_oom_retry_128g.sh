#!/usr/bin/env bash
#SBATCH --job-name=xtb_oom_retry
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --mem=128G
#SBATCH --time=1-00:00:00
#SBATCH --output=logs/qm/production/orca_xtb_oom_retry_%j.out
#SBATCH --error=logs/qm/production/orca_xtb_oom_retry_%j.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=dario.walker@students.unibe.ch

set -euo pipefail

PROJECT="/data/users/dwalker/Research-Project"
MANIFEST="${PROJECT}/artifacts/qm_xtb_recovery_20261009/orca_crash_recovery_manifest.csv"
RETRY_BASE="${PROJECT}/data/qm/msa_free/xtb_orca_native/crash_recovery_retries_20261017/oom"

ORCA_DIR="/data/users/dwalker/software/orca/orca_6_1_1_linux_x86-64_shared_openmpi418_nodmrg"
MPI_DIR="/data/users/dwalker/software/openmpi/4.1.8"
export PATH="${MPI_DIR}/bin:${PATH}"
export LD_LIBRARY_PATH="${MPI_DIR}/lib:${LD_LIBRARY_PATH:-}"
ORCA="${ORCA_DIR}/orca"

RETRY_ID="${1:?Usage: sbatch slurm/xtb/qm_xtb_orca_native_oom_retry_128g.sh 16}"
if [[ ! "$RETRY_ID" =~ ^[0-9]+$ ]]; then
    echo "ERROR: Retry ID must be a nonnegative integer: ${RETRY_ID}" >&2
    exit 2
fi
if [[ ! -s "$MANIFEST" || ! -x "$ORCA" ]]; then
    echo "ERROR: Manifest missing or ORCA binary not executable" >&2
    exit 2
fi

# Reuse the *original* array's recovery_id, chemistry group, charge, and input.
eval "$(
python3 - "$MANIFEST" "$RETRY_ID" <<'PY'
import csv
import shlex
import sys

manifest_path = sys.argv[1]
wanted = int(sys.argv[2])
with open(manifest_path, newline="", encoding="utf-8") as handle:
    hits = [r for r in csv.DictReader(handle) if int(r["recovery_id"]) == wanted]
if len(hits) != 1:
    raise SystemExit(f"Expected one manifest row for recovery_id={wanted}, got {len(hits)}")
row = hits[0]
for key in ("peptide_id", "charge", "natoms", "group", "source_task_id"):
    print(f"{key.upper()}={shlex.quote(str(row[key]))}")
PY
)"

SRC="${PROJECT}/data/qm/msa_free/xtb/gfn2_alpb_water/${PEPTIDE_ID}/input.xyz"
OUT="${RETRY_BASE}/${PEPTIDE_ID}"
if [[ ! -s "$SRC" ]]; then
    echo "ERROR: Missing source geometry: ${SRC}" >&2
    exit 2
fi

# Refuse to overwrite any earlier retry, even an incomplete one.
if [[ -e "$OUT" ]]; then
    echo "ERROR: Retry output already exists; refusing overwrite: ${OUT}" >&2
    exit 3
fi
mkdir -p "$RETRY_BASE"
mkdir "$OUT"
cd "$OUT"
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

# Unlike the original array script, deliberately do NOT install an EXIT trap
# that deletes orca.*. Preserve stdout, final geometry, and trajectory for QC.
START=$(date +%s)
echo "Retry ID: ${RETRY_ID}"
echo "Peptide: ${PEPTIDE_ID}"
echo "Group: ${GROUP}; source task: ${SOURCE_TASK_ID}"
echo "Atoms: ${NATOMS}; charge: ${CHARGE}; MPI ranks: ${SLURM_NTASKS}"
echo "Output: ${OUT}"
echo "Started: $(date -Is)"

set +e
"$ORCA" orca.inp > orca.out 2> orca.err
RC=$?
set -e
printf '%s\n' "$(($(date +%s)-START))" > runtime_seconds.txt

if [[ "$RC" -ne 0 ]]; then
    echo "ERROR: ORCA exit code ${RC}" >&2
    touch _ORCA_XTB_FAILED
    exit "$RC"
fi
if ! grep -q 'ORCA TERMINATED NORMALLY' orca.out; then
    echo "ERROR: ORCA did not terminate normally" >&2
    touch _ORCA_XTB_FAILED
    exit 1
fi
if ! grep -qi 'OPTIMIZATION HAS CONVERGED' orca.out; then
    echo "ERROR: geometry optimization did not converge" >&2
    touch _ORCA_XTB_FAILED
    exit 1
fi
if [[ ! -s orca.xyz ]]; then
    echo "ERROR: Optimized geometry missing" >&2
    touch _ORCA_XTB_FAILED
    exit 1
fi

cat > metadata.txt <<EOF2
recovery_id=${RETRY_ID}
peptide_id=${PEPTIDE_ID}
group=${GROUP}
source_task_id=${SOURCE_TASK_ID}
natoms=${NATOMS}
charge=${CHARGE}
method=ORCA Native-GFN2-xTB ALPB(Water) L-Opt
mpi_ranks=${SLURM_NTASKS}
requested_memory=128G
source_xyz=${SRC}
EOF2

touch _ORCA_XTB_COMPLETE
echo "SUCCESS: ${PEPTIDE_ID}"
echo "Finished: $(date -Is)"
