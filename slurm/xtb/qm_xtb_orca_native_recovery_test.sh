#!/bin/bash
#SBATCH --job-name=xtb_orca_rec
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks=2
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --time=16:00:00
#SBATCH --output=logs/qm/production/orca_xtb_rec_%A_%a.out
#SBATCH --error=logs/qm/production/orca_xtb_rec_%A_%a.err

set -euo pipefail

PROJECT="/data/users/dwalker/Research-Project"
ORCA_DIR="/data/users/dwalker/software/orca/orca_6_1_1_linux_x86-64_shared_openmpi418_nodmrg"
MPI_DIR="/data/users/dwalker/software/openmpi/4.1.8"

export PATH="${MPI_DIR}/bin:${PATH}"
export LD_LIBRARY_PATH="${MPI_DIR}/lib:${LD_LIBRARY_PATH:-}"

ORCA="${ORCA_DIR}/orca"

: "${MANIFEST:?MANIFEST not set}"
: "${TASK_KEY:?TASK_KEY not set}"

TASK_ID="${SLURM_ARRAY_TASK_ID}"

# Resolve peptide + charge from manifest.
eval "$(
python - "$MANIFEST" "$TASK_KEY" "$TASK_ID" <<'PY'
import csv, shlex, sys

manifest, task_key, wanted = sys.argv[1], sys.argv[2], int(sys.argv[3])

with open(manifest, newline="") as f:
    r = csv.DictReader(f)

    row = next((x for x in r if int(x[task_key]) == wanted), None)

    if row is None:
        raise SystemExit(f"Task {wanted} not found")

    peptide_id = row["peptide_id"]

    candidates = [
        "charge",
        "net_charge",
        "formal_charge",
        "peptide_charge",
        "total_charge",
    ]

    charge = None
    for c in candidates:
        if c in row and row[c] not in ("", None):
            try:
                charge = int(round(float(row[c])))
                break
            except ValueError:
                pass

    if charge is None:
        raise SystemExit(
            "Could not determine charge. Available columns: "
            + ", ".join(row.keys())
        )

    print("PEPTIDE_ID=" + shlex.quote(peptide_id))
    print("CHARGE=" + shlex.quote(str(charge)))
PY
)"

SRC="${PROJECT}/data/qm/msa_free/xtb/gfn2_alpb_water/${PEPTIDE_ID}/input.xyz"
OUT="${PROJECT}/data/qm/msa_free/xtb_orca_native/recovery_test/${PEPTIDE_ID}"

[[ -s "$SRC" ]] || {
    echo "ERROR: missing input.xyz: $SRC"
    exit 1
}

mkdir -p "$OUT"
cd "$OUT"

cp "$SRC" input.xyz
rm -f _ORCA_XTB_COMPLETE orca.*

cat > orca.inp <<EOF2
! Native-GFN2-xTB ALPB(Water) L-Opt

%pal
  nprocs ${SLURM_NTASKS}
end

* xyzfile ${CHARGE} 1 input.xyz
EOF2

echo "Peptide: ${PEPTIDE_ID}"
echo "Charge: ${CHARGE}"
echo "Atoms: $(head -1 input.xyz)"
echo "Start: $(date)"

set +e
"$ORCA" orca.inp > orca.out 2> orca.err
RC=$?
set -e

echo "$RC" > exit_code.txt

if [[ "$RC" -ne 0 ]]; then
    echo "ERROR: ORCA exit code $RC"
    exit "$RC"
fi

if ! grep -q "ORCA TERMINATED NORMALLY" orca.out; then
    echo "ERROR: ORCA did not terminate normally"
    exit 1
fi

if [[ ! -s orca.xyz ]]; then
    echo "ERROR: optimized orca.xyz missing"
    exit 1
fi

touch _ORCA_XTB_COMPLETE

echo "Finished: $(date)"
echo "SUCCESS: ${PEPTIDE_ID}"
