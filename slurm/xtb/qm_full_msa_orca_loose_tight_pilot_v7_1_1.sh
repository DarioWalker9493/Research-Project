#!/usr/bin/env bash
#SBATCH --job-name=fullmsa_v7111_opt_pilot
#SBATCH --partition=pibu_el8
#SBATCH --nodes=1
#SBATCH --ntasks=16
#SBATCH --cpus-per-task=1
#SBATCH --mem=128G
#SBATCH --time=12:00:00
#SBATCH --output=logs/qm/production/fullmsa_v7111_opt_%j.out
#SBATCH --error=logs/qm/production/fullmsa_v7111_opt_%j.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=dario.walker@students.unibe.ch

set -euo pipefail
cd /data/users/dwalker/Research-Project

PY=/data/users/dwalker/conda-envs/research-project/bin/python
QC=src/qm/xTB_DFT_production/scripts/qc_full_msa_fire_pilot_v7_1_1.py
ORCA_DIR=/data/users/dwalker/software/orca/orca_6_1_1_linux_x86-64_shared_openmpi418_nodmrg
MPI_DIR=/data/users/dwalker/software/openmpi/4.1.8

export PATH="$MPI_DIR/bin:$PATH"
export LD_LIBRARY_PATH="$MPI_DIR/lib:${LD_LIBRARY_PATH:-}"
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1

CASE=fullmsa_0142
ROOT=$(pwd)

FIRE="$ROOT/data/qm/full_msa/orca_native/gfnff_pilot_v7_1_1/$CASE/B_fire_alpb/job_21902071_4"
SP="$ROOT/data/qm/full_msa/orca_native/gfnff_fire_orca_sp_pilot_v7_1_1/job_21902081_1/$CASE"

# Verify both completed pilots and their frozen output checksums.
[[ $(cat "$FIRE/pilot_status.txt") == GFNFF_TECHNICAL_PASS_QC_PENDING ]]
[[ $(cat "$SP/pilot_status.txt") == ORCA_SP_PASS_CHEMISTRY_QC_PENDING ]]

(cd "$FIRE" && sha256sum -c checksums.sha256)
(cd "$SP" && sha256sum -c checksums.sha256)

# The ORCA single-point must correspond to this exact FIRE geometry.
cmp -s "$FIRE/xtbopt.xyz" "$SP/input.xyz"

# Mandatory geometry QC before optimization.
"$PY" "$QC" --case "$CASE" --xyz "$FIRE/xtbopt.xyz"

read -r CHARGE MULT < <("$PY" - <<'PY'
import csv

with open(
    "artifacts/qm_full_msa/full_msa_xtb_candidate_manifest_v1.csv"
) as f:
    matches = [
        r for r in csv.DictReader(f)
        if r["xtb_case_id"] == "fullmsa_0142"
    ]

assert len(matches) == 1
print(matches[0]["charge"], matches[0]["multiplicity"])
PY
)

OUT="$ROOT/data/qm/full_msa/orca_native/loose_tight_pilot_v7_1_1/$CASE/job_${SLURM_JOB_ID}"

mkdir -p "$(dirname "$OUT")"
mkdir "$OUT"

{
    echo "case=$CASE"
    echo "fire_geometry=$FIRE/xtbopt.xyz"
    echo "fire_sha256=$(sha256sum "$FIRE/xtbopt.xyz" | cut -d' ' -f1)"
    echo "sp_wave=$SP/orca.xtbw"
    echo "sp_wave_sha256=$(sha256sum "$SP/orca.xtbw" | cut -d' ' -f1)"
    echo "qc_script_sha256=$(sha256sum "$ROOT/$QC" | cut -d' ' -f1)"
    echo "mpi_ranks=16"
    echo "chemistry_release=NO"
} > "$OUT/provenance.txt"

run_stage() {
    local STAGE=$1
    local START_XYZ=$2
    local OPT=$3
    local LIMIT=$4
    local MAXITER=$5
    local WAVE=${6:-}

    local DIR="$OUT/$STAGE"
    mkdir "$DIR"

    cp "$START_XYZ" "$DIR/input.xyz"

    if [[ -n "$WAVE" ]]; then
        cp "$WAVE" "$DIR/orca.xtbw"
    fi

    cat > "$DIR/orca.inp" <<EOF
! Native-GFN2-xTB ALPB(Water) ${OPT}
%maxcore 5500
%pal
  nprocs 16
end
%scf
  SmearTemp 300
  MaxIter 250
end
%geom
  MaxIter ${MAXITER}
end
* xyzfile ${CHARGE} ${MULT} input.xyz
EOF

    echo "START $STAGE $(date -Is)" | tee -a "$OUT/progress.txt"

    (
        cd "$DIR"

        set +e
        timeout --signal=TERM --kill-after=20s "$LIMIT" \
            "$ORCA_DIR/orca" orca.inp \
            >orca.out 2>orca.err
        RC=$?
        set -e

        echo "$RC" >exit_code.txt

        if [[ "$RC" -ne 0 ]] \
            || ! grep -q "ORCA TERMINATED NORMALLY" orca.out \
            || grep -q "SCF NOT CONVERGED" orca.out \
            || ! grep -q "OPTIMIZATION HAS CONVERGED" orca.out \
            || [[ ! -s orca.xyz ]]; then

            echo "FAILED_OR_INCOMPLETE" >stage_status.txt
            echo "STAGE_FAILED $STAGE EXIT=$RC"
            tail -n 25 orca.out
            exit 2
        fi

        sha256sum input.xyz orca.inp orca.xyz \
            >checksums.sha256

        echo "OPT_TECHNICAL_PASS_QC_PENDING" \
            >stage_status.txt
    )

    # Check covalent geometry, disulfides, chirality and contacts.
    "$PY" "$QC" --case "$CASE" --xyz "$DIR/orca.xyz"

    echo "QC_PASS $STAGE $(date -Is)" \
        | tee -a "$OUT/progress.txt"
}

# Stage 1: LooseOpt, reusing the completed 300 K SP restart.
run_stage \
    looseopt_300K \
    "$FIRE/xtbopt.xyz" \
    LooseOpt \
    14400s \
    700 \
    "$SP/orca.xtbw"

# Stage 2: TightOpt from the converged LooseOpt geometry.
# A changed geometry is initialized without carrying over
# an incompatible electronic restart.
run_stage \
    tightopt_300K \
    "$OUT/looseopt_300K/orca.xyz" \
    TightOpt \
    25200s \
    1400

echo "LOOSE_TIGHT_TECHNICAL_QC_PILOT_PASS_FINAL_INDEPENDENT_QC_PENDING" \
    | tee "$OUT/pilot_status.txt"
