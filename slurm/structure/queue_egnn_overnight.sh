#!/usr/bin/env bash
# Queue four EGNN experiments safely after an EXISTING pilot SLURM job.
# Run from repo root: bash slurm/structure/queue_egnn_overnight.sh PILOT_JOB_ID
set -euo pipefail
: "${1:?Usage: bash slurm/structure/queue_egnn_overnight.sh PILOT_JOB_ID}"
PILOT_ID="$1"
if [[ ! "$PILOT_ID" =~ ^[0-9]+$ ]]; then
  echo "Expected numeric pilot job ID, got: $PILOT_ID" >&2; exit 2
fi
if [[ ! -f src/structure/training/train_ca_egnn.py || ! -f src/structure/training/sweep_ca_egnn.py || ! -f slurm/structure/submit_af3_ca_egnn.sh ]]; then
  echo "Missing EGNN scripts. Run from Research-Project root." >&2; exit 2
fi
mkdir -p logs/gnn
if ! squeue -h -j "$PILOT_ID" | grep -q .; then
  echo "Pilot $PILOT_ID not currently pending or running. Inspect sacct before submitting." >&2
  exit 2
fi
if ! squeue -h -j "$PILOT_ID" -o '%j' | grep -q '^af3_ca_egnn$'; then
  echo "Job $PILOT_ID is not named af3_ca_egnn; aborting." >&2
  exit 2
fi

echo "Pilot ${PILOT_ID}: submit dependent jobs (all use afterok)."
SP=$(sbatch --parsable --dependency="afterok:${PILOT_ID}" --time=08:00:00 \
    slurm/structure/submit_af3_ca_egnn.sh full_spatial)
echo "Full spatial: ${SP}"
SQ=$(sbatch --parsable --dependency="afterok:${PILOT_ID}" --time=08:00:00 \
    slurm/structure/submit_af3_ca_egnn.sh full_sequence_only)
echo "Full sequence_only: ${SQ}"
SWP=$(sbatch --parsable --dependency="afterok:${SP}" \
    slurm/structure/submit_af3_ca_egnn_sweep.sh spatial)
echo "Sweep spatial: ${SWP}"
SWQ=$(sbatch --parsable --dependency="afterok:${SQ}" \
    slurm/structure/submit_af3_ca_egnn_sweep.sh sequence_only)
echo "Sweep sequence_only: ${SWQ}"
echo
squeue -u "${USER:-dw18d007}" -o '%18i %22j %2t %11M %30E %R'
echo
printf 'Submitted: pilot=%s, full_spatial=%s, full_sequence_only=%s, sweep_spatial=%s, sweep_sequence_only=%s\n' \
   "$PILOT_ID" "$SP" "$SQ" "$SWP" "$SWQ"
