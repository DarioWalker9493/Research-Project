#!/bin/bash

set -euo pipefail

sbatch \
  --partition=pshort_el8 \
  --time=02:00:00 \
  --mem=64G \
  --array=9 \
  src/qm/xTB_DFT_test/scripts/submit_orca_array.sh
