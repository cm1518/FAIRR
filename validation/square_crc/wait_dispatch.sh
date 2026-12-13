#!/bin/bash
set -euo pipefail
cd "$1"
read -r build pilot controller start deadline < <(tail -1 launch/jobs.tsv)
limit=$(date -ud "$deadline" +%s)
while [[ ! -s plans/READY ]]; do
  (( $(date +%s) < limit )) || exit 75
  if ! detail=$(qstat -j "$controller" 2>&1) && [[ $detail == *"do not exist"* ]]; then
    sleep 15
    [[ -s plans/READY ]] || { echo "Calibration job $controller did not publish a plan" >&2; exit 75; }
  else
    sleep 30
  fi
done
exec bash validation/square_crc/dispatch.sh
