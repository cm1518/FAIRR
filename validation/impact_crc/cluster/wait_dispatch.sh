#!/bin/bash
# Poll the compute-node planning marker from the host allowed to submit jobs.
set -euo pipefail
cd "${1:?supply the remote experiment root}"
read -r pilot controller first submitted deadline < <(tail -n 1 launch/jobs.tsv)
limit=$(date -ud "$deadline" +%s)
while [[ ! -s plans/calibration-complete ]]; do
  (( $(date +%s) < limit )) || exit 75
  if ! detail=$(qstat -j "$controller" 2>&1) && [[ $detail == *"do not exist"* ]]; then
    # A just-completed job's marker may take one NFS metadata cycle to appear.
    sleep 10
    [[ -s plans/calibration-complete ]] || { echo "Calibration job $controller exited before publication" >&2; exit 75; }
  else
    sleep 30
  fi
done
[[ $(cat plans/calibration-complete) == "$controller" ]]
exec bash validation/impact_crc/cluster/dispatch_login.sh "$PWD"
