#!/bin/bash
# Run once from the isolated CRC directory on a login host.
set -euo pipefail
case $(hostname -s) in crcfe*) ;; *) echo "CRC login host required" >&2; exit 65;; esac
build=$1
[[ $build =~ ^[0-9]+$ && $(cat runtime/SQUARE_OK) == "$build" ]]
for f in campaign.sha256 runtime/native.sha256 runtime/pilot.sha256; do sha256sum --status -c "$f"; done
study=validation/square_crc
mkdir launch
submitted=$(date -u +%FT%TZ)
deadline=$(date -ud "$submitted +72 hours" +%FT%TZ)
qsub -terse -N fair_sq_pilot -q long -cwd -j y -o logs -pe smp 4 -l h_rt=01:05:00 \
  -t 1-32 -tc 16 "$study/worker.sh" pilot "$deadline" > launch/pilot.receipt
pilot=$(cut -d. -f1 < launch/pilot.receipt)
[[ $pilot =~ ^[0-9]+$ ]]
qsub -terse -hold_jid "$pilot" "$study/calibrate.sh" > launch/controller.receipt
controller=$(cut -d. -f1 < launch/controller.receipt)
[[ $controller =~ ^[0-9]+$ ]]
printf 'build\tpilot\tcontroller\tfirst_submission_utc\tdeadline_utc\n%s\t%s\t%s\t%s\t%s\n' \
  "$build" "$pilot" "$controller" "$submitted" "$deadline" > launch/jobs.tsv
cat launch/jobs.tsv
# Only queue polling and submission on the login host.
nohup bash "$study/wait_dispatch.sh" "$PWD" </dev/null > launch/dispatch.log 2>&1 &
echo "$!" > launch/dispatch.pid
