#!/bin/bash
# Submit only from a CRC login host after the build and all 12 checks pass.
set -euo pipefail
case $(hostname -s) in crcfe*) ;; *) exit 65;; esac
build=${1:?supply the verified build job ID}
[[ $build =~ ^[0-9]+$ && $(cat runtime/JOINT_OK) == "$build" ]]
for f in campaign.sha256 publication.sha256 runtime/native.sha256 plans/production.sha256; do
  sha256sum --status -c "$f"
done
start=$(head -1 plans/window)
deadline=$(tail -1 plans/window)
hours=$(awk -F, 'NR==2 {print $13}' plans/budget.csv)
# Ensure that the complete plan plus the queue/collection reserve still fits.
remaining=$(( $(date -ud "$deadline" +%s) - $(date +%s) ))
awk -v left="$remaining" -v hours="$hours" 'BEGIN {exit !(hours>0 && left>=(hours+12)*3600)}'
tasks=$(awk 'END {print NR-1}' plans/production.tsv)
[[ $tasks == 276 && ! -e plans/jobs.tsv && ! -e runs/report ]]
# A new directory protects against duplicate dispatch after a dropped SSH session.
mkdir launch
submitted=$(date -u +%FT%TZ)
qsub -terse -N fair_j_main -q long -cwd -j y -o logs -pe smp 4 -l h_rt=03:00:00 \
  -t "1-$tasks" -tc 16 validation/impact_crc/cluster/worker.sh report "$deadline" joint > launch/production.receipt
production=$(cut -d. -f1 < launch/production.receipt)
[[ $production =~ ^[0-9]+$ ]]
qsub -terse -N fair_j_reduce -hold_jid "$production" validation/impact_crc/cluster/reduce.sh \
  "$production" "$deadline" joint > launch/reducer.receipt
reducer=$(cut -d. -f1 < launch/reducer.receipt)
[[ $reducer =~ ^[0-9]+$ ]]
printf 'pilot\tbuild\tproduction\treducer\tfirst_submission_utc\tproduction_submission_utc\tdeadline_utc\n' > plans/jobs.tsv.part
printf '1926803\t%s\t%s\t%s\t%s\t%s\t%s\n' "$build" "$production" "$reducer" "$start" "$submitted" "$deadline" >> plans/jobs.tsv.part
mv plans/jobs.tsv.part plans/jobs.tsv
cat plans/jobs.tsv
