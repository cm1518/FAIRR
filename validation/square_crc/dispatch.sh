#!/bin/bash
# The directory lock and separate receipts protect against duplicate arrays.
set -euo pipefail
case $(hostname -s) in crcfe*) ;; *) echo "CRC login host required" >&2; exit 65;; esac
for f in campaign.sha256 runtime/native.sha256 runtime/pilot.sha256 plans/production.sha256; do
  sha256sum --status -c "$f"
done
read -r build pilot controller start deadline < <(tail -1 launch/jobs.tsv)
[[ $(cat plans/READY) == "$controller" && ! -e plans/jobs.tsv && ! -e runs/report ]]
remaining=$(( $(date -ud "$deadline" +%s)-$(date +%s) ))
awk -F, -v left="$remaining" '
  NR==1 {for(i=1;i<=NF;i++) if($i=="\"compute_hours\"") col=i}
  NR==2 {hours=$col}
  END {exit !(NR==2 && col>0 && hours>0 && left>=(hours+12)*3600)}
' plans/budget.csv
tasks=$(awk 'END {print NR-1}' plans/production.tsv)
(( tasks>0 && tasks%32==0 ))
seconds=$(awk 'NR>1 && $6>m {m=$6} END {print m+150}' plans/production.tsv)
wall=$(printf '%02d:%02d:%02d' "$((seconds/3600))" "$((seconds%3600/60))" "$((seconds%60))")
study=validation/square_crc
mkdir launch/production
submitted=$(date -u +%FT%TZ)
qsub -terse -N fair_sq_main -q long -cwd -j y -o logs -pe smp 4 -l "h_rt=$wall" \
  -t "1-$tasks" -tc 16 "$study/worker.sh" report "$deadline" > launch/production/main.receipt
main=$(cut -d. -f1 < launch/production/main.receipt)
[[ $main =~ ^[0-9]+$ ]]
qsub -terse -hold_jid "$main" "$study/reduce.sh" "$main" > launch/production/reducer.receipt
reducer=$(cut -d. -f1 < launch/production/reducer.receipt)
[[ $reducer =~ ^[0-9]+$ ]]
printf 'build\tpilot\tcontroller\tproduction\treducer\tfirst_submission_utc\tproduction_submission_utc\tdeadline_utc\n' > plans/jobs.tsv.part
printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
  "$build" "$pilot" "$controller" "$main" "$reducer" "$start" "$submitted" "$deadline" >> plans/jobs.tsv.part
mv plans/jobs.tsv.part plans/jobs.tsv
cat plans/jobs.tsv
