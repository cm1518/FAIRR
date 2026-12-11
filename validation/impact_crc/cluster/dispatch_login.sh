#!/bin/bash
# Submit through the CRC login host. The calibration job runs on a compute
# host; its generated plan and any failed submission receipt remain archived.
set -eo pipefail
module load R/4.5.2/gcc/11.5.0
set -u
cd "${1:?supply the remote experiment root}"
read -r pilot controller first submitted deadline < <(tail -n 1 launch/jobs.tsv)
case $(hostname -s) in crcfe*) ;; *) echo "CRC login host required" >&2; exit 65;; esac
test -f runtime/BUILD_OK
sha256sum --status -c campaign.sha256
sha256sum --status -c publication.sha256
sha256sum --status -c runtime/native.sha256
test ! -e plans/jobs.tsv
test ! -s plans/dispatch/production.receipt
test ! -s plans/dispatch/reducer.receipt
test ! -e runs/report
if [[ -e plans/dispatch/production.receipt ]]; then
  # A scheduler denial certifies that this particular attempt never started.
  # Any other ambiguous receipt needs explicit inspection before a retry.
  grep -q 'no submit host' "logs/fair_i_plan.o$controller" || exit 73
else
  [[ -f plans/calibration-complete && $(cat plans/calibration-complete) == "$controller" ]]
fi
sha256sum --status -c plans/production.sha256
mkdir dispatch-login
if [[ -d plans ]]; then mv plans "dispatch-login/original-plan"; fi
export R_LIBS_USER="$PWD/runtime/lib" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
mkdir -p plans/dispatch
Rscript --vanilla validation/impact_crc/cluster/plan.R "$PWD" "$pilot" "$submitted"
sha256sum plans/{production.tsv,budget.csv,selected.csv,pilots.csv,source.rds} > plans/production.sha256
tasks=$(awk 'END {print NR-1}' plans/production.tsv)
seconds=$(awk 'NR>1 && $5>max {max=$5} END{print int(max+120)}' plans/production.tsv)
wall=$(printf '%02d:%02d:%02d' "$((seconds/3600))" "$((seconds%3600/60))" "$((seconds%60))")
start=$(date -u +%FT%TZ)
qsub -terse -N fair_i_main -q long -cwd -j y -o logs -pe smp 4 -l "h_rt=$wall" -t "1-$tasks" -tc 16 validation/impact_crc/cluster/worker.sh report "$deadline" > plans/dispatch/production.receipt
production=$(cut -d. -f1 < plans/dispatch/production.receipt)
[[ $production =~ ^[0-9]+$ ]]
qsub -terse -hold_jid "$production" validation/impact_crc/cluster/reduce.sh "$production" "$deadline" > plans/dispatch/reducer.receipt
reducer=$(cut -d. -f1 < plans/dispatch/reducer.receipt)
[[ $reducer =~ ^[0-9]+$ ]]
printf 'pilot\tcontroller\tproduction\treducer\tfirst_submission_utc\tproduction_submission_utc\tdeadline_utc\n' > plans/jobs.tsv.part
printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$pilot" "$controller" "$production" "$reducer" "$submitted" "$start" "$deadline" >> plans/jobs.tsv.part
mv plans/jobs.tsv.part plans/jobs.tsv
printf 'submission_host\tcalibration_job\tproduction\treducer\tsubmitted_utc\n%s\t%s\t%s\t%s\t%s\n' "$(hostname)" "$controller" "$production" "$reducer" "$start" > dispatch-login/receipt.tsv
cat plans/jobs.tsv
