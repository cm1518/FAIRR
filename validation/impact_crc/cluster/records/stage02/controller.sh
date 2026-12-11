#!/bin/bash
#$ -N fair_i_plan
#$ -q long
#$ -l h_rt=00:20:00
#$ -cwd
#$ -j y
#$ -o logs
set -eo pipefail
module load R/4.5.2/gcc/11.5.0
set -u
pilot=$1; submitted=$2; deadline=$3
export R_LIBS_USER="$PWD/runtime/lib"
test -f runtime/BUILD_OK
sha256sum --status -c campaign.sha256
sha256sum --status -c publication.sha256
sha256sum --status -c runtime/native.sha256
mkdir -p plans
mkdir plans/dispatch
Rscript --vanilla validation/impact_crc/cluster/plan.R "$PWD" "$pilot" "$submitted"
sha256sum plans/{production.tsv,budget.csv,selected.csv,pilots.csv,source.rds} > plans/production.sha256
tasks=$(awk 'END {print NR-1}' plans/production.tsv)
# The whole remaining allocation is enforced by worker.sh. This per-task
# limit also prevents a slow production task from monopolizing four slots.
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
printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$pilot" "$JOB_ID" "$production" "$reducer" "$submitted" "$start" "$deadline" >> plans/jobs.tsv.part
mv plans/jobs.tsv.part plans/jobs.tsv
cat plans/jobs.tsv
