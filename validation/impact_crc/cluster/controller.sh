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
pilot=$1; submitted=$2
export R_LIBS_USER="$PWD/runtime/lib"
test -f runtime/BUILD_OK
sha256sum --status -c campaign.sha256
sha256sum --status -c publication.sha256
sha256sum --status -c runtime/native.sha256
mkdir -p plans
mkdir plans/dispatch
Rscript --vanilla validation/impact_crc/cluster/plan.R "$PWD" "$pilot" "$submitted"
sha256sum plans/{production.tsv,budget.csv,selected.csv,pilots.csv,source.rds} > plans/production.sha256
# CRC compute nodes cannot call qsub. Publish the plan after its checksums
# exist; the submit host handles the production array and dependent reducer.
printf '%s\n' "$JOB_ID" > plans/calibration-complete.part
mv plans/calibration-complete.part plans/calibration-complete
