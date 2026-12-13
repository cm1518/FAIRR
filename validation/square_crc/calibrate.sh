#!/bin/bash
#$ -N fair_sq_plan
#$ -q long
#$ -l h_rt=00:20:00
#$ -cwd
#$ -j y
#$ -o logs
set -eo pipefail
module load R/4.5.2/gcc/11.5.0
set -u
export R_LIBS_USER="$PWD/runtime/lib" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for f in campaign.sha256 runtime/native.sha256 runtime/pilot.sha256; do sha256sum --status -c "$f"; done
Rscript --vanilla validation/square_crc/plan.R report
sha256sum plans/{production.tsv,budget.csv,pilots.csv,selected.csv,source.rds} launch/jobs.tsv > plans/production.sha256
echo "$JOB_ID" > plans/READY
