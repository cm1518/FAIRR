#!/bin/bash
#$ -N fair_mix_plan
#$ -q long
#$ -l h_rt=00:15:00
#$ -cwd
#$ -j y
#$ -o logs
set -eo pipefail
source paper/us_mixing/env.sh
test -s runtime/TESTED
mkdir plans
pilots=(pilot/*)
[[ ${#pilots[@]} == 1 ]]
for k in {1..8}; do (cd "${pilots[0]}/$k" && sha256sum --status -c pilot.sha256); done
(cd paper && Rscript --vanilla us_mixing/plan.R "../${pilots[0]}" ../plans)
sha256sum plans/{plan.rds,selection.csv,timings.csv,edges.csv} runtime/build.sha256 > plans/plan.sha256
echo "$JOB_ID" > plans/READY
