#!/bin/bash
#$ -N fair_mix_pilot
#$ -q long
#$ -pe smp 8
#$ -l h_rt=01:30:00
#$ -t 1-8
#$ -tc 8
#$ -cwd
#$ -j y
#$ -o logs
set -eo pipefail
source paper/us_mixing/env.sh
[[ $NSLOTS == 8 && -s runtime/TESTED ]]
dest="pilot/$JOB_ID/$SGE_TASK_ID"
mkdir -p "pilot/$JOB_ID"
mkdir "$dest"
(cd paper && Rscript --vanilla us_mixing/pilot.R ../runtime ../input.rds "$SGE_TASK_ID" "$NSLOTS" "../$dest")
(cd "$dest" && sha256sum steps.rds timings.csv edges.csv > pilot.sha256)
