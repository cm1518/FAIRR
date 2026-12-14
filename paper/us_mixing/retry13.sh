#!/bin/bash
#$ -N fair_mix_retry
#$ -q long
#$ -pe smp 8
#$ -l h_rt=24:00:00
#$ -l h=!d32cepyc229*
#$ -t 13-13:1
#$ -cwd
#$ -j y
#$ -o logs
# Replacement for the interrupted oil ladder only. The task ID fixes the
# seed and ladder. The new job ID gives it an independent output directory.
set -eo pipefail
[[ $SGE_TASK_ID == 13 && $NSLOTS == 8 && ! -e runs/1947132/13/complete.rds ]]
source paper/us_mixing/worker.sh heated
