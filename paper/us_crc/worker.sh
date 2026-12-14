#!/bin/bash
#$ -N fair_us_len
#$ -q long
#$ -l h_rt=14:00:00
#$ -t 1-16
#$ -tc 16
#$ -cwd
#$ -j y
#$ -o logs
set -eo pipefail
umask 077
source paper/us_crc/env.sh
[[ $NSLOTS == 1 && -s runtime/TESTED ]]
sha256sum --status -c runtime/build.sha256
cd paper
dest="../runs/$JOB_ID/$SGE_TASK_ID"
mkdir -p "../runs/$JOB_ID"
test ! -e "$dest"
/usr/bin/time -v Rscript --vanilla us_crc/worker.R ../runtime ../input.rds "$JOB_ID" "$SGE_TASK_ID" "$dest"
test -s "$dest/complete.rds"
(cd "$dest" && sha256sum block-*.rds setup.rds complete.rds > diagnostic.sha256.part && mv diagnostic.sha256.part diagnostic.sha256)
