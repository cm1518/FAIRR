#!/bin/bash
#$ -N fair_us_check
#$ -q long
#$ -l h_rt=00:45:00
#$ -cwd
#$ -j y
#$ -o logs
set -eo pipefail
umask 077
source paper/us_crc/env.sh
mkdir runtime
cd paper
Rscript --vanilla -e 'stopifnot(dirname(find.package("FAIRR"))==normalizePath(Sys.getenv("R_LIBS_USER"))); library(FAIRR); library(posterior); sessionInfo()' > ../runtime/environment.txt
bash us_crc/compile.sh ../runtime > ../runtime/compile.log 2>&1 || { tail -40 ../runtime/compile.log; exit 1; }
Rscript --vanilla us_crc/test.R ../runtime ../input.rds
Rscript --vanilla us_crc/worker.R ../runtime ../input.rds "$JOB_ID" 1 ../runtime/smoke smoke
cd ..
test -s runtime/smoke/complete.rds
sha256sum runtime/monitor.so runtime/environment.txt campaign.sha256 native.sha256 > runtime/build.sha256
echo "$JOB_ID" > runtime/TESTED
cat runtime/build.sha256
