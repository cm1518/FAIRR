#!/bin/bash
#$ -N fair_mix_check
#$ -q long
#$ -pe smp 4
#$ -l h_rt=00:45:00
#$ -cwd
#$ -j y
#$ -o logs
set -eo pipefail
source paper/us_mixing/env.sh
mkdir runtime
mkdir runtime/build "$R_LIBS_USER"
cache=/users/cmatthes/FAIRR_square_crc_20261213/runtime/lib
for pkg in "$cache"/*; do
  case "$(basename "$pkg")" in FAIRR|00LOCK*) continue;; esac
  cp -a "$pkg" "$R_LIBS_USER/"
done
Rscript --vanilla validation/impact_crc/cluster/package.R runtime/build/FAIRR
R CMD INSTALL --preclean --no-multiarch --library="$R_LIBS_USER" runtime/build/FAIRR >runtime/install.log 2>&1 || { tail -30 runtime/install.log; exit 1; }
Rscript --vanilla -e 'stopifnot(dirname(find.package("FAIRR"))==normalizePath(Sys.getenv("R_LIBS_USER"))); library(FAIRR); library(posterior); sessionInfo()' > runtime/environment.txt
(cd paper && bash us_mixing/compile.sh ../runtime) >runtime/compile.log 2>&1 || { tail -30 runtime/compile.log; exit 1; }
for f in tests/*.R; do
  echo "Testing $f"
  Rscript --vanilla "$f"
done
(cd paper && Rscript --vanilla us_mixing/test.R ../runtime ../input.rds "$NSLOTS")
sha256sum runtime/lib/FAIRR/libs/FAIRR.so runtime/monitor.so runtime/environment.txt campaign.sha256 > runtime/build.sha256
echo "$JOB_ID" > runtime/TESTED
cat runtime/build.sha256
