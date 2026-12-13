#!/bin/bash
#$ -N fair_sq_build
#$ -q long
#$ -pe smp 4
#$ -l h_rt=01:30:00
#$ -cwd
#$ -j y
#$ -o logs
set -eo pipefail
module load R/4.5.2/gcc/11.5.0
set -u
export R_LIBS_USER="$PWD/runtime/lib" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
sha256sum --status -c campaign.sha256
cache=/users/cmatthes/FAIRR_impact_crc_20261210_stage02/runtime/lib
mkdir runtime
mkdir runtime/build "$R_LIBS_USER"
for pkg in "$cache"/*; do
  case "$(basename "$pkg")" in FAIRR|00LOCK*) continue;; esac
  cp -a "$pkg" "$R_LIBS_USER/"
done
Rscript --vanilla validation/impact_crc/cluster/package.R runtime/build/FAIRR
R CMD INSTALL --preclean --no-multiarch --library="$R_LIBS_USER" runtime/build/FAIRR
Rscript --vanilla -e 'stopifnot(dirname(find.package("FAIRR"))==normalizePath(Sys.getenv("R_LIBS_USER"))); library(FAIRR); sessionInfo()' > runtime/environment.txt
sha256sum "$R_LIBS_USER/FAIRR/libs/FAIRR.so" > runtime/native.sha256
for f in tests/*.R; do
  echo "Checking $f"
  Rscript --vanilla "$f"
done
Rscript --vanilla validation/square_crc/check.R fits
Rscript --vanilla validation/square_crc/plan.R pilot
sha256sum runtime/pilot.tsv runtime/native.sha256 campaign.sha256 > runtime/pilot.sha256
echo "$JOB_ID" > runtime/SQUARE_OK
