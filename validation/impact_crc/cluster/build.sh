#!/bin/bash
#$ -N fair_i_build
#$ -q long
#$ -pe smp 4
#$ -l h_rt=01:30:00
#$ -cwd
#$ -j y
#$ -o logs
set -eo pipefail
module load R/4.5.2/gcc/11.5.0
set -u
cache=${1:-/users/cmatthes/FAIRR_large_panel_crc_20261210/runtime/lib}
export R_LIBS_USER="$PWD/runtime/lib"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
mkdir -p runtime/build "$R_LIBS_USER"
# Copy dependency packages once. The old study is only read, and its FAIRR
# binary cannot enter the new package search path.
for pkg in "$cache"/*; do
  name=$(basename "$pkg")
  if [[ $name != FAIRR && $name != 00LOCK* && ! -e "$R_LIBS_USER/$name" ]]; then cp -a "$pkg" "$R_LIBS_USER/"; fi
done
sha256sum --check campaign.sha256
Rscript --vanilla validation/impact_crc/cluster/package.R runtime/build/FAIRR
R CMD INSTALL --preclean --no-multiarch --library="$R_LIBS_USER" runtime/build/FAIRR
Rscript --vanilla validation/impact_crc/check_design.R
Rscript --vanilla -e 'stopifnot(dirname(find.package("FAIRR"))==normalizePath(Sys.getenv("R_LIBS_USER")),"fair_impact" %in% getNamespaceExports("FAIRR")); library(FAIRR); sessionInfo()' > runtime/environment.txt
Rscript --vanilla -e 'source("validation/impact_crc/run.R"); for(c in c(1L,3L,5L,12L)) impact_run("pilot",c,99L,40L,sprintf("runtime/preflight/%d.rds",c),8L,30L,1L,5L)'
sha256sum "$R_LIBS_USER/FAIRR/libs/FAIRR.so" > runtime/native.sha256
touch runtime/BUILD_OK
