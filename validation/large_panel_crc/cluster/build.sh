#!/bin/bash
#$ -N fair_lp_build
#$ -q long
#$ -pe smp 4
#$ -cwd
#$ -j y
#$ -o logs
set -eo pipefail
module load R/4.5.2/gcc/11.5.0
set -u
export R_LIBS_USER="$PWD/runtime/lib"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
mkdir -p "$R_LIBS_USER" runtime/build
Rscript --vanilla -e 'repo <- paste0("file://",normalizePath("runtime/cran")); install.packages(c("Rcpp","RcppEigen","posterior"),repos=repo,lib=Sys.getenv("R_LIBS_USER"),type="source",Ncpus=as.integer(Sys.getenv("NSLOTS","1"))); stopifnot(all(vapply(c("Rcpp","RcppEigen","posterior"),requireNamespace,logical(1),quietly=TRUE)))'
Rscript --vanilla validation/large_panel_crc/cluster/package.R runtime/build/FAIRR
R CMD INSTALL --preclean --no-multiarch --library="$R_LIBS_USER" runtime/build/FAIRR
for test in tests/factorfair.R tests/factorfair-api.R tests/proxy-factor.R; do
  Rscript --vanilla "$test"
done
Rscript --vanilla -e 'print(sessionInfo()); print(installed.packages(lib.loc=Sys.getenv("R_LIBS_USER"))[,c("Package","Version")]); stopifnot("factorfair" %in% getNamespaceExports("FAIRR"))' > runtime/environment.txt
sha256sum R/factorfair.R R/fair-fit.R R/fair-impact.R R/fair-proxy.R R/fair-proxy-moment.R R/RcppExports.R src/factorfair.cpp src/factorimpact.h src/factorshocks.h src/factorparameters.h src/factorblocks.h src/factorellipse.h src/factortempering.h src/RcppExports.cpp "$R_LIBS_USER/FAIRR/libs/FAIRR.so" > runtime/source.sha256
touch runtime/BUILD_OK
