#!/bin/bash
# Run in paper/ with FAIRR, Rcpp and RcppEigen on the R library path.
set -euo pipefail
out=$1
mkdir -p "$out"
cppflags=$(Rscript --vanilla -e 'cat(paste0("-I", vapply(c("Rcpp","RcppEigen"), function(pkg) shQuote(system.file("include", package=pkg, mustWork=TRUE)), "")), sep=" ")')
export PKG_CPPFLAGS="-I\"$(cd ../src && pwd)\" $cppflags"
cp us_mixing/monitor.cpp "$out/"
(cd "$out" && R CMD SHLIB --preclean monitor.cpp)
