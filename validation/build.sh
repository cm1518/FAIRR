#!/bin/sh
# Build the audited Git revision without using its checked-in native binaries.
set -eu
revision=175988e5ecc294ffa3c088933a9c8a9a962af696
repo=$(git -C "$(dirname "$0")" rev-parse --show-toplevel)
build_home=${FAIRR_VALIDATION_HOME:-${TMPDIR:-/tmp}/fairr-audit-175988e}
mkdir -p "$build_home/lib"
build_home=$(cd "$build_home" && pwd)
stage=$(mktemp -d "$build_home/source.XXXXXX")
export R_LIBS_USER="$build_home/lib"
export MAKEFLAGS=${MAKEFLAGS:--j2}
git -C "$repo" archive --output="$stage/package.tar" "$revision"
tar -xf "$stage/package.tar" -C "$stage" && rm "$stage/package.tar"

Rscript --vanilla -e '
  desc <- read.dcf(commandArgs(TRUE)[1])
  fields <- desc[1L, c("Imports", "LinkingTo")]
  needed <- trimws(sub(" *[(].*$", "", unlist(strsplit(fields, ","))))
  usable <- function(p) requireNamespace(p, quietly = TRUE)
  missing <- unique(needed[!vapply(needed, usable, logical(1))])
  if (length(missing)) {
    type <- if (.Platform$pkgType == "source") "source" else "binary"
    install.packages(missing, lib = Sys.getenv("R_LIBS_USER"), type = type,
                     repos = "https://cloud.r-project.org")
  }
  stopifnot(all(vapply(needed, usable, logical(1))))
' "$stage/DESCRIPTION"
R CMD INSTALL --preclean --library="$R_LIBS_USER" "$stage"
Rscript --vanilla -e 'library(FAIRR); stopifnot(setequal(names(FAIRR:::stanmodels), c("FAIRone", "FAIRtwo")))'
echo "Use R_LIBS_USER=$R_LIBS_USER for the validation scripts."
