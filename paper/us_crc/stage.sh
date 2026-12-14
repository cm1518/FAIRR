#!/bin/bash
# Run from the repository root with an isolated, fresh destination below paper/cache.
set -euo pipefail
umask 077
stage=$1
mkdir "$stage"
stage=$(cd "$stage" && pwd)
mkdir -p "$stage/logs" "$stage/src" "$stage/paper/code" "$stage/paper/us_crc"
# Reproduce the baseline independently of later sampler changes. Use the
# archived package sources with the same checksums as the CRC installation.
base=56ce62b6d057eb06830d7154dc503f8f4f890728
git archive "$base" src/factorfair.cpp src/factorimpact.h src/factorshocks.h \
  src/factorparameters.h src/factorblocks.h | tar -xf - -C "$stage"
grep -E '  src/factor' validation/square_crc/records/campaign.sha256 |
  (cd "$stage" && shasum -a 256 -c -)
cp validation/square_crc/records/native.sha256 "$stage/"
cp paper/code/{panel,extract}.R "$stage/paper/code/"
cp paper/us_crc/{monitor.cpp,design.R,worker.R,test.R,build.sh,env.sh,worker.sh,compile.sh} "$stage/paper/us_crc/"
(cd paper/cache && shasum -a 256 -c ../data/inputs.sha256)
(cd paper && "${PYTHON:-python3}" code/read_workbook.py && Rscript --vanilla us_crc/prepare.R "$stage/input.rds")
(cd "$stage" && LC_ALL=C find paper src native.sha256 input.rds -type f -print0 | LC_ALL=C sort -z |
   xargs -0 shasum -a 256 > campaign.sha256 && shasum -a 256 -c campaign.sha256)
