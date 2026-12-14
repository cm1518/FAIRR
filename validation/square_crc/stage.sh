#!/bin/bash
# Run once from the root of a tested checkout, with a fresh staging path.
set -euo pipefail
stage=$1
study=validation/square_crc
mkdir "$stage"
mkdir "$stage/logs"
shopt -s nullglob
for file in DESCRIPTION R/{factorfair,fair-impact,fair-fit,fair-proxy,fair-proxy-moment,RcppExports}.R \
  src/{RcppExports.cpp,factorfair.cpp,factorimpact.h,factorshocks.h,factorparameters.h,factorblocks.h,factorellipse.h,factortempering.h} \
  tests/factor-joint-*.R tests/factor-blocks.R tests/factor-square*.R \
  validation/factor_fair/mc_design.R validation/large_panel_crc/{design.R,cluster/memory_sample.sh} \
  validation/impact_crc/cluster/package.R "$study"/*.{R,sh}; do
  mkdir -p "$stage/$(dirname "$file")"
  cp "$file" "$stage/$file"
done
(cd "$stage" && LC_ALL=C find DESCRIPTION R src tests validation -type f -print0 | \
  LC_ALL=C sort -z | xargs -0 shasum -a 256 > campaign.sha256)
