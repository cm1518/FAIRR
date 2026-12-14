#!/bin/bash
# From a tested checkout. Only the transformed U.S. panel from the length
# experiment is transferred. Refuse a different set of dates, scales or seeds.
set -euo pipefail
umask 077
stage=$1
mkdir "$stage"
mkdir "$stage/logs"
for f in DESCRIPTION R/{factorfair,fair-impact,fair-fit,fair-proxy,fair-proxy-moment,RcppExports}.R \
    src/{RcppExports.cpp,factorfair.cpp,factorimpact.h,factorshocks.h,factorparameters.h,factorblocks.h,factorellipse.h,factortempering.h} \
    tests/factor*.R tests/proxy-factor.R validation/impact_crc/cluster/package.R \
    paper/code/{panel,extract}.R paper/us_crc/design.R \
    paper/us_mixing/{arms.R,run.R,monitor.cpp,compile.sh,env.sh,build.sh,test.R,pilot.sh,pilot.R,plan.R,plan.sh,worker.R,cold.sh,heated.sh,worker.sh}; do
  mkdir -p "$stage/$(dirname "$f")"
  cp "$f" "$stage/$f"
done
cp "${2:-paper/cache/us-stage/input.rds}" "$stage/input.rds"
grep '  input.rds$' paper/us_crc/records/campaign.sha256 > "$stage/input.sha256"
(cd "$stage" && shasum -a 256 -c input.sha256 &&
  LC_ALL=C find DESCRIPTION R src tests validation paper input.sha256 input.rds -type f -print0 |
  LC_ALL=C sort -z | xargs -0 shasum -a 256 > campaign.sha256 && shasum -a 256 -c campaign.sha256)
