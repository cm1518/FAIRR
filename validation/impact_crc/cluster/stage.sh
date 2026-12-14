#!/bin/bash
# Freeze a fresh cluster tree. The native sampler and scientific files have their
# own checksum so publication fixes can be finalized before the first pilot.
set -euo pipefail
stage=${1:?supply a new local staging directory}
study=validation/impact_crc
science=(DESCRIPTION R/{factorfair,fair-impact,fair-fit,fair-proxy,fair-proxy-moment,RcppExports}.R
  src/{RcppExports.cpp,factorfair.cpp,factorimpact.h,factorshocks.h,factorparameters.h,factorblocks.h,factorellipse.h,factortempering.h} validation/factor_fair/mc_design.R
  validation/large_panel_crc/{score.R,design.R,cluster/memory_sample.sh}
  "$study"/{check_design,design,run}.R "$study"/cluster/{package.R,build.sh,pilot.sge,worker.sh,plan.R})
publication=("$study"/{reduce,verify,report,pilot}.R
  "$study"/cluster/{controller.sh,launch.sh,reduce.sh,pilot_report.sh,dispatch_login.sh,wait_dispatch.sh})
mkdir "$stage"
mkdir "$stage/logs"
for f in "${science[@]}" "${publication[@]}"; do
  mkdir -p "$stage/$(dirname "$f")"
  cp "$f" "$stage/$f"
done
(cd "$stage" && shasum -a 256 "${science[@]}" > campaign.sha256)
(cd "$stage" && shasum -a 256 "${publication[@]}" > publication.sha256)
