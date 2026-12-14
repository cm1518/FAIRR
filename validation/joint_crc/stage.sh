#!/bin/bash
# Run from the FAIRR root. Freeze the build, worker, and matched baseline inputs.
set -euo pipefail
stage=${1:?supply a fresh staging path}
old=validation/impact_crc
new=validation/joint_crc
science=(DESCRIPTION R/{factorfair,fair-impact,fair-fit,fair-proxy,fair-proxy-moment,RcppExports}.R
  src/{RcppExports.cpp,factorfair.cpp,factorimpact.h,factorshocks.h,factorparameters.h,factorblocks.h,factorellipse.h,factortempering.h}
  tests/factor-joint-{api,shocks,parameters}.R validation/factor_fair/mc_design.R
  validation/large_panel_crc/{score.R,design.R,cluster/memory_sample.sh}
  "$old"/{check_design,design,run}.R "$old"/cluster/{package.R,build.sh,worker.sh}
  "$old"/results/{jobs.tsv,pilots.csv,selected.csv,production.tsv,status.csv,targets_datasets.csv.gz}
  "$new"/{plan.R,stage.sh,build.sh,launch.sh})
publication=("$old"/{reduce,verify,report}.R "$old"/cluster/reduce.sh "$new"/compare.R)
# Check that the data generator and scores match the completed campaign.
grep -E '  validation/(factor_fair/mc_design|large_panel_crc/(design|score)|impact_crc/design)\.R$' \
  "$old/cluster/records/campaign.sha256" | shasum -a 256 -c -
(cd "$old/results" && shasum -a 256 -c ../cluster/records/report-tables.sha256)
mkdir "$stage"
mkdir "$stage/logs"
for f in "${science[@]}" "${publication[@]}"; do
  mkdir -p "$stage/$(dirname "$f")"
  cp "$f" "$stage/$f"
done
date -u +%FT%TZ > "$stage/budget-start.txt"
(cd "$stage" && shasum -a 256 budget-start.txt "${science[@]}" > campaign.sha256)
(cd "$stage" && shasum -a 256 "${publication[@]}" > publication.sha256)
