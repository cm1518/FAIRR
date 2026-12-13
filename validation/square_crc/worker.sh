#!/bin/bash
# Each array task has one set of four chains. Never dispatch nested jobs here.
set -eo pipefail
module load R/4.5.2/gcc/11.5.0
set -u
export R_LIBS_USER="$PWD/runtime/lib" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
stage=$1
deadline=$2
task=$SGE_TASK_ID
[[ $NSLOTS == 4 ]]
for f in campaign.sha256 runtime/native.sha256 runtime/pilot.sha256; do sha256sum --status -c "$f"; done
if [[ $stage == pilot ]]; then
  table=runtime/pilot.tsv
elif [[ $stage == report ]]; then
  sha256sum --status -c plans/production.sha256
  table=plans/production.tsv
else exit 64; fi
row=$(awk -v id="$task" 'NR>1 && $1==id {print; n++} END{if(n!=1)exit 1}' "$table")
read -r id cell rep arm iter allowance <<< "$row"
mkdir -p "runs/$stage/resources"
base="runs/$stage/resources/$JOB_ID.$task"
start=$(date +%s)
remaining=$(( $(date -ud "$deadline" +%s)-start-150 ))
rc=0
if (( remaining < allowance )); then
  rc=75
else
  /usr/bin/time -v -o "$base.time" timeout --kill-after=15s "$allowance" \
    Rscript --vanilla validation/square_crc/run.R "$stage" "$task" &
  fit=$!
  bash validation/large_panel_crc/cluster/memory_sample.sh "$fit" "$base.memory" &
  monitor=$!
  wait "$fit" || rc=$?
  wait "$monitor" || true
fi
printf 'job\ttask\tseconds\texit\thost\n%s\t%s\t%s\t%s\t%s\n' "$JOB_ID" "$task" \
  "$(( $(date +%s)-start ))" "$rc" "$(hostname)" > "$base.tsv.part"
mv "$base.tsv.part" "$base.tsv"
exit "$rc"
