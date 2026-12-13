#!/bin/bash
# Called by a Grid Engine array. One index runs one four-chain cell.
set -eo pipefail
module load R/4.5.2/gcc/11.5.0
set -u
stage=$1
deadline=$2
parameter_update=${3:-current}
[[ $parameter_update == current || $parameter_update == joint ]] || exit 64
study=validation/impact_crc
export R_LIBS_USER="$PWD/runtime/lib"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
[[ ${NSLOTS:?} == 4 ]] || exit 65
test -f runtime/BUILD_OK
sha256sum --status --check campaign.sha256
sha256sum --status --check runtime/native.sha256
stop_at=$(date -ud "$deadline" +%s)
start=$(date +%s)
task=${SGE_TASK_ID:?}
job=${JOB_ID:?}
mkdir -p "runs/$stage/resources"
run_fit() {
  local iter=$1 cell=$2 rep=$3 dest=$4 max_seconds=$5
  local base="runs/$stage/resources/$job.$task.$iter"
  local began ended rc=0 estimator sampler
  began=$(date +%s)
  /usr/bin/time -v -o "$base.time" timeout --kill-after=15s "${max_seconds}s" \
    Rscript --vanilla "$study/run.R" "$stage" "$cell" "$rep" "$iter" "$dest" "$parameter_update" &
  estimator=$!
  bash validation/large_panel_crc/cluster/memory_sample.sh "$estimator" "$base.memory" &
  sampler=$!
  wait "$estimator" || rc=$?
  wait "$sampler" || true
  ended=$(date +%s)
  printf 'stage\tjob\ttask\tcell\treplication\titer\tbegin\tend\texit\thost\n' > "$base.tsv.part"
  printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$stage" "$job" "$task" "$cell" "$rep" "$iter" "$began" "$ended" "$rc" "$(hostname)" >> "$base.tsv.part"
  mv "$base.tsv.part" "$base.tsv"
  return "$rc"
}
if [[ $stage == pilot ]]; then
  cell=$task
  # Per-cell pilot spend is capped at 3 hours. A longer tier is attempted
  # only if it is likely to finish before this limit.
  pilot_end=$((start+10800))
  if (( stop_at-43200 < pilot_end )); then pilot_end=$((stop_at-43200)); fi
  for iter in 120000 600000 2400000 4000000; do
    remaining=$((pilot_end-$(date +%s)-30))
    if ((remaining<60)); then break; fi
    if [[ -n ${previous_iter:-} ]] && ((remaining<elapsed*iter*5/(previous_iter*4)+60)); then break; fi
    dest=$(printf 'runs/pilot/cell-%02d/iter-%d.rds' "$cell" "$iter")
    began=$(date +%s)
    rc=0
    run_fit "$iter" "$cell" 1 "$dest" "$remaining" || rc=$?
    if ((rc!=0)); then
      if ((rc==124 || rc==137)) && [[ -n ${previous_iter:-} ]]; then break; fi
      exit "$rc"
    fi
    if Rscript --vanilla -e 'quit(status=if(isTRUE(readRDS(commandArgs(TRUE)[1])$status$passed)) 0L else 1L)' "$dest"; then break; fi
    previous_iter=$iter
    elapsed=$(($(date +%s)-began))
  done
  compgen -G "$(printf 'runs/pilot/cell-%02d/*.rds' "$cell")" >/dev/null || exit 75
elif [[ $stage == report ]]; then
  plan=plans/production.tsv
  sha256sum --status --check plans/production.sha256
  row=$(awk -v id="$task" 'NR>1 && $1==id {print; n++} END{if(n!=1) exit 1}' "$plan")
  IFS=$'\t' read -r id cell rep iter allowance <<< "$row"
  remaining=$((stop_at-$(date +%s)-150))
  ((remaining>=allowance)) || exit 75
  dest=$(printf 'runs/report/checkpoints/cell-%02d-rep-%03d.rds' "$cell" "$rep")
  run_fit "$iter" "$cell" "$rep" "$dest" "$allowance"
else
  exit 64
fi
