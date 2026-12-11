#!/bin/bash
# One array index is one public four-chain fit. Record the worker host, wall
# time, resource use, and nonreturned cases independently of R checkpoints.
set -eo pipefail
module load R/4.5.2/gcc/11.5.0
set -u
stage=$1
plan=$2
expected_md5=$3
if [[ $stage == pilot ]]; then
  deadline=${4:-2026-12-13T16:15:00Z}
else
  deadline=${4:?submitted production deadline required}
fi
if [[ ! $deadline =~ ^[0-9]{4}-[0-9]{2}-[0-9]{2}T[0-9]{2}:[0-9]{2}:[0-9]{2}Z$ ]] ||
   [[ $(date -ud "$deadline" '+%Y-%m-%dT%H:%M:%SZ') != "$deadline" ]]; then
  echo "Invalid UTC deadline in array submission" >&2
  exit 64
fi
task_id=${SGE_TASK_ID:?Grid Engine array index required}
job_id=${JOB_ID:?Grid Engine job ID required}
if [[ ! -f runtime/BUILD_OK ]] || [[ $(md5sum "$plan" | cut -d' ' -f1) != "$expected_md5" ]]; then
  echo "Build marker missing or submitted plan checksum mismatch" >&2
  exit 70
fi
row=$(awk -v id="$task_id" '$1==id {print; found++} END {if (found!=1) exit 1}' "$plan")
IFS=$'\t' read -r id truth method rep iter warmup thin cores reserve_seconds <<< "$row"
case "$stage" in
  pilot) output="runs/pilot_$iter" ;;
  report) output="runs/report" ;;
  *) exit 64 ;;
esac
mkdir -p "$output/resources"
base="$output/resources/$job_id.$task_id"
export R_LIBS_USER="$PWD/runtime/lib"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 BLIS_NUM_THREADS=1
stop_at=$(date -ud "$deadline" +%s)
started=$(date +%s)
allowed=$(( stop_at-started-90 ))
status=launched
finish() {
  rc=$?
  if [[ $status == launched ]]; then
    if (( rc == 0 )); then status=returned; elif (( rc == 124 || rc == 137 )); then status=timeout; else status=error; fi
  fi
  end=$(date +%s)
  printf 'job_id\ttask_id\tstage\ttruth\tmethod\treplication\titer\twarmup\tthin\tcores\tstart_epoch\tend_epoch\telapsed\texit_code\tstatus\thost\n' > "$base.tsv.part"
  printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
    "$job_id" "$id" "$stage" "$truth" "$method" "$rep" "$iter" "$warmup" "$thin" "$cores" \
    "$started" "$end" "$((end-started))" "$rc" "$status" "$(hostname)" >> "$base.tsv.part"
  mv "$base.tsv.part" "$base.tsv"
  exit "$rc"
}
trap finish EXIT
if (( NSLOTS != cores )); then status=invalid_slots; exit 64; fi
if (( allowed < reserve_seconds )); then status=insufficient_time; exit 75; fi
/usr/bin/time -v -o "$base.time" timeout --kill-after=30s "${allowed}s" \
  Rscript --vanilla validation/large_panel_crc/run.R "$stage" "$output" "$truth" "$method" "$rep" \
  "$iter" "$warmup" "$thin" "$cores" 245 271 &
estimator=$!
bash validation/large_panel_crc/cluster/memory_sample.sh "$estimator" "$base.memory" &
sampler=$!
rc=0
wait "$estimator" || rc=$?
wait "$sampler" || true
exit "$rc"
