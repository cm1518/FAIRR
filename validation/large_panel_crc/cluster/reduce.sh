#!/bin/bash
# This single-core job is held on the actual production array ID. Its
# completion marker is published only after aggregate and verifier exit status.
set -eo pipefail
module load R/4.5.2/gcc/11.5.0
set -u
plan=$1
production_job=$2
deadline=$3
shift 3
export R_LIBS_USER="$PWD/runtime/lib"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
record="runs/reductions/$production_job.$JOB_ID"
mkdir -p "$record"
planned=$(awk 'END{print NR-1}' "$plan")
start=$(date +%s)
stop_at=$(date -ud "$deadline" +%s)
status=error
verified=0
returned=0
finish() {
  rc=$?
  end=$(date +%s)
  printf 'production_job\treducer_job\tdeadline_utc\tplanned\tcheckpoints\tverified\tstatus\texit_code\tstart_epoch\tend_epoch\n' > "$record/completion.tsv.part"
  printf '%s\t%s\t%s\t%d\t%d\t%d\t%s\t%d\t%d\t%d\n' "$production_job" "$JOB_ID" "$deadline" \
    "$planned" "$returned" "$verified" "$status" "$rc" "$start" "$end" >> "$record/completion.tsv.part"
  mv "$record/completion.tsv.part" "$record/completion.tsv"
  exit "$rc"
}
trap finish EXIT
if [[ -d runs/report/checkpoints ]]; then
  returned=$(find runs/report/checkpoints -name '*.rds' -type f | wc -l)
fi
run_before_cutoff() {
  remaining=$((stop_at-$(date +%s)-10))
  if (( remaining < 1 )); then status=cutoff; return 75; fi
  local rc=0
  timeout --kill-after=5s "${remaining}s" "$@" || rc=$?
  if (( rc==124 || rc==137 )); then status=cutoff; fi
  return "$rc"
}
sha256sum --check runtime/source.sha256
work="$record/tables.part"
mkdir "$work"
run_before_cutoff Rscript --vanilla validation/large_panel_crc/summarize.R "$plan" runs/report "$work" report
run_before_cutoff Rscript --vanilla validation/large_panel_crc/verify.R "$work"
if compgen -G "runs/report/resources/$production_job.*.tsv" > /dev/null; then
  run_before_cutoff Rscript --vanilla validation/large_panel_crc/cluster/resources.R \
    runs/report "$work/resource_usage.csv" "$production_job"
fi
run_before_cutoff Rscript --vanilla -e 'a<-commandArgs(TRUE);z<-read.csv(file.path(a[1],"attempts.csv"));stopifnot(sum(z$planned)==as.integer(a[2]),sum(z$returned)==as.integer(a[3]))' \
  "$work" "$planned" "$returned"
report_args=()
if (( $# )); then report_args=("$1" .); fi
run_before_cutoff Rscript --vanilla validation/large_panel_crc/report.R "$work" \
  "$(dirname "$plan")/budget.csv" "$work/RESULTS.md" "${report_args[@]}"
mv "$work" "$record/tables"
verified=1
if (( returned==planned )); then status=complete; else status=partial; fi
