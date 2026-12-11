#!/bin/bash
# Bounded, noninteractive pull after a held CRC reduction. One iteration can
# also be run manually with --once. No stage of collection submits a job.
set -euo pipefail
export PATH=/usr/local/bin:/opt/homebrew/bin:/usr/bin:/bin:/usr/sbin:/sbin
once=0
if [[ ${1:-} == --once ]]; then once=1; shift; fi
if (( $# != 5 )); then echo "Expected REMOTE_ROOT PRODUCTION_ID REDUCER_ID SUBMISSION_UTC DEADLINE_UTC" >&2; exit 64; fi
remote=$1
production=$2
reducer=$3
submitted=$4
deadline=$5
[[ $remote =~ ^/[A-Za-z0-9_./-]+$ && $production =~ ^[0-9]+$ && $reducer =~ ^[0-9]+$ ]] || exit 64
script_dir=$(cd "$(dirname "$0")" && pwd)
cd "$script_dir/../../.."
study=validation/large_panel_crc
target=cmatthes@crcfe01.crc.nd.edu
socket="$HOME/.ssh/ndcrc-control"
cli="$HOME/.codex/skills/nd-crc-cluster/scripts/ndcrc.py"
sshopts=(-o BatchMode=yes -o PasswordAuthentication=no -o KbdInteractiveAuthentication=no \
         -o PubkeyAuthentication=no -o ConnectTimeout=10 -o ConnectionAttempts=1 \
         -o ServerAliveInterval=20 -o ServerAliveCountMax=2)
# Even a wedged multiplexed connection has a finite local probe/transfer time.
bounded() { /usr/bin/perl -e 'alarm shift; exec @ARGV or die $!;' "$@"; }
if (( ! once )); then
  until_epoch=$(Rscript --vanilla -e 't<-as.POSIXct(commandArgs(TRUE),format="%Y-%m-%dT%H:%M:%SZ",tz="UTC");stopifnot(is.finite(as.numeric(t))); cat(sprintf("%.0f",as.numeric(t)+3600))' "$deadline")
  delay=120
  while (( $(date +%s) < until_epoch )); do
    rc=0
    bash "$script_dir/collect.sh" --once "$@" || rc=$?
    if (( rc==0 )); then exit 0; fi
    if (( rc!=75 )); then exit "$rc"; fi
    remaining=$((until_epoch-$(date +%s)))
    if (( remaining<=0 )); then break; fi
    if (( remaining<delay )); then delay=$remaining; fi
    sleep "$delay"
    if (( delay<300 )); then delay=$((delay+60)); fi
  done
  echo "Collection window expired. Verified remote output can be fetched later with --once." >&2
  exit 75
fi
if ! bounded 30 python3 "$cli" check --socket "$socket" --target "$target" >/dev/null; then
  echo "Existing CRC control connection unavailable; will retry without opening a new login." >&2
  exit 75
fi
path="$remote/runs/reductions/$production.$reducer"
probe=$(bounded 40 ssh -S "$socket" "${sshopts[@]}" "$target" \
  "if test -f '$path/completion.tsv'; then cat '$path/completion.tsv'; else echo WAITING; fi") || exit 75
if [[ $probe == WAITING ]]; then echo "$(date -u +%FT%TZ) Waiting for CRC reduction $reducer"; exit 75; fi
work=$(mktemp -d "${TMPDIR:-/tmp}/fairr-collect.XXXXXXXX")
trap 'rm -rf "$work"' EXIT
printf '%s\n' "$probe" > "$work/completion.tsv"
Rscript --vanilla -e 'a<-commandArgs(TRUE); x<-read.delim(a[1]);stopifnot(nrow(x)==1L,as.character(x$production_job)==a[2],as.character(x$reducer_job)==a[3],x$verified==1L,x$exit_code==0L,x$status %in% c("complete","partial"),x$planned>=x$checkpoints);print(x[c("status","planned","checkpoints")])' \
  "$work/completion.tsv" "$production" "$reducer"
bounded 360 scp -o ControlPath="$socket" "${sshopts[@]}" -r "$target:$path/tables" "$work" || exit 75
bounded 90 ssh -S "$socket" "${sshopts[@]}" "$target" \
  "cd '$path/tables' && LC_ALL=C find . -maxdepth 1 -type f -print0 | sort -z | xargs -0 sha256sum" > "$work/tables.sha256" || exit 75
(cd "$work/tables" && /usr/bin/shasum -a 256 -c "$work/tables.sha256") || exit 75
Rscript --vanilla "$study/cluster/publish.R" "$work/tables" "$study/plans/budget.csv" "$submitted" "$study"
cp "$work/completion.tsv" "$study/cluster/records/reduction-$reducer.tsv"
echo "$(date -u +%FT%TZ) Collected and verified CRC production $production, reduction $reducer."
