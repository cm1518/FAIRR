#!/bin/bash
# Collect compact diagnostics. Response parameters, selected loadings and the final state stay on CRC.
set -euo pipefail
umask 077
cd "$(dirname "$0")/.."
host=cmatthes@crcfe01.crc.nd.edu
root=/users/cmatthes/FAIRR_us_mixing_20261213
cache=cache/us-mixing
mkdir -p "$cache"
rsync -rt -e "ssh -S $HOME/.ssh/ndcrc-control -o BatchMode=yes -o ConnectTimeout=20" \
  --include="/campaign.sha256" --include="/runtime/" --include="/runtime/TESTED" \
  --include="/runtime/environment.txt" --include="/runtime/build.sha256" \
  --include="/logs/" --include="/logs/fair_mix_*.o*" --include="/plans/" --include="/plans/*" \
  --include="/runs/" --include="/runs/*/" --include="/runs/*/*/" \
  --include="/runs/*/*/block-*.rds" --include="/runs/*/*/setup.rds" \
  --include="/runs/*/*/complete.rds" --include="/runs/*/*/diagnostic.sha256" \
  --exclude="*" "$host:$root/" "$cache/"
cmp us_mixing/records/campaign.sha256 "$cache/campaign.sha256"
cp us_mixing/records/jobs.tsv "$cache/"
cp us_mixing/records/interrupted.sha256 "$cache/"
cd "$cache"
test "$(cat runtime/TESTED)" = "$(awk '$1=="build"{print $2}' jobs.tsv)"
grep -v '[.]so$' runtime/build.sha256 | shasum -a 256 -c -
if [[ -s plans/READY ]]; then
  test "$(cat plans/READY)" = "$(awk '$1=="plan"{print $2}' jobs.tsv)"
  shasum -a 256 -c plans/plan.sha256
fi
shasum -a 256 -c interrupted.sha256 >/dev/null
while read -r kind id n slots old task; do
  case "$kind" in cold|heated) ;; *) continue;; esac
  done_count=0
  started=0
  for ((k=1;k<=n;k++)); do
    replacement=$(awk -v job="$id" -v task="$k" '$1=="retry" && $5==job && $6==task{print $2}' jobs.tsv)
    if [[ -n "$replacement" ]]; then
      test ! -e "runs/$id/$k/complete.rds"
      echo "Using replacement $replacement.$k for interrupted task $id.$k."
    fi
    obj="runs/${replacement:-$id}/$k"
    if [[ -s "$obj/setup.rds" ]]; then started=$((started+1)); fi
    if [[ -s "$obj/diagnostic.sha256" ]]; then
      (cd "$obj" && shasum -a 256 -c diagnostic.sha256 >/dev/null &&
       test -s block-00.rds && test -s complete.rds &&
       test "$(wc -l < diagnostic.sha256)" -eq "$(find . -name 'block-*.rds' | wc -l | awk '{print $1+2}')")
      done_count=$((done_count+1))
    fi
  done
  echo "$kind $id  $started started, $done_count of $n verified."
done < jobs.tsv
