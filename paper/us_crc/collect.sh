#!/bin/bash
# Read data from the existing checked run. This never submits or cancels jobs.
set -euo pipefail
cd "$(dirname "$0")/.."
umask 077
root=/users/cmatthes/FAIRR_us_length_20261213
job=1946481
check=1946478
user=cmatthes@crcfe01.crc.nd.edu
cache="cache/us-$job"
mkdir -p "$cache"
rsync -rt -e "ssh -S $HOME/.ssh/ndcrc-control -o BatchMode=yes -o ConnectTimeout=20" \
  --include="/campaign.sha256" --include="/native.sha256" --include="/runtime/" \
  --include="/runtime/environment.txt" --include="/runtime/build.sha256" --include="/runtime/TESTED" \
  --include="/logs/" --include="/logs/fair_us_check.o$check" --include="/logs/fair_us_len.o$job.*" \
  --include="/runs/" --include="/runs/$job/" --include="/runs/$job/*/" \
  --include="/runs/$job/*/block-*.rds" --include="/runs/$job/*/setup.rds" \
  --include="/runs/$job/*/complete.rds" --include="/runs/$job/*/diagnostic.sha256" \
  --exclude='*' "$user:$root/" "$cache/"
cd "$cache"
test "$(cat runtime/TESTED)" = "$check"
echo 'a364d98717ef190fba2094199fb1e921d054e0a17b7b7dd760945b0b8b96d991  campaign.sha256' | shasum -a 256 -c -
grep -v 'monitor.so$' runtime/build.sha256 | shasum -a 256 -c -
echo "Per-chain warmup and saved blocks"
blocks=0
verified=0
for i in {1..16}; do
  base="runs/$job/$i"
  if [[ ! -s "$base/setup.rds" ]]; then echo "Task $i waiting"; continue; fi
  count=$(find "$base" -name 'block-*.rds' -type f | wc -l)
  blocks=$((blocks + count))
  printf 'Task %2d %2d of 39\n' "$i" "$count"
  if [[ -s "$base/diagnostic.sha256" ]]; then
    (cd "$base" && test "$count" -eq 39 && test -s complete.rds && \
      test "$(wc -l < diagnostic.sha256)" -eq 41 && shasum -a 256 -c diagnostic.sha256 >/dev/null)
    verified=$((verified + 1))
  fi
done
echo "$blocks of 624 files returned. $verified of 16 tasks verified."
