#!/usr/bin/env bash
# Read only the eight monetary ladders from the completed US comparison.
set -euo pipefail
umask 077
cd "$(dirname "$0")/../.."
dest=cache/monetary-1947132
mkdir -p "$dest"
host=cmatthes@crcfe01.crc.nd.edu
root=/users/cmatthes/FAIRR_us_mixing_20261213/runs/1947132
socket="$HOME/.ssh/ndcrc-control"
manifest=slides/monetary/draws.sha256
ssh -S "$socket" -o BatchMode=yes -o ConnectTimeout=20 "$host" "cd $root && sha256sum [1-4]/draws-*.rds 1[7-9]/draws-*.rds 20/draws-*.rds" > "$dest/received.sha256"
test "$(wc -l < "$dest/received.sha256" | tr -d ' ')" = 96
cmp "$dest/received.sha256" "$manifest"
for i in 1 2 3 4 17 18 19 20; do
  printf '%s\n' "$i"/{setup.rds,block-00.rds,complete.rds,diagnostic.sha256}
  for k in {1..12}; do
    printf '%d/draws-%02d.rds\n%d/block-%02d.rds\n' "$i" "$k" "$i" "$k"
  done
done > "$dest/selection.txt"
rsync -rt -e "ssh -S $socket -o BatchMode=yes -o ConnectTimeout=20" \
  --files-from="$dest/selection.txt" "$host:$root/" "$dest/"
(cd "$dest" && shasum -a 256 -c received.sha256 >/dev/null)
for i in 1 2 3 4 17 18 19 20; do
  (cd "$dest/$i" && shasum -a 256 -c diagnostic.sha256 >/dev/null)
done
echo "Verified 96 monetary response batches and the diagnostics for all eight chains."
