#!/bin/bash
# No remote writes. Optional "interim" downloads completed checkpoints for a
# local reduction, which also works if a worker blocks the dependent reducer.
set -euo pipefail
cd "$(dirname "$0")/../.."
study=validation/square_crc
records=$study/records
remote=$(cat "$records/remote.txt")
[[ $remote =~ ^/users/cmatthes/FAIRR_square_crc_[A-Za-z0-9_]+$ ]]
if [[ -d $study/results ]]; then
  (cd "$study/results" && shasum -a 256 -c ../records/tables.sha256)
  Rscript --vanilla "$study/reduce.R" verify "$study/results"
  exit 0
fi
target=cmatthes@crcfe01.crc.nd.edu
opts=(-o "ControlPath=$HOME/.ssh/ndcrc-control" -o BatchMode=yes -o ConnectTimeout=15)
ssh "${opts[@]}" "$target" "cd $remote && if test ! -s plans/jobs.tsv; then echo 'Published pilots out of 32'; find runs/pilot/checkpoints -name '*.rds' 2>/dev/null | wc -l; exit 75; fi"
tmp=$(mktemp -d "${TMPDIR:-/tmp}/fairr-square-collect.XXXXXXXX")
mkdir "$tmp/runtime" "$tmp/launch"
scp "${opts[@]}" -r "$target:$remote/plans" "$tmp/"
scp "${opts[@]}" "$target:$remote/launch/jobs.tsv" "$tmp/launch/"
scp "${opts[@]}" "$target:$remote/campaign.sha256" "$tmp/"
scp "${opts[@]}" "$target:$remote/runtime/native.sha256" "$tmp/runtime/"
(cd "$tmp" && shasum -a 256 -c plans/production.sha256)
for f in campaign.sha256 launch/jobs.tsv runtime/native.sha256 plans/{production.tsv,production.sha256,budget.csv,pilots.csv,selected.csv,source.rds,jobs.tsv}; do
  name=${f#*/}
  if [[ $f == launch/jobs.tsv ]]; then name=launch.tsv; fi
  if [[ -e $records/$name ]]; then cmp "$tmp/$f" "$records/$name"; else cp "$tmp/$f" "$records/$name"; fi
done
read -r build pilot controller main reducer rest < <(tail -1 "$tmp/plans/jobs.tsv")
[[ $main =~ ^[0-9]+$ && $reducer =~ ^[0-9]+$ ]]
if [[ ${1:-final} == interim ]]; then
  mkdir -p "$tmp/runs/report"
  scp "${opts[@]}" -r "$target:$remote/runs/report/checkpoints" "$tmp/runs/report/"
  scp "${opts[@]}" "$target:$remote/runs/report/resources/*.tsv" "$tmp/runs/report/" 2>/dev/null || true
  mkdir "$tmp/runs/report/resources"
  for f in "$tmp"/runs/report/*.tsv; do if [[ -f $f ]]; then mv "$f" "$tmp/runs/report/resources/"; fi; done
  dest="$PWD/$study/interim/$(date -u +%Y%m%dT%H%M%SZ)"
  Rscript --vanilla "$study/reduce.R" "$main" "$dest" "$tmp"
  cat "$dest/RESULTS.md"
  exit 0
fi
base=$remote/runs/reductions/$main.$reducer
ssh "${opts[@]}" "$target" "cd $remote && if test ! -s $base/completion.tsv; then echo 'Published production checkpoints'; find runs/report/checkpoints -name '*.rds' 2>/dev/null | wc -l; exit 75; fi"
scp "${opts[@]}" -r "$target:$base" "$tmp/batch"
batch=$tmp/batch
(cd "$batch/tables" && shasum -a 256 -c ../tables.sha256)
for f in jobs.tsv source.rds production.tsv budget.csv pilots.csv selected.csv; do
  cmp "$batch/tables/$f" "$tmp/plans/$f"
done
read -r m r < <(tail -1 "$batch/completion.tsv")
[[ $main == "$m" && $reducer == "$r" ]]
Rscript --vanilla "$study/reduce.R" verify "$batch/tables"
test ! -e "$study/results"
cp "$batch"/{tables.sha256,completion.tsv} "$records/"
mv "$batch/tables" "$study/results"
cat "$study/results/RESULTS.md"
