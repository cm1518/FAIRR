#!/bin/bash
# Retrieve only the final publication. Leave all remote files untouched.
set -euo pipefail
cd "$(dirname "$0")/../.."
study=validation/joint_crc
records=$study/records
remote=$(cat "$records/remote.txt")
read -r pilot build main reducer rest < <(tail -1 "$records/jobs.tsv")
[[ $remote =~ ^/users/cmatthes/FAIRR_joint_crc_[A-Za-z0-9_]+$ ]]
[[ $main =~ ^[0-9]+$ && $reducer =~ ^[0-9]+$ ]]
target=cmatthes@crcfe01.crc.nd.edu
opts=(-o "ControlPath=$HOME/.ssh/ndcrc-control" -o BatchMode=yes -o ConnectTimeout=15)
base=$remote/runs/reductions/$main.$reducer
if [[ -e $study/results ]]; then
  (cd "$study/results" && shasum -a 256 -c ../records/tables.sha256)
  Rscript --vanilla validation/impact_crc/verify.R "$study/results"
  exit 0
fi
# Report the checkpoint count until the reducer publishes its final receipt.
ssh "${opts[@]}" "$target" "cd $remote && if test ! -s $base/completion.tsv; then echo 'Published fit checkpoints out of 276'; find runs/report/checkpoints -name '*.rds' 2>/dev/null | wc -l; exit 75; fi"
tmp=$(mktemp -d "${TMPDIR:-/tmp}/fairr-joint-collect.XXXXXXXX")
scp "${opts[@]}" -r "$target:$base" "$tmp/batch"
batch=$tmp/batch
out=$batch/tables
(cd "$out" && shasum -a 256 -c ../tables.sha256)
cmp "$out/jobs.tsv" "$records/jobs.tsv"
cmp "$out/source.rds" "$records/source.rds"
cmp "$out/production.tsv" "$records/production.tsv"
cmp "$out/budget.csv" "$records/budget.csv"
Rscript --vanilla validation/impact_crc/verify.R "$out"
Rscript --vanilla -e 'x<-commandArgs(TRUE); s<-read.csv(file.path(x[1],"tables/status.csv")); j<-read.delim(file.path(x[1],"completion.tsv"));stopifnot(nrow(j)==1L,j$production==x[2],j$reducer==x[3],j$verified,j$planned==276,j$returned==sum(s$state=="returned"),all(s$parameter_update=="joint"),all(s$shock_update=="current"))' "$batch" "$main" "$reducer"
# Recompute the paired comparison without changing the downloaded files.
mkdir "$tmp/local"
cp "$out/status.csv" "$tmp/local/"
if [[ -e $out/targets_datasets.csv.gz ]]; then cp "$out/targets_datasets.csv.gz" "$tmp/local/"; fi
Rscript --vanilla "$study/compare.R" validation/impact_crc/results "$tmp/local"
Rscript --vanilla -e 'x<-commandArgs(TRUE); stopifnot(isTRUE(all.equal(read.csv(x[1]), read.csv(x[2]), tolerance=1e-8)))' "$out/paired_sampler.csv" "$tmp/local/paired_sampler.csv"
test ! -e "$study/results"
cp "$batch"/{tables.sha256,completion.tsv} "$records/"
mv "$out" "$study/results"
cat "$records/completion.tsv"
# Only redundant scratch copies remain after successful verification.
echo "Verified locally. Temporary comparison files are in $tmp."
