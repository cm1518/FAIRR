#!/bin/bash
# Publish only complete 12-cell production replications. Everything on CRC is read-only.
set -euo pipefail
export PATH=/usr/local/bin:/opt/homebrew/bin:/usr/bin:/bin:/usr/sbin:/sbin
remote=${1:?supply the frozen CRC campaign directory}
[[ $remote =~ ^/users/cmatthes/[A-Za-z0-9_-]+$ ]] || exit 64
cd "$(dirname "$0")/../../.."
study=validation/impact_crc
records=$study/cluster/records
[[ -f $records/planning/source.rds && -f $study/pilot_results/source.rds ]] || exit 0
[[ ! -f $study/results/RESULTS.md ]] || exit 0
read -r pilot controller job reducer rest < <(tail -1 "$records/production-jobs.tsv")
[[ $job =~ ^[0-9]+$ ]] || exit 65
cache=/private/tmp/fairr-impact-interim-$job
mkdir -p "$cache"
if [[ ${2:-} != --locked ]]; then
  # A manual refresh can coincide with the scheduled collector.
  exec /usr/bin/perl -MFcntl=:flock -e 'my ($path,@cmd)=@ARGV; open my $handle,">>",$path or die $!; flock($handle,LOCK_EX|LOCK_NB) or exit 0; system {$cmd[0]} @cmd; exit ($? < 0 || ($? & 127) ? 1 : $? >> 8);' "$cache/lock" /bin/bash "$study/cluster/interim.sh" "$remote" --locked
fi
scratch=$(mktemp -d "$cache/.work.XXXXXXXX")
trap 'rm -rf "$scratch"' EXIT
socket="$HOME/.ssh/ndcrc-control"
target=cmatthes@crcfe01.crc.nd.edu
query() {
  /usr/bin/perl -e 'alarm 150; exec @ARGV or die $!;' ssh -S "$socket" \
    -o BatchMode=yes -o PasswordAuthentication=no -o KbdInteractiveAuthentication=no \
    -o PubkeyAuthentication=no -o ConnectTimeout=10 -o ConnectionAttempts=1 \
    -o ServerAliveInterval=20 -o ServerAliveCountMax=2 "$target" "$1"
}
query "cd '$remote' && exec bash -s -- '$job'" > "$scratch/arrivals" <<'REMOTE' || exit 75
set -eu
shopt -s nullglob
files=(runs/report/resources/"$1".*.tsv)
if (( ${#files[@]} )); then
  awk -F '\t' -v job="$1" 'FNR==2 && $1=="report" && $2==job && $9==0 {print $3,$4,$5,$6}' "${files[@]}"
fi
REMOTE
Rscript --vanilla "$study/interim.R" select "$records" "$scratch/arrivals" "$scratch/files"
[[ -s $scratch/files ]] || exit 0
n=$(wc -l < "$scratch/files")
(( n % 12 == 0 )) || exit 65
key=$(printf 'matched-%02d' "$((n/12))")
out="$study/interim_results"
snap="$out/snapshots/$key"
publish() {
  # The markdown and the standalone slide refer to one immutable snapshot.
  cp "$snap/RESULTS.md" "$out/RESULTS.md.part" && mv "$out/RESULTS.md.part" "$out/RESULTS.md"
  cp "$snap/slides.tex" "$out/slides.tex.part" && mv "$out/slides.tex.part" "$out/slides.tex"
}
if [[ -d $snap ]]; then
  cmp "$snap/files.txt" "$scratch/files"
  if [[ ! -f $out/RESULTS.md || ! -f $out/slides.tex ]] ||
      ! cmp -s "$out/RESULTS.md" "$snap/RESULTS.md" || ! cmp -s "$out/slides.tex" "$snap/slides.tex"; then
    publish
  fi
  exit 0
fi
# The already-verified planning and pilot records on this machine bind the
# checkpoint source fingerprints to the scientific snapshot and production job.
query "cd '$remote' && sha256sum --status -c campaign.sha256 && sha256sum --status -c runtime/native.sha256 && sha256sum --status -c plans/production.sha256 && cat plans/jobs.tsv" > "$scratch/receipt" || exit 75
cmp "$scratch/receipt" "$records/production-jobs.tsv"
query "cd '$remote' && cat plans/production.sha256" > "$scratch/plans.sha256" || exit 75
cmp "$scratch/plans.sha256" "$records/planning/production.sha256"
(cd "$records/planning" && sed 's/  plans\//  /' production.sha256 | shasum -a 256 --status -c -)
query "cd '$remote/runs/report/checkpoints' && xargs sha256sum --" < "$scratch/files" > "$scratch/hashes.sha256" || exit 75
awk 'NF!=2 || length($1)!=64 || $1~/[^a-f0-9]/ {exit 1} {print $2}' "$scratch/hashes.sha256" > "$scratch/names"
cmp "$scratch/files" "$scratch/names"
while read -r digest f; do
  if [[ ! -f $cache/$f ]] ||
      [[ $(shasum -a 256 "$cache/$f" | awk '{print $1}') != "$digest" ]]; then
    echo "$f"
  fi
done < "$scratch/hashes.sha256" > "$scratch/needed"
if [[ -s $scratch/needed ]]; then
  mkdir "$scratch/download"
  query "cd '$remote/runs/report/checkpoints' && tar -cf - --files-from=-" < "$scratch/needed" | tar -xf - -C "$scratch/download" || exit 75
  while IFS= read -r f; do mv "$scratch/download/$f" "$cache/$f"; done < "$scratch/needed"
fi
(cd "$cache" && shasum -a 256 --status -c "$scratch/hashes.sha256")
mkdir -p "$out/snapshots"
staged=$(mktemp -d "$out/snapshots/.stage.XXXXXXXX")
trap 'rm -rf "$scratch" "$staged"' EXIT
Rscript --vanilla "$study/interim.R" report "$records" "$scratch/hashes.sha256" "$cache" "$staged"
cp "$scratch/hashes.sha256" "$staged/checkpoints.sha256"
cp "$scratch/files" "$staged/files.txt"
mv "$staged" "$snap"
publish
