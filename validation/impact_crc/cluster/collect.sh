#!/bin/bash
# Pull verified artifacts from a single frozen CRC campaign. Collection is
# read-only on CRC. The repeatable --once path also works after the time limit.
set -euo pipefail
export PATH=/usr/local/bin:/opt/homebrew/bin:/usr/bin:/bin:/usr/sbin:/sbin
mode=${1:---once}
remote=${2:?supply remote campaign directory}
[[ $mode == --once || $mode == --watch ]] && [[ $remote =~ ^/users/cmatthes/[A-Za-z0-9_-]+$ ]] || exit 64
cd "$(dirname "$0")/../../.."
study=validation/impact_crc
records=$study/cluster/records
read -r pilot controller reporter submitted deadline < <(tail -1 "$records/launch.tsv")
[[ "$pilot" =~ ^[0-9]+$ && "$controller" =~ ^[0-9]+$ && "$reporter" =~ ^[0-9]+$ ]] || exit 64
limit=$(/bin/date -juf '%Y-%m-%dT%H:%M:%SZ' "$deadline" +%s)
now() { /bin/date -u +%FT%TZ; }
state() {
  local message=$1 output
  output=$(mktemp "$study/.status.XXXXXXXX")
  {
    echo "# CRC campaign status"
    echo
    echo "Updated $(now). $message"
    echo
    echo "The first pilot submission was $submitted. The 72-hour computation cutoff is $deadline."
    echo
    echo "Grid Engine assigned pilot array \`$pilot\`, first-tier verification \`$reporter\`, and planning job \`$controller\`."
    if [[ -s $records/production-jobs.tsv ]]; then
      local p c main judge unused
      read -r p c main judge unused < <(tail -1 "$records/production-jobs.tsv")
      echo "The production array is \`$main\` and its held verification job is \`$judge\`."
      if [[ -n ${checkpoints_seen:-} && -f $records/planning/production.tsv ]]; then
        local planned
        planned=$(awk 'END{print NR-1}' "$records/planning/production.tsv")
        echo "CRC had published $checkpoints_seen of $planned fit checkpoints as of this update. The reports below identify the datasets that have passed numerical verification."
      fi
    fi
    if [[ -d $study/pilot_results ]]; then echo; echo "[First-tier estimates and diagnostics](pilot_results/RESULTS.md)"; fi
    if [[ -d $study/selected_pilot ]]; then echo; echo "[Selected-tier estimates and diagnostics](selected_pilot/RESULTS.md)"; fi
    if [[ -f $study/interim_results/RESULTS.md ]]; then echo; echo "[Interim recovery on completed matched datasets](interim_results/RESULTS.md)"; fi
    if [[ -d $study/results ]]; then echo; echo "[Repeated-dataset results and denominator](results/RESULTS.md)"; fi
  } > "$output"
  mv "$output" "$study/STATUS.md"
}
if [[ $mode == --watch ]]; then
  # Allow the held reducer two hours to export checkpoints after estimation ends.
  while (( $(date +%s) <= limit + 7200 )); do
    rc=0
    FAIRR_WATCH=1 bash "$study/cluster/collect.sh" --once "$remote" || rc=$?
    if ((rc==0)); then exit 0; fi
    if ((rc!=75)); then
      state "Local verification or rendering failed (exit $rc). The verified stages already listed below remain available."
      echo "Will retry checked collection without replacing existing publications." >&2
    fi
    sleep 120
  done
  state "The collection window closed before all publications could be verified locally. The remote checkpoints and any later reduction remain available for a one-time fetch."
  exit 75
fi
work=$(mktemp -d "${TMPDIR:-/tmp}/fairr-impact-collect.XXXXXXXX")
trap 'rm -rf "$work"' EXIT
socket="$HOME/.ssh/ndcrc-control"
target=cmatthes@crcfe01.crc.nd.edu
opts=(-o BatchMode=yes -o PasswordAuthentication=no -o KbdInteractiveAuthentication=no
      -o PubkeyAuthentication=no -o ConnectTimeout=10 -o ConnectionAttempts=1
      -o ServerAliveInterval=20 -o ServerAliveCountMax=2)
bounded() { /usr/bin/perl -e 'alarm shift; exec @ARGV or die $!;' "$@"; }
query() { bounded 60 ssh -S "$socket" "${opts[@]}" "$target" "$1"; }
check_manifest() { (cd "$1" && /usr/bin/shasum -a 256 --status -c "$2"); }
put_record() {
  local candidate
  if [[ -e $2 ]]; then cmp "$1" "$2"; return; fi
  candidate=$(mktemp "$2.XXXXXXXX")
  cp "$1" "$candidate"
  if ! ln "$candidate" "$2" 2>/dev/null; then
    cmp "$1" "$2" || { rm -f "$candidate"; return 65; }
  fi
  rm -f "$candidate"
}
# If both stages are already on disk, the only potentially unfinished action
# is compiling a revised frame into the deck. This also works offline.
deck=validation/factor_fair/slides/identification
render() {
  local inputs=("$deck/factor_identification.tex")
  local frame
  for frame in validation/factor_fair/impact_recovery/long/slides.tex "$study/pilot_results/slides.tex" "$study/selected_pilot/slides.tex" "$study/interim_results/slides.tex" "$study/results/slides.tex"; do
    if [[ -f $frame ]]; then inputs+=("$frame"); fi
  done
  /usr/bin/shasum -a 256 "${inputs[@]}" > "$work/deck.sha256"
  if [[ -s "$deck/factor_identification.pdf" && -f "$records/deck.sha256" ]] && cmp -s "$work/deck.sha256" "$records/deck.sha256"; then return 0; fi
  local tool=${TECTONIC:-/opt/homebrew/bin/tectonic}
  (cd "$deck" && "$tool" --keep-logs --outdir "$work" factor_identification.tex)
  test -s "$work/factor_identification.pdf"
  if /usr/bin/grep -E 'Overfull \\(vbox|hbox)' "$work/factor_identification.log"; then return 65; fi
  cp "$work/factor_identification.pdf" "$deck/.identification-$pilot.part"
  mv "$deck/.identification-$pilot.part" "$deck/factor_identification.pdf"
  cp "$work/deck.sha256" "$records/deck.sha256"
}
if [[ -f "$study/pilot_results/RESULTS.md" && -f "$study/results/RESULTS.md" ]]; then
  check_manifest "$study/pilot_results" "$PWD/$records/pilot-tables.sha256"
  check_manifest "$study/results" "$PWD/$records/report-tables.sha256"
  render
  state "The pilot and production reports have been verified and included in the methods deck."
  exit 0
fi
if ! bounded 25 python3 "$HOME/.codex/skills/nd-crc-cluster/scripts/ndcrc.py" check --socket "$socket" --target "$target" >/dev/null; then
  echo "The collector cannot reach the authenticated CRC connection." >&2
  if [[ -n ${FAIRR_WATCH:-} ]]; then state 'The collector is waiting for a new CRC login. In Terminal, run `python3 ~/.codex/skills/nd-crc-cluster/scripts/ndcrc.py connect --persist 60h` and authenticate at the prompt. Collection resumes automatically. The array and reducer run independently on CRC.'; fi
  exit 75
fi
query "cd '$remote' && cat launch/jobs.tsv" > "$work/launch.tsv" || exit 75
cmp "$records/launch.tsv" "$work/launch.tsv"
for m in campaign publication; do
  query "cd '$remote' && cat '$m.sha256'" > "$work/$m.sha256" || exit 75
  cmp "$records/$m.sha256" "$work/$m.sha256"
done
query "cd '$remote' && cat runtime/native.sha256" > "$work/native.sha256" || exit 75
cmp "$records/native.sha256" "$work/native.sha256"
jobs=$(query "cd '$remote' && if test -f plans/jobs.tsv; then cat plans/jobs.tsv; fi") || exit 75
if [[ -n $jobs ]]; then
  printf '%s\n' "$jobs" > "$work/jobs.tsv"
  read -r rp rc production reducer start pstart end < <(tail -1 "$work/jobs.tsv")
  [[ $rp == "$pilot" && $rc == "$controller" && $start == "$submitted" && $end == "$deadline" &&
     $production =~ ^[0-9]+$ && $reducer =~ ^[0-9]+$ ]] || exit 65
  put_record "$work/jobs.tsv" "$records/production-jobs.tsv"
  checkpoints_seen=$(query "cd '$remote' && if test -d runs/report/checkpoints; then find runs/report/checkpoints -maxdepth 1 -type f -name 'cell-*-rep-*.rds' | wc -l; else echo 0; fi") || exit 75
  [[ $checkpoints_seen =~ ^[[:space:]]*[0-9]+[[:space:]]*$ ]] || exit 65
  if [[ ! -d "$records/planning" ]]; then
    tmp=$(mktemp -d "$records/.planning.XXXXXXXX")
    trap 'rm -rf "$work" "$tmp"' EXIT
    mkdir "$tmp/plans"
    # The checksum file was generated by the dispatcher after sizing production.
    query "cd '$remote' && sha256sum --status -c plans/production.sha256 && cat plans/production.sha256" > "$tmp/production.sha256" || exit 75
    for f in production.tsv budget.csv selected.csv pilots.csv source.rds; do
      bounded 60 scp -q -o ControlPath="$socket" "${opts[@]}" "$target:$remote/plans/$f" "$tmp/plans/$f" || exit 75
    done
    (cd "$tmp" && /usr/bin/shasum -a 256 --status -c production.sha256)
    Rscript --vanilla -e 'a<-commandArgs(TRUE); b<-read.csv(a[1]); stopifnot(nrow(b)==1L,b$pilot_job==a[2],b$deadline_utc==a[3],b$tasks==b$replications*12)' "$tmp/plans/budget.csv" "$pilot" "$deadline"
    mv "$tmp/production.sha256" "$tmp/plans/production.sha256"
    Rscript --vanilla -e 'a<-commandArgs(TRUE); if(!dir.exists(a[2])) stopifnot(file.rename(a[1],a[2]))' "$tmp/plans" "$records/planning"
    rm -rf "$tmp"
    trap 'rm -rf "$work"' EXIT
  fi
fi
for stage in pilot report; do
  if [[ $stage == pilot ]]; then
    path="runs/first-tier/$pilot.$reporter"
    marker=published
    dest="$study/pilot_results"
  else
    [[ -n $jobs ]] || continue
    path="runs/reductions/$production.$reducer"
    marker=completion.tsv
    dest="$study/results"
  fi
  if [[ -d $dest ]]; then
    [[ -s "$dest/RESULTS.md" && -s "$records/$stage-tables.sha256" ]] || exit 65
    check_manifest "$dest" "$PWD/$records/$stage-tables.sha256"
    continue
  fi
  ready=$(query "cd '$remote' && if test -f '$path/$marker'; then echo yes; else echo no; fi") || exit 75
  [[ $ready == yes ]] || continue
  # Both snapshot hashes identify the implementation that produced the marker.
  # Validate the mapping into the checkpoint's R-side MD5 source record too.
  if [[ ! -f "$work/science.md5" ]]; then
    query "cd '$remote' && sha256sum --status -c campaign.sha256 && sha256sum --status -c publication.sha256 && sha256sum --status -c runtime/native.sha256 && cut -d' ' -f3- campaign.sha256 | xargs md5sum && md5sum runtime/lib/FAIRR/libs/FAIRR.so" > "$work/science.md5" || exit 75
  fi
  query "cd '$remote' && cat '$path/tables.sha256'" > "$work/$stage.sha256" || exit 75
  [[ -s "$work/$stage.sha256" ]] || exit 65
  if [[ $stage == report ]]; then
    query "cd '$remote' && cat '$path/completion.tsv'" > "$work/$marker" || exit 75
  fi
  # Stage beside the final directory for an atomic rename. The private
  # temporary subdirectory lets overlapping --once calls verify independently.
  tmp=$(mktemp -d "$study/.collect-$stage.XXXXXXXX")
  trap 'rm -rf "$work" "$tmp"' EXIT
  bounded 600 scp -o ControlPath="$socket" "${opts[@]}" -r "$target:$remote/$path/tables" "$tmp/" || exit 75
  check_manifest "$tmp/tables" "$work/$stage.sha256"
  Rscript --vanilla "$study/cluster/verify_delivery.R" "$stage" "$tmp/tables" "$records/launch.tsv" "$work/science.md5" "$work/$marker"
  if [[ $stage == report ]]; then cmp "$work/jobs.tsv" "$tmp/tables/jobs.tsv"; put_record "$work/completion.tsv" "$records/completion.tsv"; fi
  put_record "$work/$stage.sha256" "$records/$stage-tables.sha256"
  put_record "$work/science.md5" "$records/frozen-source.md5"
  Rscript --vanilla -e 'a<-commandArgs(TRUE); if (!dir.exists(a[2])) stopifnot(file.rename(a[1],a[2]))' "$tmp/tables" "$dest"
  check_manifest "$dest" "$PWD/$records/$stage-tables.sha256"
  rm -rf "$tmp"
  trap 'rm -rf "$work"' EXIT
done
if [[ -n $jobs && ! -d $study/results && -d $study/pilot_results ]]; then
  bash "$study/cluster/interim.sh" "$remote"
fi
if [[ -d $study/pilot_results || -d $study/results ]]; then render; fi
if [[ -d $study/pilot_results && -d $study/results ]]; then
  state "The pilot and production reports have been verified and included in the methods deck."
  exit 0
elif (( $(date +%s) >= limit )); then
  state "The computation cutoff has passed. Collection is waiting for the final job records and verified tables. Any cells still awaiting the allocation at cutoff cannot start a fit."
elif [[ -n $jobs ]]; then
  state "Production has been submitted. The collector is waiting for the remaining verified reports."
else
  state "The collector is waiting for the pilot-based production submission receipt."
fi
exit 75
