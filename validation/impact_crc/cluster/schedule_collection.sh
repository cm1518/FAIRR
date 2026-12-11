#!/bin/bash
# Register a bounded collection process in the current macOS login session.
set -euo pipefail
cd "$(dirname "$0")/../../.."
repo=$PWD
study=validation/impact_crc
records=$study/cluster/records
remote=${1:?supply the absolute remote campaign root}
pilot=$(awk 'NR==2 {print $1}' "$records/launch.tsv")
[[ $pilot =~ ^[0-9]+$ && $remote =~ ^/users/cmatthes/[A-Za-z0-9_-]+$ ]] || exit 64
label="edu.nd.fairr.impact.fetch.$pilot"
domain="gui/$(id -u)"
if launchctl print "$domain/$label" >/dev/null 2>&1; then
  if launchctl print "$domain/$label" | grep -q 'state = running'; then
    echo "Collector active: $domain/$label"
  elif [[ ! -s "$study/results/RESULTS.md" || ! -s "$study/pilot_results/RESULTS.md" ]]; then
    launchctl kickstart "$domain/$label"
    echo "Resumed registered collector: $domain/$label"
  fi
  exit 0
fi
# launchd retains this job and its arguments after the shell and Codex exit.
# After a reboot the --once and registration commands can both be repeated.
out="$records/collector-$pilot.plist"
plutil -create xml1 "$out.part"
plutil -insert Label -string "$label" "$out.part"
plutil -insert ProgramArguments -array "$out.part"
for argument in /bin/bash "$repo/$study/cluster/collect.sh" --watch "$remote"; do
  plutil -insert ProgramArguments -string "$argument" -append "$out.part"
done
plutil -insert RunAtLoad -bool true "$out.part"
plutil -insert KeepAlive -dictionary "$out.part"
# launchd will restart an unexpectedly signalled collector. An orderly timeout
# or verification failure exits and preserves the reason in STATUS.md.
plutil -insert KeepAlive.Crashed -bool true "$out.part"
plutil -insert StandardOutPath -string "/private/tmp/fairr-impact-collector-$pilot.out" "$out.part"
plutil -insert StandardErrorPath -string "/private/tmp/fairr-impact-collector-$pilot.err" "$out.part"
mv "$out.part" "$out"
launchctl bootstrap "$domain" "$repo/$out"
launchctl print "$domain/$label"
