#!/bin/bash
# Sample the complete estimator process tree. Aggregate RSS counts pages
# shared by forked chains repeatedly; Linux PSS divides shared pages.
set -u
root=$1
outfile=$2
printf 'epoch\tprocesses\trss_kib\tpss_kib\n' > "$outfile"
while kill -0 "$root" 2>/dev/null; do
  pids=$(ps -e -o pid=,ppid= | awk -v root="$root" '
    {parent[$1]=$2} END {
      for (id in parent) {
        x=id
        while (x>1 && x!=root && x in parent) x=parent[x]
        if (x==root) print id
      }
    }')
  rss=0; pss=0; seen=0; missing=0
  for pid in $pids; do
    file="/proc/$pid/smaps_rollup"
    if [[ -r "$file" ]]; then
      values=$(awk '/^Rss:/ {r=$2} /^Pss:/ {p=$2} END {if (r!="" && p!="") print r,p}' "$file" 2>/dev/null) || continue
      if [[ -n "$values" ]]; then
        read -r r p <<< "$values"
        rss=$((rss+r)); pss=$((pss+p)); seen=$((seen+1))
      fi
    elif [[ -r "/proc/$pid/status" ]]; then
      r=$(awk '/^VmRSS:/ {print $2}' "/proc/$pid/status" 2>/dev/null)
      if [[ -n "$r" ]]; then rss=$((rss+r)); seen=$((seen+1)); missing=1; fi
    fi
  done
  if (( seen )); then
    if (( missing )); then pss=NA; fi
    printf '%s\t%s\t%s\t%s\n' "$(date +%s)" "$seen" "$rss" "$pss" >> "$outfile"
  fi
  sleep 5
done
