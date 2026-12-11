#!/bin/bash
#$ -N fair_i_first
#$ -q long
#$ -cwd
#$ -j y
#$ -o logs
#$ -l h_rt=04:00:00
set -eo pipefail
module load R/4.5.2/gcc/11.5.0
set -u
pilot=$1; deadline=$2
export R_LIBS_USER="$PWD/runtime/lib"
sha256sum --status -c campaign.sha256
sha256sum --status -c publication.sha256
until [[ $(find runs/pilot -name 'iter-120000.rds' 2>/dev/null | wc -l) -eq 12 ]]; do
  (( $(date +%s) < $(date -ud "$deadline" +%s) )) || exit 75
  qstat -j "$pilot" >/dev/null 2>&1 || exit 75
  sleep 20
done
root="runs/first-tier/$pilot.$JOB_ID"
mkdir -p "$root"
Rscript --vanilla validation/impact_crc/pilot.R "$PWD" "$pilot" "$root/tables.part"
mv "$root/tables.part" "$root/tables"
(cd "$root/tables" && LC_ALL=C find . -type f -print0 | sort -z | xargs -0 sha256sum) > "$root/tables.sha256"
touch "$root/published"
