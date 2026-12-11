#!/bin/bash
# Execute once on the login node, from the isolated experiment root.
set -euo pipefail
case $(hostname -s) in crcfe*) ;; *) echo "CRC login host required" >&2; exit 65;; esac
test -f runtime/BUILD_OK
sha256sum --status -c campaign.sha256
sha256sum --status -c publication.sha256
mkdir launch
submitted=$(date -u +%FT%TZ)
deadline=$(date -ud "$submitted +72 hours" +%FT%TZ)
printf '%s\n' "$submitted" "$deadline" > launch/window
qsub -terse validation/impact_crc/cluster/pilot.sge "$deadline" > launch/pilot.receipt
pilot=$(cut -d. -f1 < launch/pilot.receipt)
[[ $pilot =~ ^[0-9]+$ ]]
qsub -terse validation/impact_crc/cluster/pilot_report.sh "$pilot" "$deadline" > launch/first_tier.receipt
first=$(cut -d. -f1 < launch/first_tier.receipt)
[[ $first =~ ^[0-9]+$ ]]
qsub -terse -hold_jid "$pilot" validation/impact_crc/cluster/controller.sh "$pilot" "$submitted" "$deadline" > launch/controller.receipt
controller=$(cut -d. -f1 < launch/controller.receipt)
[[ $controller =~ ^[0-9]+$ ]]
printf 'pilot\tcontroller\tfirst_tier_report\tfirst_submission_utc\tdeadline_utc\n%s\t%s\t%s\t%s\t%s\n' "$pilot" "$controller" "$first" "$submitted" "$deadline" > launch/jobs.tsv
cat launch/jobs.tsv
# Keep only the lightweight receipt/queue polling on the submit host.
nohup bash validation/impact_crc/cluster/wait_dispatch.sh "$PWD" </dev/null > launch/dispatch.log 2>&1 &
echo "$!" > launch/dispatch.pid
