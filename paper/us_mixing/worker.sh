# Sourced by either Grid Engine array. Never reuse a job or task directory.
source paper/us_mixing/env.sh
test -s runtime/TESTED && test -s plans/READY
sha256sum --status -c plans/plan.sha256
dest="runs/$JOB_ID/$SGE_TASK_ID"
mkdir -p "runs/$JOB_ID"
mkdir "$dest"
(cd paper && /usr/bin/time -v Rscript --vanilla us_mixing/worker.R ../runtime ../input.rds \
   ../plans/plan.rds "$1" "$JOB_ID" "$SGE_TASK_ID" "$NSLOTS" "../$dest")
(cd "$dest" && sha256sum setup.rds block-*.rds complete.rds >diagnostic.sha256.part &&
 mv diagnostic.sha256.part diagnostic.sha256)
