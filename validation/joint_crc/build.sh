#!/bin/bash
#$ -N fair_j_build
#$ -q long
#$ -pe smp 4
#$ -l h_rt=01:30:00
#$ -cwd
#$ -j y
#$ -o logs
set -eo pipefail
module load R/4.5.2/gcc/11.5.0
set -u
export R_LIBS_USER="$PWD/runtime/lib" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
sha256sum --status -c campaign.sha256
sha256sum --status -c publication.sha256
bash validation/impact_crc/cluster/build.sh /users/cmatthes/FAIRR_impact_crc_20261210_stage02/runtime/lib
for f in tests/factor-joint-*.R; do
  echo "Checking $f"
  Rscript --vanilla "$f"
done
Rscript --vanilla -e 'source("validation/impact_crc/run.R"); for (k in 1:12) impact_run("pilot",k,98L,80L,sprintf("runtime/joint/%02d.rds",k),12L,36L,4L,10L,"joint")'
Rscript --vanilla validation/joint_crc/plan.R
sha256sum plans/{production.tsv,budget.csv,selected.csv,pilots.csv,source.rds,window} > plans/production.sha256
echo "$JOB_ID" > runtime/JOINT_OK
