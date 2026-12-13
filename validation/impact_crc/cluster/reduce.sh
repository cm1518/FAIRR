#!/bin/bash
#$ -N fair_i_reduce
#$ -q long
#$ -l h_rt=01:30:00
#$ -cwd
#$ -j y
#$ -o logs
set -eo pipefail
module load R/4.5.2/gcc/11.5.0
set -u
production=$1; deadline=$2
export R_LIBS_USER="$PWD/runtime/lib"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
sha256sum --status -c campaign.sha256
sha256sum --status -c publication.sha256
sha256sum --status -c runtime/native.sha256
sha256sum --status -c plans/production.sha256
root="runs/reductions/$production.$JOB_ID"
mkdir -p runs/reductions
mkdir "$root"
study=validation/impact_crc
Rscript --vanilla "$study/reduce.R" "$PWD" "$production" "$root/tables.part"
Rscript --vanilla "$study/verify.R" "$root/tables.part"
Rscript --vanilla "$study/report.R" "$root/tables.part"
if [[ ${3:-current} == joint ]]; then
  Rscript --vanilla validation/joint_crc/compare.R "$study/results" "$root/tables.part"
fi
mv "$root/tables.part" "$root/tables"
(cd "$root/tables" && LC_ALL=C find . -type f -print0 | sort -z | xargs -0 sha256sum) > "$root/tables.sha256"
Rscript --vanilla -e 'a<-commandArgs(TRUE); s<-read.csv(file.path(a[1],"tables/status.csv")); j<-read.delim("plans/jobs.tsv");stopifnot(j$production==a[2],j$reducer==a[3],j$deadline_utc==a[4]); n<-sum(s$state=="returned"); write.table(data.frame(production=a[2],reducer=a[3],planned=nrow(s),returned=n,status=if(n==nrow(s)) "complete" else "partial",verified=TRUE),file.path(a[1],"completion.tsv.part"),sep="\t",quote=FALSE,row.names=FALSE)' "$root" "$production" "$JOB_ID" "$deadline"
mv "$root/completion.tsv.part" "$root/completion.tsv"
cat "$root/completion.tsv"
