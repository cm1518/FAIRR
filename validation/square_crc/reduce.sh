#!/bin/bash
#$ -N fair_sq_reduce
#$ -q long
#$ -l h_rt=01:30:00
#$ -cwd
#$ -j y
#$ -o logs
set -eo pipefail
module load R/4.5.2/gcc/11.5.0
set -u
export R_LIBS_USER="$PWD/runtime/lib" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for f in campaign.sha256 runtime/native.sha256 runtime/pilot.sha256 plans/production.sha256; do
  sha256sum --status -c "$f"
done
main=$1
read -r build pilot controller production reducer rest < <(tail -1 plans/jobs.tsv)
[[ $main == "$production" && $JOB_ID == "$reducer" ]]
out="runs/reductions/$main.$JOB_ID"
mkdir -p runs/reductions
mkdir "$out"
Rscript --vanilla validation/square_crc/reduce.R "$main" "$out/tables.part"
mv "$out/tables.part" "$out/tables"
(cd "$out/tables" && sha256sum *) > "$out/tables.sha256"
printf 'production\treducer\n%s\t%s\n' "$main" "$JOB_ID" > "$out/completion.tsv.part"
mv "$out/completion.tsv.part" "$out/completion.tsv"
cat "$out/tables/RESULTS.md"
