#!/bin/bash
#$ -N fair_mix_pt
#$ -q long
#$ -pe smp 8
#$ -l h_rt=60:00:00
#$ -t 1-32
#$ -tc 32
#$ -cwd
#$ -j y
#$ -o logs
set -eo pipefail
source paper/us_mixing/worker.sh heated
