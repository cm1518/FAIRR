#!/bin/bash
#$ -N fair_mix_cold
#$ -q long
#$ -l h_rt=06:00:00
#$ -t 1-80
#$ -tc 24
#$ -cwd
#$ -j y
#$ -o logs
set -eo pipefail
source paper/us_mixing/worker.sh cold
