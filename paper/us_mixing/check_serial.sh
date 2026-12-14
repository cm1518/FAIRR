#!/bin/bash
# From paper/. The two libraries differ only in the exchange implementation.
set -euo pipefail
out=$1
input=$2
bash us_mixing/compile.sh "$out"
sed 's/monitor/serial/g' us_mixing/compile.sh | bash -s -- "$out"
Rscript --vanilla us_mixing/serial.R "$out" "$input"
