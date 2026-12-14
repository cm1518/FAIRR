# Run in the private campaign root on a CRC compute node.
module load R/4.5.2/gcc/11.5.0
set -u
umask 077
export R_LIBS_USER="$PWD/runtime/lib" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
sha256sum --status -c campaign.sha256
if [[ -f runtime/TESTED ]]; then sha256sum --status -c runtime/build.sha256; fi
