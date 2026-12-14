# Source at the staged root on a CRC compute node.
module load R/4.5.2/gcc/11.5.0
set -u
export R_LIBS_USER=/users/cmatthes/FAIRR_square_crc_20261213/runtime/lib
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
sha256sum --status -c campaign.sha256
sha256sum --status -c native.sha256
