# Rscript --vanilla validation/corrected/mc_baseline.R 64 4
# Set FAIR_MC_DIR to use a fresh output directory for the original K=2 split fits.
source("validation/corrected/mc_designs.R")
result_dir <- Sys.getenv("FAIR_MC_DIR", "validation/corrected/results/baseline_k2")
designs <- fifth
check_build(TRUE, result_dir, "validation/corrected/mc_baseline.R")
main()
