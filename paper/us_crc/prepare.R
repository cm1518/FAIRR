# Run locally from paper/. Stage only transformed series needed for these fits.
source("code/panel.R")
args <- commandArgs(TRUE)
stopifnot(length(args) == 1L)
p <- load_panel()
stopifnot(ncol(p$y) == 209L)
panels <- setNames(lapply(targets, function(target) {
  id <- which(is.finite(p$z[, target]))
  y <- scale(p$y[id, ])
  z <- units(p$z[id, target])
  record <- read.csv(paste0("results/orientation_", target, "_observed_2400000.csv"))
  stopifnot(identical(rownames(y), names(z)), all(diff(id) == 1L),
            identical(record$chain, 1:4), all(record$thin == 1000L),
            all(record$sweeps == 2400000L),
            all(record$seed == 912000 + 100 * match(target, targets) + 0:3))
  list(target = target, y = y, z = z, seeds = record$seed)
}), targets)
saveRDS(panels, args[1], version = 3)
