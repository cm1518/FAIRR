# Calendar block bootstrap for the alternative distributed lag estimates.
source("code/panel.R")
source("code/projection.R")
args <- commandArgs(trailingOnly = TRUE)
B <- if (length(args)) as.integer(args[1]) else 9999L
block <- if (length(args) > 1L) as.integer(args[2]) else 8L
stopifnot(B >= 2L, block %in% c(4L, 8L, 12L, 16L))
label <- paste(block, B, sep = "_")
main <- block == 8L && B == 9999L
set.seed(160706L + block)
p <- load_panel()
dir.create("results/distributed", recursive = TRUE, showWarnings = FALSE)
n <- nrow(p$y)
headline <- c("GDPC1", "UNRATE")
alt <- c("bs", "bzp", "bzk", "jk")
all_shocks <- c(targets, alt)
point <- estimate(p, shocks = all_shocks, direct = TRUE)
paths <- point[, outcomes, , , , drop = FALSE]
wide <- point["3", , "gap", targets, "factor", drop = FALSE]
key <- point["3", headline, "gap", targets, "factor", drop = FALSE]
draws <- function(x) array(NA_real_, c(dim(x), B))
raw_paths <- draws(paths)
raw_wide <- draws(wide)
raw_key <- draws(key)
for (i in seq_len(B)) {
  w <- calendar_weights(n, block)
  tmp <- estimate(p, shocks = all_shocks, w = w, direct = TRUE)
  raw_paths[, , , , , i] <- tmp[, outcomes, , , ]
  raw_wide[, , , , , i] <- tmp["3", , "gap", targets, "factor"]
  raw_key[, , , , , i] <- tmp["3", headline, "gap", targets, "factor"]
  if (i %% 500L == 0L) cat(label, i, "\n")
}
out <- intervals(paths, raw_paths)
joint <- simultaneous(key, raw_key)
family <- simultaneous(wide, raw_wide)
# The arithmetic mean gives each shock one vote. Draws resample shared calendar
# dates together, preserving dependencies across overlapping shock samples.
average <- function(x) apply(x, c(2, 3, 5), mean)
pool <- average(paths["3", , , targets, , drop = FALSE])
pooldraws <- apply(raw_paths[1L + 3L, , , 1:4, , , drop = FALSE], c(2, 3, 5, 6), mean)
pooled <- intervals(pool, pooldraws)
if (main) {
  write.csv(out, "results/distributed/paths.csv", row.names = FALSE)
  write.csv(joint, "results/distributed/eight.csv", row.names = FALSE)
  write.csv(family, "results/distributed/panel.csv", row.names = FALSE)
  write.csv(pooled, "results/distributed/pooled.csv", row.names = FALSE)
  write.csv(p$inventory, "results/inventory.csv", row.names = FALSE)
  saveRDS(list(paths = raw_paths, wide = raw_wide, key = raw_key),
          file.path("cache", paste0("bootstrap_", label, ".rds")), compress = FALSE)
}
sub <- subset(out, model == "factor" & kind == "gap" & h == "3" &
                series %in% headline & target %in% targets)
res <- merge(sub, joint[, c("series", "target", "lo_joint", "hi_joint", "p_adj")],
             by = c("series", "target"), sort = FALSE)
write.csv(data.frame(block, B, res), file.path(if (B >= 1999L) "results/distributed" else "cache",
            paste0("inference_", label, ".csv")), row.names = FALSE)
print(res[, c("series", "target", "estimate", "se", "lo", "hi", "lo_joint", "hi_joint", "p_adj")])
print(subset(pooled, model == "factor" & kind == "gap" & series %in% headline))
print(table(family$target, family$p_adj < .05))
