# Rscript --vanilla validation/corrected/mc_plot.R [comparison directory]
args <- commandArgs(trailingOnly = TRUE)
dir <- if (length(args)) args[1] else "validation/corrected/results"
tab <- read.csv(file.path(dir, "mc_horizon_comparison.csv"))
tab$h <- as.integer(sub("^h", "", tab$target))
panels <- data.frame(
  design = c("one_hump", "two_humps", "symmetric_split", "symmetric_split", "asymmetric_split",
             "asymmetric_split", "asymmetric_two_humps", "asymmetric_two_humps"),
  side = c("symmetric", "symmetric", rep(c("positive", "negative"), 3)),
  title = c("Symmetric, one hump", "Symmetric, two humps", "Symmetric truth, +1 shock",
            "Symmetric truth, -1 shock", "Asymmetric, +1 shock", "Asymmetric, -1 shock",
            "Asymmetric two humps, +1", "Asymmetric two humps, -1")
)
png(file.path(dir, "mc_recovery.png"), width = 2000, height = 1470, res = 148, bg = "white")
par(mfrow = c(4, 4), mar = c(1.8, 2.55, 2.55, .35), oma = c(3, 1.5, 3.1, .55),
    bty = "n", cex = .87, tcl = -.2, mgp = c(1.8, .35, 0), las = 1)
colors <- c("#222C32", "#A24B28", "#006C80")
span <- max(abs(c(tab$truth, tab$truth + tab$bias_original, tab$truth + tab$bias_corrected)))
yrange <- c(-1, 1) * ceiling(span * 10) / 10
for (i in seq_len(nrow(panels))) for (m in c("exofair", "varfair")) {
  p <- panels[i, ]
  z <- tab[tab$design == p$design & tab$side == p$side & tab$method == m, ]
  z <- z[order(z$h), ]
  stopifnot(identical(z$h, 0:12))
  plot(z$h, z$truth, type = "n", axes = FALSE, xlab = "", ylab = "",
       xlim = c(-.2, 12.2), ylim = yrange)
  abline(h = seq(-1, 1, .5), col = "#E1E6E8")
  axis(1, at = seq(0, 12, 3))
  axis(2, at = c(-1, 0, 1))
  lines(z$h, z$truth, lwd = 2.5, col = colors[1])
  lines(z$h, z$truth + z$bias_original, lwd = 1.9, col = colors[2], lty = 2)
  lines(z$h, z$truth + z$bias_corrected, lwd = 1.7, col = colors[3])
  points(z$h, z$truth + z$bias_corrected, pch = 16, cex = .52, col = colors[3])
  mtext(p$title, side = 3, line = 1.32, font = 2, cex = .88)
  sample <- if (m == "exofair") "Observed shocks" else "VAR shocks"
  if (z$matched[1] < z$attempts_corrected[1]) sample <- sprintf("%s (%d matched)", sample, z$matched[1])
  mtext(sample, side = 3, line = .08,
        cex = .76, col = "#42545D")
}
mtext("Mean impulse responses across matched datasets", side = 3, outer = TRUE,
      line = .75, cex = 1.4, font = 2)
mtext("Response to a unit shock", side = 2, outer = TRUE, line = -.1, las = 0, cex = .95)
mtext("Horizon", side = 1, outer = TRUE, line = -.05, cex = .92)
par(oma = rep(0, 4), mar = rep(0, 4), fig = c(0,1,0,1), xaxs = "i", yaxs = "i", new = TRUE)
plot.new()
legend(.5, .013, xjust = .5, yjust = .5, horiz = TRUE, bty = "n", cex = .97,
       legend = c("True response", "Original estimator", "Corrected estimator"),
       lwd = c(2.5, 1.9, 1.7), lty = c(1, 2, 1), pch = c(NA, NA, 16), col = colors)
invisible(dev.off())
