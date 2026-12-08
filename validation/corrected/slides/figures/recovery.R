# From the slides folder: Rscript --vanilla figures/recovery.R
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
figure_dir <- dirname(normalizePath(script))
data <- read.csv(file.path(figure_dir, "../data/mc_horizon_comparison.csv"))
data <- subset(data, design == "asymmetric_split" & method == "exofair")
data$horizon <- as.integer(sub("^h", "", data$target))
data <- data[order(data$horizon), ]
stopifnot(nrow(data) == 26L, all(data$matched == 64L),
          all(abs(data$mean_estimate_original - data$truth - data$bias_original) < 1e-12),
          all(abs(data$mean_estimate_corrected - data$truth - data$bias_corrected) < 1e-12))

ink <- "#11343C"
teal <- "#00796F"
rust <- "#AC5235"
series <- c("truth", "mean_estimate_original", "mean_estimate_corrected")
yrange <- c(-0.69, 1.10)
stopifnot(all(range(unlist(data[series])) >= yrange[1]),
          all(range(unlist(data[series])) <= yrange[2]))

pdf(file.path(figure_dir, "recovery.pdf"), width = 14 / 2.54, height = 4.1 / 2.54,
    pointsize = 9, family = "Helvetica", useDingbats = FALSE)
par(mfrow = c(1, 2), omi = c(.19, .01, 0, .01), mai = c(.34, .37, .18, .08),
    bty = "n", las = 1, tcl = -.17, mgp = c(.9, .17, 0), fg = ink,
    col.axis = ink, col.lab = ink, xaxs = "i", yaxs = "i")
for (side in c("positive", "negative")) {
  panel <- data[data$side == side, ]
  stopifnot(identical(panel$horizon, 0:12))
  plot.new()
  plot.window(xlim = c(-.15, 12.15), ylim = yrange)
  abline(h = c(-.5, .5, 1), col = "#E1E9E9", lwd = .7)
  abline(h = 0, col = "#A3B6B8", lwd = 1)
  axis(1, at = c(0, 3, 6, 9, 12), cex.axis = .88, col = "#9DAEB0", lwd = .7)
  axis(2, at = c(-.5, 0, .5, 1), labels = c("-0.5", "0", "0.5", "1"),
       cex.axis = .88, tick = FALSE)
  mtext(if (side == "positive") "+1 shock" else "-1 shock", side = 3,
        line = .03, adj = 0, font = 2, cex = 1.06, col = ink)
  mtext("Horizon", side = 1, line = .93, cex = .89, col = ink)
  lines(panel$horizon, panel$truth, col = ink, lwd = 2.3)
  lines(panel$horizon, panel$mean_estimate_original, col = rust, lty = "42", lwd = 1.9)
  lines(panel$horizon, panel$mean_estimate_corrected, col = teal, lwd = 1.7)
  points(panel$horizon, panel$mean_estimate_corrected, col = teal, pch = 16, cex = .34)
}
par(omi = rep(0, 4), mai = rep(0, 4), fig = c(0, 1, 0, 1), new = TRUE)
plot.new()
plot.window(xlim = c(0, 1), ylim = c(0, 1))
legend(.5, .055, c("True response", "Original mean", "Corrected mean"),
       xjust = .5, yjust = .5, horiz = TRUE, bty = "n", text.col = ink,
       col = c(ink, rust, teal), lty = c("solid", "42", "solid"),
       lwd = c(2.3, 1.9, 1.7), pch = c(NA, NA, 16), pt.cex = .45, cex = .9,
       seg.len = 2, x.intersp = .55)
invisible(dev.off())
