# Reproduce the report figure from the horizon-level Monte Carlo summary.
args <- commandArgs(trailingOnly = TRUE)
root <- if (length(args) >= 1L) args[[1]] else "validation/results/mc"
output <- if (length(args) >= 2L) args[[2]] else "validation/results/recovery.png"
data <- read.csv(file.path(root, "summary.csv"))
data <- subset(data, grepl("^h[0-9]+$", target))
data$h <- as.integer(sub("^h", "", data$target))
data$mean <- data$truth + data$bias
colors <- c(exofair = "#0072B2", varfair = "#D55E00", joint_ols = "#36816A")
shapes <- c(exofair = 16, varfair = 1, joint_ols = 3)
panels <- data.frame(
  design = c("one_hump", "symmetric_split", "asymmetric_split",
             "two_humps", "symmetric_split", "asymmetric_split"),
  side = c("symmetric", "positive", "positive", "symmetric", "negative", "negative"),
  title = c("One hump", "Symmetric truth, +1 shock", "Asymmetric truth, +1 shock",
            "Two humps", "Symmetric truth, -1 shock", "Asymmetric truth, -1 shock"))
stopifnot(all(panels$design %in% data$design))
limits <- range(c(-1.05, 1.05, data$mean, data$truth), finite = TRUE)
png(output, width = 1740, height = 1020, res = 155, bg = "white")
par(mfrow = c(2, 3), mar = c(2.3, 3.0, 1.6, 0.6), oma = c(2.8, 1.4, 3.4, 0.6),
    mgp = c(1.8, .45, 0), tcl = -.23, las = 1, bty = "l",
    col.axis = "#36434A", col.lab = "#273238", fg = "#5A696F")
for (i in seq_len(nrow(panels))) {
  panel <- panels[i, ]
  part <- data[data$design == panel$design & data$side == panel$side, ]
  truth <- unique(part[c("h", "truth")])
  truth <- truth[order(truth$h), ]
  stopifnot(identical(truth$h, 0:12))
  plot(truth$h, truth$truth, type = "n", xlim = c(-.2, 12.2), ylim = limits,
       xlab = "", ylab = "", axes = FALSE, main = panel$title, cex.main = 1)
  abline(h = seq(-1, 1, .5), col = "#E4E9EB")
  axis(1, at = seq(0, 12, 3))
  axis(2, at = seq(-1, 1, .5))
  box()
  lines(truth$h, truth$truth, col = "#18232A", lwd = 2.7)
  for (method in intersect(names(colors), unique(part$method))) {
    s <- part[part$method == method, ]
    s <- s[order(s$h), ]
    lines(s$h, s$mean, col = colors[[method]], lwd = 1.4)
    points(s$h, s$mean, col = colors[[method]], pch = shapes[[method]], cex = .65)
  }
}
mtext("Mean estimated impulse responses", side = 3, outer = TRUE, line = 1.65,
      font = 2, cex = 1.35, col = "#18232A")
mtext("Response to a unit shock", side = 2, outer = TRUE, line = .05, las = 0, cex = .85)
mtext("Horizon", side = 1, outer = TRUE, line = -.35, cex = .85)
par(fig = c(0, 1, 0, 1), new = TRUE, mar = rep(0, 4), oma = rep(0, 4))
plot.new()
legend("bottom", inset = c(0, .003), horiz = TRUE, bty = "n", lwd = c(2.7, 1.4, 1.4, 1.4),
       pch = c(NA_integer_, unname(shapes)), col = c("#18232A", unname(colors)),
       legend = c("True response", "exofair", "varfair", "Joint OLS"), cex = .92)
invisible(dev.off())
stopifnot(file.exists(output), file.size(output) > 0)
