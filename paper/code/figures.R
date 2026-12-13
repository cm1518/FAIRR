# Generate the vector figures used by the article and seminar. No raw panel,
# locally cached draws or external graphics are needed at typesetting time.
read_result <- function(file) read.csv(paste0("results/", file, ".csv"))
ink <- "#17344B"
muted <- "#485E6B"
rule <- "#CDD7DB"
light <- "#E4EBEE"
teal <- "#00746C"
rust <- "#B24C27"
gold <- "#BF8321"
targets <- c("monetary", "fiscal", "technology", "oil")
labels <- c("Monetary", "Fiscal", "Technology", "Oil", "Mean")
outcomes <- c("GDPC1", "UNRATE")
open_figure <- function(file, height, width = 9.1, size = 13) {
  pdf(paste0("figures/", file, ".pdf"), width, height, pointsize = size, family = "Helvetica",
      title = "", useDingbats = FALSE, bg = "white", timestamp = FALSE, producer = FALSE)
  par(xaxs = "i", yaxs = "i", bty = "n", col = ink, col.axis = muted, fg = ink, las = 1,
      mgp = c(1.5, .45, 0), tcl = -.17)
}
grid_plot <- function(xlim, ylim) {
  plot.new()
  plot.window(xlim, ylim)
}
ticks <- function(side, at, labels = at, ...) {
  axis(side, at, labels = labels, col = NA, col.ticks = NA, lwd = 0, lwd.ticks = 0,
       cex.axis = .88, ...)
}
heading <- function(name, line = .8, cex = 1) {
  mtext(name, 3, adj = 0, font = 2, line = line, cex = cex, col = ink)
}
key <- function(names, colors, pch, lty = NULL, cex = .94) {
  par(mar = rep(0, 4), cex = 1)
  grid_plot(c(0, 1), c(0, 1))
  legend(.5, .49, names, xjust = .5, yjust = .5, bty = "n", col = colors, pch = pch,
         lty = lty, lwd = if (is.null(lty)) NULL else 2, text.col = ink,
         horiz = TRUE, x.intersp = .86, cex = cex, pt.cex = 1.08)
}
close_figure <- function() invisible(dev.off())

timing_figure <- function() {
  d <- subset(read_result("event"), target == "average")
  open_figure("timing", 3.75)
  layout(matrix(1:2, 1))
  for (j in 1:2) {
    a <- d[d$series == outcomes[j], ]
    par(mar = c(3, 3.05, 2.55, .8))
    yl <- if (j == 1) c(-.68, .34) else c(-.145, .296)
    yt <- if (j == 1) seq(-.6, .3, .3) else seq(-.1, .2, .1)
    grid_plot(c(-4.35, 8.35), yl)
    abline(h = yt, col = light)
    before <- a$h < 0
    shade <- function(k, fill) {
      polygon(c(a$h[k], rev(a$h[k])), c(a$lo[k], rev(a$hi[k])), border = NA, col = fill)
    }
    shade(which(before), "#F6DED2")
    shade(which(!before), "#D6ECE8")
    abline(h = 0, col = muted, lwd = 1)
    abline(v = -.5, col = ink, lty = 3, lwd = 1.35)
    lines(a$h, a$estimate, lwd = 2.3, col = ink)
    points(a$h, a$estimate, col = ifelse(before, rust, teal), pch = 16, cex = 1.1)
    ticks(1, seq(-4, 8, 2))
    ticks(2, yt, sprintf("%.1f", yt))
    heading(c("GDP growth", "Change in unemployment")[j])
    mtext(c("Log points", "Percentage points")[j], 3, line = .85, adj = 1, cex = .82, col = muted)
    mtext("Quarters from the shock", 1, line = 1.75, cex = .9, col = muted)
  }
  close_figure()
}

gaps_figure <- function() {
  t <- read_result("timing")
  open_figure("gaps", 4.4)
  layout(rbind(c(1, 2), c(3, 3)), widths = c(1.23, 1), heights = c(8, 1.1))
  for (j in 1:2) {
    par(mar = c(1.8, if (j == 1) 5.7 else 1.15, 2, .5), cex = 1)
    xl <- if (j == 1) c(-3.38, 1.35) else c(-.61, 1.91)
    xt <- if (j == 1) -3:1 else seq(-.5, 1.5, .5)
    grid_plot(xl, c(.45, 5.56))
    rect(xl[1], .48, xl[2], 1.5, border = NA, col = "#F0F4F5")
    abline(v = xt, col = light)
    abline(v = 0, col = muted, lwd = 1.25)
    if (j == 1) {
      for (i in 1:5) mtext(labels[i], 2, at = 6 - i, line = .5, col = ink, cex = .91,
                           font = if (i == 5) 2 else 1)
    }
    for (k in 1:2) {
      d <- t[t$series == outcomes[j] & t$design == c("factor_fair_lp", "lagged_pc")[k], ]
      a <- d[match(c(targets, "average"), d$target), ]
      y <- 5:1 + c(.145, -.145)[k]
      color <- c(rust, teal)[k]
      segments(a$lo, y, a$hi, y, col = color, lwd = 1.8)
      points(a$estimate, y, pch = c(15, 16)[k], cex = 1.12, col = color)
    }
    ticks(1, xt)
    heading(c("GDP  (log points)", "Unemployment  (percentage points)")[j], cex = .98)
  }
  key(c("No controls", "Five lagged factors"), c(rust, teal), c(15, 16))
  close_figure()
}

branches_figure <- function() {
  d <- read_result("lagged_paths")
  open_figure("branches", 5.4, width = 10.6, size = 13.5)
  layout(rbind(1:4, 5:8, rep(9, 4)), heights = c(4.2, 4.2, 1.1),
         widths = c(1.36, rep(1, 3)))
  for (j in 1:2) for (i in 1:4) {
    par(mar = c(1.55, if (i == 1) 4.25 else .39, if (j == 1) 2.05 else .45, .38),
        cex = .95, mex = .94)
    yl <- if (j == 1) c(-2.65, 1.8) else c(-.85, 1.12)
    yt <- if (j == 1) -2:1 else c(-.5, 0, .5, 1)
    grid_plot(c(-.35, 8.35), yl)
    abline(h = yt, col = light)
    temp <- d[d$target == targets[i] & d$series == outcomes[j], ]
    for (k in 1:2) {
      a <- temp[temp$kind == c("positive", "negative")[k], ]
      polygon(c(a$h, rev(a$h)), c(a$lo, rev(a$hi)), border = NA,
              col = adjustcolor(c(teal, rust)[k], .12))
    }
    abline(h = 0, col = muted, lwd = 1.05)
    abline(v = 3, col = muted, lty = 3)
    for (k in 1:2) {
      a <- temp[temp$kind == c("positive", "negative")[k], ]
      lines(a$h, a$estimate, lty = k, lwd = 2.2, col = c(teal, rust)[k])
      points(3, a$estimate[a$h == 3], pch = c(16, 15)[k], col = c(teal, rust)[k], cex = .98)
    }
    if (i == 1) {
      ticks(2, yt)
      mtext(c("GDP", "Unemployment")[j], 2, las = 0, font = 2, line = 2.5, cex = .9)
    }
    ticks(1, c(0, 2, 4, 6, 8))
    if (j == 1) heading(labels[i], cex = .98)
  }
  key(c("Response to +1", "Response to -1"), c(teal, rust), c(16, 15), c(1, 2))
  close_figure()
}

episode_figure <- function() {
  d <- read_result("variation")
  open_figure("episodes", 4.12)
  layout(rbind(c(1, 2), c(3, 3)), widths = c(1.26, 1), heights = c(7, 1.2))
  for (j in 1:2) {
    par(mar = c(1.74, if (j == 1) 5.7 else 1.15, 2, .55), cex = 1)
    a <- d[d$series == outcomes[j], c("early", "crisis", "other")]
    a <- rbind(a, colMeans(a))
    if (j == 1) a <- -a
    xl <- if (j == 1) c(-.025, 1.31) else c(-.02, .82)
    grid_plot(xl, c(.45, 5.55))
    xt <- if (j == 1) seq(0, 1.2, .3) else seq(0, .8, .2)
    abline(v = xt, col = light)
    abline(v = 0, col = muted, lwd = .9)
    z <- matrix(0, 5, 2)
    yy <- 5:1
    for (k in 1:3) {
      pos <- a[, k] >= 0
      st <- ifelse(pos, z[, 1], z[, 2])
      en <- st + a[, k]
      rect(st, yy - .26, en, yy + .26, border = NA, col = c(ink, rust, "#7DABA5")[k])
      z[pos, 1] <- en[pos]
      z[!pos, 2] <- en[!pos]
    }
    if (j == 1) for (i in 1:5) mtext(labels[i], 2, at = 6 - i, line = .5, col = ink,
                                     cex = .92, font = if (i == 5) 2 else 1)
    ticks(1, xt)
    heading(c("Increase in GDP gap", "Fall in unemployment gap")[j])
  }
  key(c("1980 Q1 to 1982 Q4", "2007 Q4 to 2009 Q2", "Other dates"),
      c(ink, rust, "#7DABA5"), rep(15, 3), cex = .92)
  close_figure()
}

proxy_figure <- function() {
  open_figure("reliability", 4.0, width = 6.8, size = 13)
  par(mar = c(3.1, 3.35, 2.05, .7))
  grid_plot(c(-.02, 1.025), c(-.04, 1.04))
  rho <- seq(0, 1, length.out = 501)
  r <- sqrt(rho)
  attenuation <- (2 / pi) * (sqrt(1 - rho) + r * asin(r) - 1) / (1 - 2 / pi)
  at <- seq(0, 1, .25)
  abline(h = at, col = light)
  segments(.25, 0, .25, .5, col = muted, lty = 3)
  lines(rho, r, lty = 2, lwd = 2.6, col = ink)
  lines(rho, attenuation, lwd = 2.8, col = teal)
  points(rep(.25, 2), c(.5, attenuation[126]), pch = c(15, 16), col = c(ink, teal))
  text(.25, .5, "0.50", pos = 2, font = 2, col = ink, cex = .92)
  text(.25, attenuation[126], "0.22", pos = 2, font = 2, col = teal, cex = .92)
  text(.49, .825, "Signed slope", col = ink, font = 2, cex = .96)
  text(.745, .516, "Sign gap", col = teal, font = 2, cex = .96)
  ticks(1, at)
  ticks(2, at)
  heading("Fraction of structural coefficient retained", cex = .96)
  mtext("Reliability of a single reading", 1, line = 1.85, col = muted, cex = .94)
  close_figure()
}

simulation_figure <- function() {
  a <- subset(read_result("volatility_mc"), kappa == .5)
  open_figure("simulation", 3.85)
  layout(rbind(c(1, 2), c(3, 3)), widths = c(1.32, 1), heights = c(6.8, 1.2))
  for (j in 1:2) {
    par(mar = c(1.8, if (j == 1) 7.4 else 1.35, 2.2, .8), cex = 1)
    grid_plot(c(-.76, .56), c(.4, 3.6))
    t <- c(0, .35)[j]
    xt <- seq(-.6, .4, .2)
    abline(v = xt, col = light)
    abline(v = t, col = ink, lty = 2, lwd = 1.8)
    b <- a[a$truth == t, ]
    m <- b[match(c("projection", "control_pc", "control_innovation"), b$method), ]
    y <- 3:1
    col <- c(rust, teal, muted)
    segments(m$mean - 1.96 * m$mcse, y, m$mean + 1.96 * m$mcse, y, col = col, lwd = 3)
    points(m$mean, y, col = col, pch = c(15, 16, 17), cex = 1.14)
    text(ifelse(m$mean > -.1, m$mean - .165, m$mean + .165), y,
         sprintf("%.3f", m$mean), font = 2, col = col, cex = .89)
    if (j == 1) ticks(2, 3:1, c("No controls", "Lagged factors", "Known state"))
    ticks(1, xt, sprintf("%.1f", xt))
    heading(c("Symmetric response", "True gap of 0.35")[j])
  }
  par(mar = rep(0, 4), cex = 1)
  grid_plot(0:1, 0:1)
  legend(.5, .48, "True one-year gap", lty = 2, xjust = .5, yjust = .5, bty = "n",
         text.col = ink, lwd = 1.8, col = ink, cex = .91)
  close_figure()
}

for (draw in list(timing_figure, gaps_figure, branches_figure, episode_figure,
                  proxy_figure, simulation_figure)) draw()
