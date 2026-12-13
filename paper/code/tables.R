# Numerical rows only. The TeX sources supply captions, units and column names.
read_result <- function(file) read.csv(paste0("results/", file, ".csv"))
targets <- c("monetary", "fiscal", "technology", "oil")
label <- c(monetary = "Monetary", fiscal = "Fiscal", technology = "Technology", oil = "Oil",
           average = "Mean", bs = "Bauer--Swanson", jk = "Jaroci\\'nski--Karadi",
           bzp = "Ben Zeev--Pappa", bzk = "Ben Zeev--Khan", shock = "Recovered oil news",
           surprise = "OPEC surprise")
outcomes <- c("GDPC1", "UNRATE")
math <- function(a) paste0("$", a, "$")
fmt <- function(x, n = 2L) {
  stopifnot(all(is.finite(x)))
  sprintf(paste0("%.", n, "f"), ifelse(abs(x) < .5 * 10^(-n), 0, x))
}
num <- function(x, n = 2L) math(fmt(x, n))
pct <- function(x, n = 0L) paste0(fmt(100*x, n), "\\%")
bounds <- function(lo, hi) math(paste0("[", fmt(lo), ", ", fmt(hi), "]"))
interval <- function(x) bounds(x$lo, x$hi)
row <- function(...) paste0(paste(c(...), collapse = " & "), " \\\\")
emit <- function(name, lines) {
  stopifnot(length(lines) > 0L, !any(grepl("NaN|Inf|\\bNA\\b", lines)))
  writeLines(unname(lines), paste0("tables/", name, ".tex"))
}
each <- function(keys, fn) unlist(lapply(keys, fn), use.names = FALSE)
one <- function(df) {
  stopifnot(nrow(df) == 1L)
  df
}
t <- read_result("timing")
a <- read_result("support")
v <- read_result("variation")
emit("sample", each(targets, function(j) {
  b <- one(a[a$target == j, ])
  n <- one(subset(t, design == "lagged_pc" & series == "GDPC1" & target == j))$n
  keep <- one(subset(v, target == j & series == "GDPC1"))$retained
  row(label[j], paste0(b$first, "--", b$last), b$positive, b$zero, b$negative,
      n, b$extreme, pct(b$largest_share, 1), pct(keep, 1))
}))
links <- c(monetary = "Federal funds rate", fiscal = "Government purchases",
           technology = "Output per hour", oil = "Crude oil price")
q <- subset(read_result("reference"), kind == "slope" &
              ifelse(target == "fiscal", h == 7, h == 0))
emit("links", each(targets, function(j) {
  u <- one(subset(q, target == j & model == "raw"))
  c <- one(subset(q, target == j & model == "common"))
  row(label[j], links[j], u$h, num(u$estimate), interval(u), num(c$estimate), interval(c))
}))

pool_rows <- function(d, key, labs) {
  each(seq_along(key), function(i) {
    cells <- each(outcomes, function(y) {
      a <- one(d[d$series == y & d$design == key[i] & d$target == "average", ])
      c(num(a$estimate), interval(a))
    })
    row(labs[i], cells)
  })
}
emit("means", c(pool_rows(t, c("prior", "after", "after_minus_prior"),
                                c("Year before", "Year after", "After less before")),
                "\\midrule",
                pool_rows(t, c("factor_fair_lp", "factor_fair_controls", "lagged_pc",
                               "pc_and_controls", "change_pc", "change_incremental"),
                          c("No controls", "Seven aggregates", "Five factors", "Both sets",
                            "Factors less no controls", "Both less aggregates"))))

rt <- read_result("realtime")
sp <- subset(rt, period == "full")
late <- subset(rt, period == "gdp_era")
rt_rows <- pool_rows(sp, c("forecast", "actual", "error"),
                     c("Forecast", "Realization", "Forecast error"))
emit("survey", c(rt_rows, "\\midrule",
  pool_rows(sp, c("actual_spf", "actual_pc", "actual_both"),
            c("Control for forecasts", "Control for factors", "Control for both")),
  "\\midrule",
  pool_rows(late, c("forecast", "actual", "error"),
            c("Forecast, GDP era", "Realization, GDP era", "Forecast error, GDP era"))))
emit("survey-short", c(rt_rows, "\\midrule",
  pool_rows(late, "forecast", "Forecast since 1992")))

d <- subset(read_result("lagged_paths"), h == 3 & series %in% outcomes)
b <- subset(read_result("conditional"), design == "lagged_pc")
emit("responses", each(targets, function(j) {
  cells <- each(outcomes, function(y) {
    z <- d[d$series == y & d$target == j, ]
    a <- one(b[b$series == y & b$target == j, ])
    est <- z$estimate[match(c("positive", "negative", "gap"), z$kind)]
    stopifnot(abs(sum(est[1:2]) - a$estimate) < 1e-10, abs(est[3] - a$estimate) < 1e-10)
    c(num(est), bounds(a$lo_joint, a$hi_joint))
  })
  row(label[j], cells)
}))
emit("response-short", each(targets, function(j) {
  z <- d[d$series == "GDPC1" & d$target == j, ]
  a <- one(b[b$series == "GDPC1" & b$target == j, ])
  row(label[j], num(z$estimate[match(c("positive", "negative", "gap"), z$kind)]),
      bounds(a$lo_joint, a$hi_joint))
}))

jnt <- subset(read_result("joint"), block == 8)
uu <- read_result("unpooled")
uu$design <- uu$method
emit("alternatives", c(pool_rows(jnt, c("common_plain", "common_lagged", "joint_plain",
                                         "joint_lagged"),
        c("One at a time", "One at a time, factors", "Together", "Together, factors")),
      "\\midrule",
      pool_rows(jnt, c("interaction", "squared_pc", "pc_plus_history"),
                c("Shock $\\times$ factors", "Squared factors", "Two lags of news")),
      "\\midrule",
      pool_rows(uu, c("direct", "odd_size", "quadratic", "two_lags", "four_lags"),
                c("Unrestricted", "Add $x|x|$", "Add $x^2/2$", "Two factor lags", "Four factor lags"))))
emit("other", each(c("bs", "jk", "bzp", "bzk", "shock", "surprise"), function(j) {
  z <- t[t$design == "lagged_pc" & t$target == j, ]
  cells <- each(outcomes, function(y) {
    x <- one(z[z$series == y, ])
    c(num(x$estimate), interval(x))
  })
  row(label[j], unique(z$n), cells)
}))
perf <- subset(read_result("holdout"), folds == 6L)
emit("holdout", each(targets, function(j) {
  cells <- each(outcomes, function(y) {
    x <- perf[perf$target == j & perf$series == y, ]
    num(x$gain_percent[match(c(FALSE, TRUE), x$controls)], 1)
  })
  row(label[j], cells)
}))
alt <- subset(read_result("robustness"), h == 3 & target %in% targets)
designs <- c(baseline = "Five factors", r2 = "Two factors", r3 = "Three factors",
             r8 = "Eight factors", r12 = "Twelve factors", all_series = "Extract from 209 series",
             free_lags = "Unrestricted responses by horizon", twelve_lags = "Twelve lags",
             sixteen_lags = "Sixteen lags", one_control = "Control for first factor",
             two_controls = "Control for first two factors", pc_lags_2 = "Two lags of factors",
             pc_lags_4 = "Four lags of factors", largest = "Omit largest observation",
             early1980s = "Omit 1980Q1--1982Q4", crisis = "Omit 2007Q4--2009Q2",
             both_episodes = "Omit both episodes")
emit("robust", each(names(designs), function(key) {
  cells <- each(outcomes, function(y) {
    a <- alt[alt$method == key & alt$series == y, ]
    stopifnot(nrow(a) == 8L)
    num(tapply(a$gap, a$adjusted, mean))
  })
  row(designs[key], cells)
}))

counts <- lapply(c("plain", "lagged"), function(nm) read_result(paste0(nm, "_panel")))
emit("counts", each(c(targets, "average"), function(j) {
  cells <- each(counts, function(x) {
    z <- if (j == "average") x else x[x$target == j, ]
    c(sum(z$pointwise), sum(z$p_adj < .05))
  })
  row(if (j == "average") "Total" else label[j], cells)
}))

mc <- read_result("volatility_mc")
emit("volatility", each(c(0, .5), function(k) each(c(0, .35), function(tr) {
  m <- subset(mc, kappa == k & truth == tr)
  cells <- each(c("direct_free", "factor_fair", "projection", "control_pc",
                  "control_innovation"), function(method_name) {
    a <- one(m[m$method == method_name, ])
    c(num(a$mean), num(a$rmse))
  })
  row(num(k, 1), num(tr), cells)
})))
n <- read.csv("data/crc/tables/fits.csv")
variants <- c(baseline = "Baseline", column = "Add column", transport = "Add transport",
              both = "Add both")
emit("crc", each(c(names(variants), "total"), function(j) {
  z <- if (j == "total") n else n[n$arm == j, ]
  counts <- each(c("observed", "two_weak", "all"), function(k) {
    u <- if (k == "all") z else z[z$input == k, ]
    paste0(sum(u$passed), "/", sum(u$planned))
  })
  row(if (j == "total") "Total" else variants[j], counts)
}))
recovery <- subset(read.csv("data/crc/tables/recovery.csv"),
                   arm == "baseline" & truth_design == estimator &
                     kind == "contrast" & role == "activity_target")
emit("recovery", each(seq_len(nrow(recovery)), function(i) {
  a <- recovery[i, ]
  row(if (a$estimator == "recursive") "Recursive" else "Dense",
      if (a$input == "observed") "Observed" else "Two readings", num(a$truth, 2),
      num(a$mean, 3), num(a$rmse, 3), paste0(round(a$coverage * a$n), "/", a$n))
}))
cv <- read_result("coverage_mc")
cv <- cv[order(cv$kappa, cv$method == "lagged_pc"), ]
stopifnot(nrow(cv) == 4L)
emit("coverage", each(seq_len(nrow(cv)), function(i) {
  a <- cv[i, ]
  row(num(a$kappa, 1), if (a$method == "plain") "None" else "Five factors",
      num(a$gdp, 3), pct(a$cover_gdp, 1), num(a$unemployment, 3),
      pct(a$cover_unemployment, 1), pct(a$coverage, 1))
}))
pw <- read_result("power_mc")
scenario <- c(null = "All zero", widespread = "All four $-0.35$",
              one = "Only oil $-0.35$", large = "Only oil $-0.60$")
stopifnot(identical(pw$scenario, names(scenario)))
power_rows <- function(short) each(seq_len(nrow(pw)), function(i) {
  a <- pw[i, ]
  cells <- pct(c(a$reject_mean, a$reject_any, a$reject_fourth), 1)
  estimates <- if (!short) c(num(a$truth_mean, 4), num(c(a$mean, a$fourth), 3))
  row(scenario[i], estimates, cells)
})
emit("power", power_rows(FALSE))
emit("power-short", power_rows(TRUE))
wide <- read_result("wide_mc")
emit("wide", each(c("null", "state", "widespread", "one", "large"), function(key) {
  cells <- each(c("plain", "lagged_pc"), function(m) {
    a <- one(wide[wide$scenario == key & wide$method == m, ])
    pct(c(a$reject_rms, a$reject_maximum), 1)
  })
  row(if (key == "state") "All zero" else scenario[key],
      num(if (key == "state") .5 else 0, 1), cells)
}))
files <- paste0("results/posterior_", targets, "_observed_2400000.csv")
stopifnot(all(file.exists(files)))
post <- do.call(rbind, lapply(files, read.csv))
emit("chains", each(targets, function(j) {
  z <- post[post$target == j & post$check == "primary", ]
  cells <- each(outcomes, function(y) {
    a <- one(z[z$series == y, ])
    r <- range(a[, c("first", "second", "third", "fourth")])
    c(bounds(r[1], r[2]), num(a$rhat), num(a$bulk, 1))
  })
  row(label[j], cells)
}))
