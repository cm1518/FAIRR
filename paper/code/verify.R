# Offline verification of the archived results, before typesetting.
result <- function(key) read.csv(paste0("results/", key, ".csv"))
eq <- function(x, y, tol = 1e-8) {
  stopifnot(length(x) == length(y), all(is.finite(x)), all(is.finite(y)),
            max(abs(c(x) - c(y)) / (1 + abs(c(y)))) < tol)
}
targets <- c("monetary", "fiscal", "technology", "oil")
vars <- c("GDPC1", "UNRATE")
t <- result("timing")
a <- result("support")
inv <- result("inventory")
ev <- result("event")
crit <- result("conditional")
s <- subset(t, target == "average")
stopifnot(nrow(inv) == 245, sum(inv$balanced) == 209, sum(inv$balanced & inv$factors) == 101,
          !anyDuplicated(t[c("design", "target", "series")]),
          nrow(t) == 352L, all(t$lo < t$hi), all(t$se > 0),
          identical(a$target[1:4], targets),
          all(a$n == a$positive + a$negative + a$zero),
          identical(a$n_projection[1:4], c(155L, 212L, 228L, 172L)),
          identical(a$n_distributed[1:4], c(147L, 208L, 232L, 172L)))
avg <- function(k) s$estimate[s$design == k]
eq(avg("prior"), c(-.88346, .43121), 1e-5)
eq(avg("factor_fair_lp"), c(-.93622, .54196), 1e-5)
eq(avg("lagged_pc"), c(-.19841, .05416), 1e-5)
eq(avg("change_pc"), avg("lagged_pc") - avg("factor_fair_lp"))
eq(avg("change_incremental"), avg("pc_and_controls") - avg("factor_fair_controls"))
eq(avg("after_minus_prior"), avg("after") - avg("prior"))
rt <- result("realtime")
stopifnot(nrow(rt) == 180, all(rt$B == 9999), all(rt$lo < rt$hi),
          all(rt$supported == ifelse(rt$period == "full", 9999, 9592)),
          !anyDuplicated(rt[c("period", "series", "design", "target")]))
for (per in unique(rt$period)) for (v in vars) {
  z <- rt[rt$period == per & rt$series == v, ]
  get_rt <- function(k) z$estimate[z$design == k]
  eq(get_rt("forecast") + get_rt("error"), get_rt("actual"))
  eq(get_rt("forecast_pc") + get_rt("error_pc"), get_rt("actual_pc"))
  for (k in unique(z$design)) {
    eq(get_rt(k)[5], mean(get_rt(k)[1:4]))
  }
  eq(z$n[z$design == "forecast" & z$target != "average"],
     if (per == "full") c(149, 174, 190, 171) else c(62, 86, 102, 102))
}
eq(subset(rt, target == "average" & design == "forecast")$estimate,
   c(-.449387, .207915, -.003703, .078334), 1e-6)
for (key in unique(t$design)) for (v in vars) {
  z <- t[t$design == key & t$series == v, ]
  eq(z$estimate[z$target == "average"], mean(z$estimate[z$target %in% targets]))
}
for (v in vars) for (j in c(targets, "average")) {
  x <- ev[ev$target == j & ev$series == v, ]
  y <- t[t$target == j & t$series == v, ]
  stopifnot(identical(x$h, -4:8))
  eq(sum(x$estimate[x$h < 0]), y$estimate[y$design == "prior"])
  eq(sum(x$estimate[x$h %in% 0:3]), y$estimate[y$design == "after"])
}
for (method in c("plain", "lagged")) {
  a <- result(paste0(method, "_paths"))
  p <- result(paste0(method, "_panel"))
  z <- subset(a, kind == "gap" & h == 3)
  stopifnot(nrow(a) == 9L * 11 * 4 * 3, nrow(p) == 836L, all(p$se > 0),
            all(p$pointwise == (p$lo * p$hi > 0)),
            !anyDuplicated(a[c("target","series","kind","h")]),
            !anyDuplicated(p[c("target","series")]), all(p$p_adj >= .05),
            all(p$lo_joint <= 0), all(p$hi_joint >= 0))
  eq(a$estimate[a$kind == "positive"] + a$estimate[a$kind == "negative"],
     a$estimate[a$kind == "gap"])
  eq(p$estimate - p$critical * p$se, p$lo_joint)
  eq(p$estimate + p$critical * p$se, p$hi_joint)
  om <- result(paste0(method, "_tests"))
  stopifnot(nrow(om) == 10, all(om$B == 9999), all(om$p > 0), all(om$p <= 1))
  for (j in c(targets, "all")) {
    x <- if (j == "all") p else p[p$target == j, ]
    vals <- x$estimate / x$se
    eq(om$value[om$target == j], c(sqrt(mean(vals^2)), max(abs(vals))))
  }
  all_p <- subset(om, target == "all")
  eq(all_p$p[2], min(p$p_adj))
  eq(all_p$critical[2], p$critical[1])
  eq(all_p$p[1], if (method == "plain") .1859 else .4543)
  eq(subset(om, target == "oil" & statistic == "rms")$p,
     if (method == "plain") .038 else .3073)
  n <- tapply(p$pointwise, p$target, sum)[targets]
  eq(n, if (method == "plain") c(23, 0, 0, 75) else c(6, 0, 8, 0))
  check <- merge(z, p, by = c("series", "target"))
  eq(check$estimate.x, check$estimate.y)
  design <- if (method == "plain") "factor_fair_lp" else "lagged_pc"
  x <- merge(z, crit[crit$design == design, ], by = c("series", "target"))
  stopifnot(nrow(x) == 8)
  eq(x$estimate.x, x$estimate.y)
}
dec <- result("decomposition")
v <- result("variation")
for (y in vars) for (j in targets) {
  r <- v[v$target == j & v$series == y, ]
  z <- t[t$target == j & t$series == y & t$design == "change_pc", ]
  eq(r$omitted, sum(dec[dec$target == j, y]))
  eq(r$omitted, -z$estimate)
  eq(r$omitted, r$early + r$crisis + r$other)
  stopifnot(r$retained > .81, r$retained < .99)
}
g <- subset(v, series == "GDPC1")
eq(sum(g$early + g$crisis)/sum(g$omitted), .70, .005)
fam <- result("families")
stopifnot(table(fam$family)["all"] == 16, all(fam$lo_joint < fam$hi_joint))
eq(subset(fam, family == "two_changes")$estimate, avg("change_pc"))
j <- result("joint")
stopifnot(all(subset(j, grepl("^(joint|common)_", design))$supported == 9928),
          all(subset(j, !grepl("^(joint|common)_", design))$supported ==
                subset(j, !grepl("^(joint|common)_", design))$B))
for (.env_block in unique(j$block))
  eq(subset(j, block == .env_block & design == "paired_change" &
              target == "average")$estimate, avg("change_pc"))
stopifnot(nrow(result("holdout")) == 48, nrow(result("distributed/panel")) == 836,
          all(result("distributed/panel")$p_adj > .05),
          sum(result("distributed/eight")$p_adj < .05) == 1)
eq(subset(result("unpooled"), method == "direct" & target == "average")$estimate,
   c(-.253, .035), 1e-4)
w <- result("weak_iv")
stopifnot(nrow(w) == 16L, all(w$n == 143L), all(w$margin_min > 0), all(w$min_det > 0),
          all(w$all_real_proven), all(w$max_stat < w$cutoff))
eq(subset(w, controls & lag == 8L)$max_stat, c(5.438, 3.786), 1e-3)
q <- subset(result("pairs"), controls == "lagged")
stopifnot(nrow(q) == 4, all(q$set == "all"), all(is.infinite(q$lo)), all(is.infinite(q$hi)))
critval <- qchisq(.95, 1)
a <- q$denominator^2 - critval * q$var_den
b <- -2 * (q$numerator * q$denominator - critval * q$cov_both)
c0 <- q$numerator^2 - critval * q$var_num
stopifnot(all(a < 0), all(b^2 - 4*a*c0 < 0))
m <- result("measurement_mc")
stopifnot(all(abs(m$gap_mc - m$gap_theory) < 3*m$gap_se),
          all(abs(m$product_mc - .35) < 3*m$product_se))
m <- result("volatility_mc")
stopifnot(all(m$B == 2000), nrow(m) == 24, max(m$mcse) < .009)
eq(m$bias, m$mean - m$truth)
eq(subset(m, kappa == .5 & method == "control_pc")$mean, c(.009, .338), .001)
cv <- result("coverage_mc")
raw <- result("coverage_runs")
stopifnot(nrow(raw) == 2000L, all(cv$n == 500L), all(cv$B == 399L))
for (i in seq_len(nrow(cv))) {
  z <- raw[raw$kappa == cv$kappa[i] & raw$method == cv$method[i], ]
  stopifnot(nrow(z) == cv$n[i], !anyDuplicated(z$i))
  eq(c(mean(z$covered_all), mean(z$pooled_gdp), mean(z$pooled_unemployment),
       mean(z$cover_gdp), mean(z$cover_unemployment)),
     unlist(cv[i, c("coverage","gdp","unemployment","cover_gdp","cover_unemployment")]))
}
pow <- result("power_mc")
runs <- result("power_runs")
stopifnot(nrow(runs) == 2000L, nrow(pow) == 4L, all(pow$n == 500L),
          !anyDuplicated(runs[c("scenario", "i")]))
for (k in seq_len(nrow(pow))) {
  z <- runs[runs$scenario == pow$scenario[k], ]
  eq(c(mean(z$gdp_mean),mean(z$gdp_fourth),mean(z$reject_mean),mean(z$reject_any),
       mean(z$reject_fourth)), unlist(pow[k, 6:10]))
}
eq(pow$reject_mean[1:2], c(.060, .346))
eq(pow$reject_any[1:2], c(.014, .188))
eq(pow$reject_fourth[3:4], c(.016, .044))
wide <- result("wide_mc")
raw_wide <- result("wide_runs")
stopifnot(nrow(wide) == 10, all(wide$n == 500), all(wide$B == 399),
          nrow(raw_wide) == 5000L, all(raw_wide$B == 399L),
          !anyDuplicated(raw_wide[c("i", "scenario", "method")]))
for (k in seq_len(nrow(wide))) {
  z <- subset(raw_wide, scenario == wide$scenario[k] & method == wide$method[k])
  stopifnot(identical(z$i, 1:500))
  eq(c(mean(z$rms > z$rms95), mean(z$maximum > z$maximum95)),
     c(wide$reject_rms[k], wide$reject_maximum[k]))
  if (wide$scenario[k] %in% c("null", "state")) {
    matched <- subset(raw, method == wide$method[k] & kappa == .5*(wide$scenario[k] == "state"))
    eq(z$mean_gdp, matched$pooled_gdp)
  } else if (wide$method[k] == "lagged_pc") {
    matched <- subset(runs, scenario == wide$scenario[k])
    eq(z$mean_gdp, matched$gdp_mean)
    eq(z$oil_gdp, matched$gdp_fourth)
  }
}
for (which_test in c("reject_rms", "reject_maximum")) {
  z <- subset(wide, method == "lagged_pc")
  eq(z[match(c("null", "state", "widespread", "one", "large"), z$scenario), which_test],
     if (which_test == "reject_rms") c(.018,.010,.492,.052,.176) else c(.024,.014,.546,.122,.420))
}
st <- read.csv("data/crc/tables/status.csv")
stopifnot(nrow(st) == 192L, all(st$state == "returned"), sum(st$passed) == 77L,
          sum(st$iter == 2400000) == 120L, sum(st$iter == 4000000) == 72L,
          length(unique(st$data_seed)) == 6L)
eq(table(st$input, st$passed)[, "TRUE"], c(51, 26))
eq(table(st$arm, st$passed)[c("baseline","column","transport","both"), "TRUE"],
   c(20,20,19,18))
for (j in targets) {
  a <- result(paste0("posterior_", j, "_observed_2400000"))
  b <- result(paste0("orientation_", j, "_observed_2400000"))
  gap <- subset(a, check == "primary")
  stopifnot(nrow(b) == 4, length(unique(b$seed)) == 4,
            all(b$sweeps == 2400000), all(b$thin == 1000),
            nrow(gap) == 2, identical(gap$series, vars),
            all(gap$h == 3), all(gap$cumulative), !any(gap$pass),
            nrow(subset(a, check == "crc")) == 6)
  if (j %in% c("monetary", "oil")) {
    eq(b$switches, numeric(4))
    eq(sort(b$negative_fraction), c(0, 0, 0, 1))
  }
  eq(a$mean, rowMeans(a[c("first","second","third","fourth")]))
  ok <- with(a, is.finite(rhat) & is.finite(bulk) & is.finite(tail) &
                  rhat < 1.01 & pmin(bulk, tail) >= 400)
  stopifnot(identical(ok, a$pass))
}
cat("Archived estimates, date ranges, bands, IV sets, sampler comparisons and Monte Carlos verified.\n")
