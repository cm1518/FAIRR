library(FAIRR)
near <- function(x, y, tol = 1e-8) stopifnot(isTRUE(all.equal(as.numeric(x), as.numeric(y), tolerance = tol)))
bad <- function(expr) inherits(tryCatch(expr, error = identity), "error")
set.seed(1807)
q <- rnorm(40000)
M <- cbind(first = 2 + .8*q + .6*rnorm(length(q)),
           second = -4 - 2*q + 1.5*rnorm(length(q)))
proxy <- fair_proxy(M, reliability = c(.64, NA), reliability_prior = c(1, 2),
                    direction = c(1, -1), center = c(2, -4), scale = c(1, 2.5))
prep <- getFromNamespace("fair_proxy_prepare", "FAIRR")(proxy)
near(prep$m[, 1], M[, 1]-2)
near(prep$m[, 2], (M[, 2]+4)/2.5)
near(prep$reliability_prior[2, ], c(1, 2))
stopifnot(bad(fair_proxy(M)), bad(fair_proxy(M, reliability = 1)),
          bad(fair_proxy(M, reliability_prior = c(0, 1))),
          bad(fair_proxy(M, reliability = .5, direction = c(1, 0))),
          bad(fair_proxy(c(NA_real_, NA_real_), reliability = .5)),
          bad(fair_proxy(c(-Inf, 1, 2), reliability = .4)))

# A population sign contrast of 0.7 occurs one date after the shock.
y <- c(0, head(q + .35*abs(q), -1L)) + .4*rnorm(length(q))
check <- fair_proxy_moment(y, proxy, H = 3)
truth <- c(0, .7, 0, 0)
mcse <- (check$hi1-check$lo1)/(2*qnorm(.975))
stopifnot(all(check$set == "bounded"), all(abs(check$estimate-truth) < 4*mcse))
altered <- cbind(101 - M[, 1]*3, M[, 2]*.008 - 7)
rescaled <- fair_proxy_moment(y, altered, H = 3)
near(check$estimate, rescaled$estimate)
near(check$lo1, rescaled$lo1)

# Extreme common changes of proxy units used to overflow the discriminant
# or silently turn a disjoint confidence set into the entire real line.
set.seed(311)
panel <- matrix(rnorm(120), 40)
readings <- matrix(rnorm(80), 40)
baseline <- fair_proxy_moment(panel, readings, 2)
stopifnot("disjoint" %in% baseline$set)
for (unit in c(1e40, 1e-50)) {
  changed <- fair_proxy_moment(panel, unit*readings, 2)
  stopifnot(identical(changed$set, baseline$set),
            identical(changed$weak_denominator, baseline$weak_denominator))
  for (key in c("estimate", "lo1", "hi1", "lo2", "hi2")) near(changed[[key]], baseline[[key]])
  for (key in c("numerator", "denominator", "se_numerator", "se_denominator")) {
    near(changed[[key]]/unit^2, baseline[[key]])
  }
  near(changed$cov_num_den/unit^4, baseline$cov_num_den)
}
extreme <- fair_proxy_moment(y, proxy, 0, level = 1-.Machine$double.eps/2)
stopifnot(extreme$set == "bounded", !extreme$weak_denominator)

# Independent finite-difference covariance of centered sample moments under
# perturbation of observation weights. Missing dates make the calendar HAC
# differ from a HAC on adjacent complete rows.
m <- M[1:23, ]
m[c(1, 7, 8), 1] <- NA_real_
m[c(5, 9), 2] <- NA_real_
Y <- y[1:23]
Y[18] <- NA_real_
h <- 2L
tr <- cbind(m[1:21, ], Y[(1:21)+h])
ok <- complete.cases(tr)
x <- tr[ok, ]
n <- nrow(x)
moments <- function(weights) {
  weights <- weights / sum(weights)
  centered <- sweep(x, 2, colSums(x*weights), "-")
  c(sum(weights*apply(centered, 1, prod)), sum(weights*centered[, 1]*centered[, 2]))
}
e <- 1e-5
influence <- t(vapply(seq_len(n), function(i) {
  z <- as.numeric(seq_len(n) == i)
  (moments(1+e*z)-moments(1-e*z))/(2*e)
}, numeric(2)))
aligned <- matrix(0, 21, 2)
aligned[ok, ] <- influence
V <- crossprod(aligned)
for (lag in 1:2) {
  cp <- crossprod(head(aligned, -lag), tail(aligned, -lag))
  V <- V + (1-lag/3)*(cp+t(cp))
}
report <- fair_proxy_moment(Y, m, H = h, bandwidth = 2)
row <- report[report$horizon == h, ]
near(c(row$numerator, row$denominator), moments(rep(1, n)))
near(c(row$se_numerator, row$se_denominator), sqrt(diag(V)), 1e-7)
near(row$cov_num_den, V[1, 2])
stopifnot(row$n == n)

fieller <- getFromNamespace("fair_fieller", "FAIRR")
for (case in list(c(1, 4), c(3, .2), c(0, .1), c(3, 1), c(3, -1))) {
  N <- case[1]
  D <- case[2]
  ans <- fieller(N, D, diag(2), 1)
  x <- seq(-15, 15, length.out = 151)
  in_set <- rep(FALSE, length(x))
  for (i in c(1, 3)) if (!is.na(ans$limits[i])) {
    in_set <- in_set | (ans$limits[i]-1e-10 <= x & x <= ans$limits[i+1]+1e-10)
  }
  stopifnot(all(in_set == ((N-D*x)^2 <= 1+x^2+1e-10)))
}
stopifnot(fieller(3, .2, diag(2), 1)$type == "disjoint",
          fieller(0, 0, diag(2), 1)$type == "all",
          fieller(1, 0, matrix(0, 2, 2), 1)$type == "empty")
disjoint <- matrix(NA_real_, 10, 2)
disjoint[1:5, 1] <- 1:5
disjoint[6:10, 2] <- 1:5
stopifnot(all(fair_proxy_moment(1:10, disjoint, 2)$set == "unavailable"))
