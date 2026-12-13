# From signed slopes to paths for shocks of +1 and -1. The latter reverse sign.
one_kernel <- function(d) {
  m <- dim(d$a)[4]
  p <- dim(d$loadings)[1]
  a <- array(0, c(p, 2, 2, 9, m),
             dimnames = list(dimnames(d$loadings)[[1]], c("target", "other"),
                             c("up", "down"), 0:8, NULL))
  for (k in seq_len(m)) {
    b <- array(0, c(2, 2, 2, 9))
    b[, , , 1] <- d$full_impact[, , , k]
    for (h in 1:8)
      b[, , , h + 1L] <- d$a[, , , k] * exp(-.5 * ((h - d$b[, , , k]) / d$c[, , , k])^2)
    a[, , , , k] <- d$loadings[, , k] %*% matrix(b, 2L)
  }
  a
}
posterior_summary <- function(mat) {
  rhat <- posterior::rhat(mat)
  bulk <- posterior::ess_bulk(mat)
  tail <- posterior::ess_tail(mat)
  good <- is.finite(rhat) && is.finite(bulk) && is.finite(tail) &&
          rhat < 1.01 && min(bulk, tail) >= 400
  ci <- quantile(mat, c(.025, .975), names = FALSE)
  data.frame(mean = mean(mat), lo = ci[1], hi = ci[2], rhat, bulk, tail, pass = good,
             mcse = posterior::mcse_mean(mat), first = mean(mat[, 1]), second = mean(mat[, 2]),
             third = mean(mat[, 3]), fourth = mean(mat[, 4]))
}
extract_posterior <- function(x) {
  a <- lapply(x$draws, one_kernel)
  reference <- Reduce("+", lapply(a, function(d) apply(d, 1:4, mean))) / 4
  stopifnot(max(abs(reference - x$reference)) < 1e-9)
  rows <- list()
  row <- function(series, shock, h, check, cumulative) {
    # Units are 100 log points or percentage points. All outcomes in this set
    # are differenced once or twice. PCECTPI accumulates to quarterly inflation.
    hh <- if (cumulative) seq_len(h + 1) else h + 1
    path <- function(sign) do.call(cbind, lapply(a, function(d) {
      v <- d[series, shock, sign, hh, , drop = FALSE]
      x$scales[series] * colSums(matrix(v, nrow = length(hh)))
    }))
    up <- path(1)
    down <- -path(2)
    fields <- list(gap = up + down, positive = up, negative = down)
    if (!cumulative) fields <- fields[1]
    do.call(rbind, lapply(names(fields), function(k) {
      data.frame(target = x$target, mode = x$mode, series, shock, h, cumulative, kind = k,
                 check = if (k == "gap") check else "branch", posterior_summary(fields[[k]]))
    }))
  }
  for (series in c("GDPC1", "PCECTPI")) {
    for (shock in 1:2) rows[[length(rows) + 1L]] <- row(series, shock, 0L, "crc", FALSE)
    rows[[length(rows) + 1L]] <- row(series, 1L, 3L, "crc", FALSE)
  }
  for (series in dimnames(a[[1]])[[1]]) for (h in 0:8) {
    main <- series %in% c("GDPC1", "UNRATE") && h == 3L
    rows[[length(rows) + 1L]] <- row(series, 1L, h, if (main) "primary" else "other", TRUE)
  }
  do.call(rbind, rows)
}
