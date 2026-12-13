# Input contract for the quarterly experiment. Run with paper/ as working directory.
qkey <- function(date) {
  date <- as.Date(date)
  4L * as.integer(format(date, "%Y")) + (as.integer(format(date, "%m")) - 1L) %/% 3L
}
qname <- function(k) sprintf("%dQ%d", k %/% 4L, k %% 4L + 1L)
quarter_sum <- function(x, dates, keys) {
  # An event-free month reported as zero is an observation. A blank is unavailable.
  dates <- as.Date(dates)
  stopifnot(length(x) == length(dates), !anyDuplicated(format(dates, "%Y-%m")))
  tot <- tapply(x, qkey(dates), function(a) if (length(a) == 3L) sum(a) else NA_real_)
  unname(as.vector(tot[match(keys, as.integer(names(tot)))]))
}

stationary <- function(x, code) {
  # Percent log points for log series. Rate data remain in percentage points.
  if (code %in% 4:6 && any(x <= 0, na.rm = TRUE)) stop("Nonpositive log argument")
  switch(as.character(code),
         "1" = x,
         "2" = c(NA, diff(x)),
         "3" = c(NA, NA, diff(x, differences = 2L)),
         "4" = 100 * log(x),
         "5" = c(NA, 100 * diff(log(x))),
         "6" = c(NA, NA, 100 * diff(log(x), differences = 2L)),
         "7" = c(NA, NA, 100 * diff(diff(x) / head(x, -1L))),
         stop("Unexpected FRED-QD transformation"))
}

# The unit is the sample standard deviation. Centering would change the sign of
# economic news and would turn recorded no-news dates into innovations.
units <- function(z) z / sd(z, na.rm = TRUE)
weights_sd <- function(x, w) {
  den <- sum(w)
  stopifnot(den > 1)
  sqrt(sum(w * (x - sum(x * w) / den)^2) / (den - 1))
}
tfp_residual <- function(x, w = rep(1, nrow(x))) {
  # w is indexed by calendar quarter. All lag histories are kept intact.
  as.vector(x[, 1] - x[, -1] %*% lm.wfit(x[, -1], x[, 1], w)$coefficients)
}

load_panel <- function() {
  fred <- read.csv("cache/fredqd.csv", check.names = FALSE)
  raw <- as.matrix(fred[-(1:2), -1])
  time <- qkey(as.Date(fred[-(1:2), 1], "%m/%d/%Y"))
  stopifnot(identical(time, 7836:8106), ncol(raw) == 245L,
            identical(fred[1:2, 1], c("factors", "transform")))
  dates <- which(time >= 1960L * 4L & time < 2020L * 4L)
  key <- time[dates]
  codes <- setNames(as.integer(fred[2, -1]), colnames(raw))
  panel <- vapply(seq_len(ncol(raw)), function(i) stationary(raw[, i], codes[i]),
                  numeric(nrow(raw)))[dates, , drop = FALSE]
  dimnames(panel) <- list(qname(key), colnames(raw))
  keep <- apply(is.finite(panel), 2L, all)
  flag <- setNames(as.logical(as.integer(fred[1, -1])), colnames(raw))
  inventory <- data.frame(series = colnames(raw), code = unname(codes),
                          balanced = unname(keep), factors = unname(flag),
                          missing = unname(colSums(!is.finite(panel))))
  y <- panel[, keep, drop = FALSE]
  stopifnot(nrow(y) == 240L, all(apply(y, 2L, sd) > 0), !anyDuplicated(colnames(y)))

  q <- read.csv("cache/quarterly.csv")
  m <- read.csv("cache/monthly.csv")
  idx <- match(key, qkey(q$quarter))
  stopifnot(!anyNA(idx), !anyDuplicated(qkey(q$quarter)))
  # Chain GDP price index times chain real GDP approximates nominal GDP.
  # The workbook reports military news in billions of current dollars.
  lag_gdp <- raw[dates - 1L, "GDPCTPI"] * raw[dates - 1L, "GDPC1"] / 100
  tfp <- embed(q$tech_fernald, 5L)[idx - 4L, , drop = FALSE]
  tfp <- cbind(tfp, constant = 1)
  stopifnot(identical(as.numeric(tfp[, 1]), q$tech_fernald[idx]))
  z <- cbind(
    monetary = quarter_sum(m$money_romerromer, m$month, key),
    fiscal = 100 * q$govs_ramey_news[idx] / lag_gdp,
    technology = tfp_residual(tfp),
    oil = quarter_sum(m$oil_kanzig21, m$month, key),
    bs = quarter_sum(m$money_bauerswanson, m$month, key),
    bzp = q$govs_benzeevpappa[idx],
    bzk = q$tech_benzeevkhan_tfp[idx],
    jk = quarter_sum(m$money_jarocinskikaradi_mp, m$month, key)
  )
  rownames(z) <- rownames(y)
  stopifnot(identical(unname(colSums(is.finite(z))), c(155,216,240,180,127,192,209,119)),
            all(apply(z, 2L, function(x) all(diff(which(is.finite(x))) == 1L))))
  list(y = y, key = key, inventory = inventory, pool = colnames(y)[flag[keep]],
       codes = codes[keep], z = z, tfp = tfp, lag_gdp = lag_gdp)
}

targets <- c("monetary", "fiscal", "technology", "oil")
outcomes <- c("GDPC1", "UNRATE", "PAYEMS", "PCECC96", "GPDIC1", "INDPRO",
              "FEDFUNDS", "GCEC1", "OPHNFB", "OILPRICEx", "PCECTPI")
# Report the end-of-quarter level for a differenced outcome and the rate of
# quarterly log price change for twice-differenced log prices.
cumulate <- function(x, code) {
  if (code %in% c(2L, 3L, 5L, 6L, 7L)) cumsum(x) else x
}
support <- function(z) {
  id <- which(is.finite(z))
  d <- z[id]
  concentration <- function(x) if (length(x)) sum(x^2)^2 / sum(x^4) else 0
  c(first = min(id), last = max(id), n = length(id), positive = sum(d > 0),
    negative = sum(d < 0), zero = sum(d == 0), sd = sd(d),
    effective_pos = concentration(d[d > 0]), effective_neg = concentration(d[d < 0]),
    extreme = unname(id[which.max(abs(d))]), largest_share = max(d^2) / sum(d^2),
    ar1 = cor(head(d, -1), tail(d, -1)))
}
