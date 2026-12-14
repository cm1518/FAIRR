# Run from paper/. Each CRC task runs a single uninterrupted baseline chain.
suppressPackageStartupMessages(library(FAIRR))
source("code/panel.R")
source("code/extract.R")
anchors <- c("GDPC1", "PCECTPI")
horizons <- 8L
study <- c(iter = 24000000L, warmup = 1200000L, thin = 1000L, block = 600L)
impact <- fair_impact("dense", sign = c("factor2:latent1:positive" = 1,
                                        "factor2:latent1:negative" = 1))
design <- function(x) {
  # Reproduce factorfair's initialization. Check against the public interface
  # in test.R, including the sign of the response to a negative unit shock.
  y <- x$y
  z <- x$z
  perm <- c(anchors, setdiff(colnames(y), anchors))
  panel <- y[-seq_len(horizons), perm, drop = FALSE]
  centered <- scale(panel, center = TRUE, scale = FALSE)
  a <- centered[, 1:2, drop = FALSE]
  initial <- t(solve(crossprod(a) + diag(1, 2), crossprod(a, centered)))
  initial[1:2, ] <- diag(1, 2)
  stopifnot(identical(dim(panel), c(c(147L,208L,232L,172L)[match(x$target, targets)],209L)),
            identical(rownames(y), names(z)), isTRUE(all.equal(sd(z), 1)),
            !anyNA(match(outcomes, perm)), all(is.finite(y)), all(is.finite(z)))
  list(Y = unname(panel), Zlags = unname(embed(as.numeric(z), horizons + 1L)),
       Linit = unname(initial), H = horizons,
       impact_spec = FAIRR:::fair_impact_prepare(impact, 2L, TRUE, "square"),
       scales = attr(y, "scaled:scale"), series = perm, target = x$target)
}

load_observer <- function(dir) {
  so <- dyn.load(file.path(dir, paste0("monitor", .Platform$dynlib.ext)))
  getNativeSymbolInfo("us_run", PACKAGE = so)$address
}

# C++ returns each retained state in the sampler's native order.
stack <- function(batch, name) {
  first <- batch[[1L]][[name]]
  a <- vapply(batch, "[[", first, name, USE.NAMES = FALSE)
  dim(a) <- c(if (is.null(dim(first))) length(first) else dim(first), length(batch))
  a
}

compact <- function(batch, id) {
  n <- length(batch)
  d <- setNames(lapply(c("a","b","c","target_impact","impact"), function(k) stack(batch, k)),
                c("a","b","c","target_impact","impact"))
  d$full_impact <- FAIRR:::fair_factor_full_impact(d)
  d$loadings <- stack(batch, "loadings")[match(outcomes, id$series), , , drop = FALSE]
  dimnames(d$loadings) <- list(outcomes, NULL, NULL)
  d[c("a","b","c","full_impact","loadings")]
}

# Evaluate all mixtures so a numerical loss of admissibility cannot be hidden.
orientation <- function(d) {
  b <- d$full_impact
  dets <- do.call(cbind, lapply(1:2, function(s) sapply(1:2, function(t)
    b[1,1,s,] * b[2,2,t,] - b[2,1,s,] * b[1,2,t,])))
  stopifnot(all(b[2,2,,] > 0), all(is.finite(dets)), all(dets != 0),
            all(sign(dets) == sign(dets[,1])))
  sign(dets[,1])
}

# Derived traces are in the original unstandardized outcome units.
responses <- function(d, scales) {
  a <- one_kernel(d)
  get_path <- function(series, branch) {
    scales[series] * colSums(a[series,1,branch,1:4,])
  }
  gdp_p <- get_path("GDPC1",1L)
  gdp_n <- -get_path("GDPC1",2L)
  u_p <- get_path("UNRATE",1L)
  u_n <- -get_path("UNRATE",2L)
  at <- function(i, j, h) (a[i,j,1,h+1,] - a[i,j,2,h+1,]) * scales[i]
  cbind(GDPC1 = gdp_p + gdp_n, UNRATE = u_p + u_n,
        gdp_plus = gdp_p, gdp_minus = gdp_n, u_plus = u_p, u_minus = u_n,
        b11 = at("GDPC1",1,0), b12 = at("GDPC1",2,0),
        b21 = at("PCECTPI",1,0), b22 = at("PCECTPI",2,0),
        lag3_gdp = at("GDPC1",1,3), lag3_prices = at("PCECTPI",1,3),
        orientation = orientation(d))
}

# The log likelihood conditions on the latent history. These values compare
# chain behavior only and must never be used to weight chains or rank models.
fit_scores <- function(s, id) {
  err <- id$Y - tcrossprod(s$factor, s$loadings)
  err <- sweep(err, 2, s$alpha)
  ll <- -0.5 * sum(nrow(err) * log(2*pi*s$variance) + colSums(err^2)/s$variance)
  # Log prior up to constants, using variance and log width as coordinates.
  lp <- -0.5 * (sum(s$u^2) + sum(s$alpha^2)/25 + sum(s$loadings[-(1:2),]^2) +
                sum(s$impact^2) + sum(s$target_impact^2) + sum(s$a^2) +
                sum(((s$b-4)/(8/3))^2) + sum(((log(s$c)-log(2))/.55)^2)) -
    sum(4*log(s$variance) + 2/s$variance)
  c(log_likelihood = ll, log_joint = ll + lp)
}

publish_file <- function(x, path) {
  part <- paste0(path, ".part")
  stopifnot(!file.exists(path), !file.exists(part))
  saveRDS(x, part, compress = FALSE)
  stopifnot(file.rename(part, path))
}

snapshot <- function(batch, info, id) {
  if (!length(batch)) return(list(info = info))
  d <- compact(batch, id)
  trace <- cbind(responses(d, id$scales), t(vapply(batch, fit_scores, numeric(2), id = id)))
  u <- matrix(stack(batch, "u"), ncol = length(batch))
  stopifnot(all(is.finite(trace)), tail(trace[,"orientation"], 1L) == info$end_sign,
            all(is.finite(u)), sum(diff(trace[,"orientation"]) != 0) <= info$changes)
  list(info = info, trace = trace, mean_u = rowMeans(u), prob_positive = rowMeans(u > 0),
       mean_factor = apply(stack(batch, "factor"), 1:2, mean), draws = d)
}
