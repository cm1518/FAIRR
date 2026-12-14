# Verify identical production sweeps and RNG, plus the original annual estimates.
args <- commandArgs(TRUE)
source("us_crc/design.R")
stopifnot(length(args)==2L)
runner <- load_observer(args[1])
sets <- readRDS(args[2])
stopifnot(identical(names(sets), targets))
for (x in sets) {
  id <- design(x)
  seed <- x$seeds[1L]
  n <- 800L
  w <- 400L
  schedule <- c(n, w, 1L, 100L)
  direct <- function() {
    set.seed(seed)
    FAIRR:::fair_factor_chain_cpp(id$Y, id$Zlags, id$Linit, id$H, n, w, 1L, FALSE,
       initial = list(), save_states = TRUE, impact_spec = id$impact_spec,
       joint_parameter = TRUE, square = TRUE)
  }
  standard <- direct()
  rng <- .Random.seed
  chunks <- list()
  start_sign <- NA_integer_
  publish <- function(batch, info) {
    snap <- snapshot(batch, info, id)
    if (info$iteration == w) {
      start_sign <<- info$end_sign
      return(invisible(NULL))
    }
    idx <- info$iteration - w - rev(seq_along(batch)) + 1L
    for (key in names(standard$draws)) {
      actual <- stack(batch, key)
      ref <- matrix(standard$draws[[key]], ncol = n - w)[,idx, drop = FALSE]
      if (!identical(as.vector(actual), as.vector(ref))) stop("Parity failed for ", key)
    }
    tmp <- tempfile(tmpdir = args[1])
    publish_file(snap, tmp)
    stopifnot(identical(snap, readRDS(tmp)))
    unlink(tmp)
    chunks[[length(chunks) + 1L]] <<- snap
    invisible(NULL)
  }
  set.seed(seed)
  last <- .Call(runner, id, schedule, publish)
  stopifnot(identical(last, standard$final), identical(.Random.seed, rng),
            identical(chunks[[4]]$info$parameter, standard$parameter_blocks))
  tr <- do.call(rbind, lapply(chunks, "[[", "trace"))
  stopifnot(sum(diff(c(start_sign,tr[,"orientation"]))!=0) ==
            sum(vapply(chunks, function(s) s$info$changes, 0)),
            sum(tr[,"orientation"] < 0) == sum(vapply(chunks, function(s) s$info$negative, 0)))
  # Test the exact schedule with a nontrivial output spacing as well.
  sparse <- NULL
  set.seed(seed)
  end <- .Call(runner, id, c(n, w, 10L, 20L), function(batch,info) {
    if (length(batch)) sparse <<- rbind(sparse, snapshot(batch,info,id)$trace)
    invisible(NULL)
  })
  stopifnot(identical(last, end), identical(.Random.seed, rng),
            isTRUE(all.equal(sparse,tr[seq(10L,n-w,by=10L),],check.attributes=FALSE)))
  public <- suppressWarnings(factorfair(Y=x$y, Z=x$z, r=2L, anchors=anchors, H=8L,
                   asym=TRUE, K=1L, impact=impact, shock_structure="square",
                   parameter_update="joint", shock_update="current",
                   column_update=FALSE, transport_update=FALSE,
                   iter=n, warmup=w, thin=10L, chains=1L, cores=1L, seed=seed, keep_draws=TRUE))
  public_draw <- public$draws[[1L]]
  public_draw$loadings <- public_draw$loadings[outcomes,,,drop=FALSE]
  ref <- responses(public_draw, attr(x$y,"scaled:scale"))
  stopifnot(max(abs(ref - sparse[, colnames(ref)])) < 1e-11)
  for (series in c("GDPC1","UNRATE")) {
    avg <- sum(public$irf$asymmetry$mean[series,1,1:4]) * id$scales[series]
    stopifnot(abs(avg-mean(sparse[,series])) < 1e-11)
  }
  cat(x$target, "passed direct native state, RNG, counters, spacing and public response checks\n")
}
