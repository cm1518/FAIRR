# Shared matched data and source checks for both Monte Carlo runners.
archived <- "validation/monte_carlo.R"
stopifnot(unname(tools::md5sum(archived)) == "55920eb9b306beb4e325c6914044694c")
source(archived, local = TRUE)
original_sample <- make_sample
original_designs <- designs
fifth <- "asymmetric_two_humps"

make_sample <- function(design, replication) {
  if (design != fifth) return(original_sample(design, replication))
  seed <- 175988L + 50000L + 4L * replication
  set.seed(seed)
  z <- rnorm(n + h)
  noise <- rnorm(n)
  pp <- c(1, 3, 1.5, -.8, 8, 1.2)
  np <- c(.6, 4, 1.25, -1.05, 9, 1.4)
  pos <- basis(pp[1:3]) + basis(pp[4:6])
  neg <- basis(np[1:3]) + basis(np[4:6])
  y <- vapply(seq_len(n), function(t) {
    lag <- z[h + t - 0:h]
    sum(pmax(lag, 0) * pos + pmin(lag, 0) * neg)
  }, numeric(1)) + noise
  list(Y = y, Z = tail(z, n), positive = pos, negative = neg,
       positive_par = pp, negative_par = np, K = 2L, asym = TRUE, seed = seed)
}

check_build <- function(baseline, dir, runner) {
  rev <- "175988e5ecc294ffa3c088933a9c8a9a962af696"
  ns <- asNamespace("FAIRR")
  expected <- new.env(parent = ns)
  hashes <- character()
  files <- if (baseline) c("R/exofair.R", "R/varfair.R") else
    setdiff(list.files("R", pattern = "\\.R$", full.names = TRUE),
            c("R/stanmodels.R", "R/FAIRR-package.R"))
  for (f in files) {
    if (baseline) {
      spec <- paste0(rev, ":", f)
      lines <- system2("git", c("show", spec), stdout = TRUE)
      eval(parse(text = lines), expected)
      hashes[f] <- system2("git", c("rev-parse", spec), stdout = TRUE)
    } else {
      sys.source(f, expected)
      hashes[f] <- system2("git", c("hash-object", f), stdout = TRUE)
    }
  }
  for (name in ls(expected, all.names = TRUE)) {
    if (!is.function(expected[[name]])) next
    installed <- get(name, ns, inherits = FALSE)
    stopifnot(identical(body(installed), body(expected[[name]])),
              identical(formals(installed), formals(expected[[name]])))
  }
  models <- names(get("stanmodels", ns))
  stopifnot(if (baseline) setequal(models, c("FAIRone", "FAIRtwo")) else "FAIRjoint" %in% models)
  for (model in models) {
    stan <- file.path("stan", paste0(model, ".stan"))
    f <- file.path("inst", stan)
    installed <- system.file(stan, package = "FAIRR", mustWork = TRUE)
    hashes[f] <- if (baseline) system2("git", c("rev-parse", paste0(rev, ":", f)), stdout = TRUE) else
      system2("git", c("hash-object", f), stdout = TRUE)
    stopifnot(hashes[[f]] == system2("git", c("hash-object", installed), stdout = TRUE))
  }
  hashes[c(archived, "validation/corrected/mc_designs.R", runner)] <-
    unname(tools::md5sum(c(archived, "validation/corrected/mc_designs.R", runner)))
  source <- data.frame(file = names(hashes), hash = unname(hashes))
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  manifest <- file.path(dir, "source.csv")
  if (file.exists(manifest)) stopifnot(identical(read.csv(manifest), source)) else
    write.csv(source, manifest, row.names = FALSE)
}
