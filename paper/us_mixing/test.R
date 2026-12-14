# Cross-check ordinary and heated cold draws against the actual R package.
args <- commandArgs(TRUE)
source("us_mixing/run.R")
lib <- mixing_lib(args[1])
sets <- readRDS(args[2])
for (k in seq_along(methods_us)) {
  arm <- methods_us[k]
  id <- design(sets[[1+(k-1)%%4]])
  flags <- options_us(arm)
  powers <- if(flags$tempered) c(1,.995,.9,.1,0) else 1
  seed <- 199381L+k
  set.seed(seed)
  n <- 120L
  w <- 40L
  ref <- FAIRR:::fair_factor_chain_cpp(id$Y,id$Zlags,id$Linit,id$H,n,w,1L,FALSE,
    impact_spec=id$impact_spec,square=TRUE,joint_parameter=TRUE,joint_shock=flags$joint_shock,
    elliptical=flags$elliptical,coupled=flags$coupled,transport_update=flags$transport_update,
    inverse_temperatures=powers)
  rng <- .Random.seed
  verify <- function(batch,info) {
    snap <- snapshot(batch,info,id)
    if (!length(batch)) return()
    idx <- info$iteration-w-rev(seq_along(batch))+1L
    for (key in names(ref$draws)) {
      x <- matrix(ref$draws[[key]],ncol=n-w)[,idx,drop=FALSE]
      stopifnot(identical(as.numeric(x),as.numeric(stack(batch,key))))
    }
    if (info$iteration==n) stopifnot(identical(info$parameter,ref$parameter_blocks))
  }
  test <- run_ladder(lib,id,arm,seed,c(n,w,1L,20L),powers,1L,verify)
  stopifnot(identical(test$final,ref$final),identical(test$seed,rng))
  if (flags$tempered) stopifnot(identical(test$exchanges$accepted,ref$tempering$accepted))
  cat("Native parity and RNG passed for",arm,"\n")
}
# A very close ladder forces frequent transfers including both boundaries
# of each interior partition. Restart with the same seeds and fewer outputs.
workers <- if (length(args)>2L) as.integer(args[3L]) else 4L
nrep <- workers*2L
id <- design(sets[[3]])
close_test <- function(thin) {
  observed <- list()
  callback <- function(batch,info) {
    snap <- snapshot(batch,info,id)
    if (length(batch)) observed[[length(observed)+1L]] <<- snap$trace
  }
  result <- run_ladder(lib,id,"full",1929381L,c(400L,80L,thin,20L),
                       seq(1,.999999,length.out=nrep),workers,callback)
  result$trace <- do.call(rbind,observed)
  result
}
a <- close_test(1L)
b <- close_test(4L)
stopifnot(all(a$exchanges$accepted>100L),a$exchanges$trips>0,
          identical(a$exchanges,b$exchanges),identical(a$final,b$final),identical(a$seed,b$seed),
          identical(as.numeric(a$trace[seq(4,320,4),]),as.numeric(b$trace)))
cat("Distributed transfer, cold draws, output spacing, RNG and",
    a$exchanges$trips,"complete round trips passed with",workers,"processes.\n")
