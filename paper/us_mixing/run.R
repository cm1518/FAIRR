# From paper/. Workers are separate single-threaded R processes on one host.
source("us_crc/design.R")
source("us_mixing/arms.R")
mixing_lib <- function(path) {
  lib <- dyn.load(file.path(path,paste0("monitor",.Platform$dynlib.ext)))
  list(pipes=getNativeSymbolInfo("mixing_pipes",PACKAGE=lib)$address,
       run=getNativeSymbolInfo("mixing_run",PACKAGE=lib)$address)
}
starting_ladder <- function() c(exp(seq(0,log(.001),length.out=80L)),
                                exp(seq(log(.001),log(.000001),length.out=16L))[-1],0)
combine_exchanges <- function(segments,powers,schedule) {
  total <- function(name) Reduce("+",lapply(segments,"[[",name))
  ans <- list(powers=powers,attempted=total("attempted"),accepted=total("accepted"),
              expected=total("expected_accepts"),trips=total("round_trips"))
  duration <- schedule[1]-schedule[2]
  stopifnot(all(ans$attempted==duration/2),all(ans$accepted<=ans$attempted),
            all(is.finite(ans$expected)),all(ans$expected>=0 & ans$expected<=ans$attempted))
  ans
}
run_ladder <- function(lib,id,method,seed,schedule,powers,workers,publish) {
  cfg <- options_us(method)
  stopifnot(cfg$tempered==(length(powers)>1L),is.function(publish),
            length(schedule)==4L,all(schedule>0),schedule[1]%%2==0,schedule[2]%%2==0,
            workers==1L || (length(powers)%%(2L*workers)==0))
  cfg$schedule <- as.integer(schedule)
  cfg$powers <- as.numeric(powers)
  fds <- .Call(lib$pipes,as.integer(workers))
  run <- function(rank) {
    set.seed(seed+rank*1000000L)
    .Call(lib$run,id,cfg,fds,as.integer(rank),publish)
  }
  children <- lapply(seq_len(workers-1L),function(j) {
    force(j)
    parallel::mcparallel(run(j),mc.set.seed=FALSE,silent=TRUE)
  })
  t0 <- proc.time()
  first <- run(0L)
  last_seed <- .Random.seed
  results <- c(list(first),if(length(children)) parallel::mccollect(children) else list())
  duration <- proc.time()-t0
  stopifnot(length(results)==workers,all(vapply(results,is.list,logical(1))))
  exchanges <- combine_exchanges(results,powers,schedule)
  # Check endpoints of every segment against a reconstructed structural path.
  for(x in results) verify_state(id,x$final,x$factor)
  list(exchanges=exchanges,final=first$final,factor=first$factor,seed=last_seed,
       elapsed=unname(duration["elapsed"]),cpu=sum(duration[-3]))
}
verify_state <- function(id,x,F) {
  pc <- x$impact
  G <- x$target_impact
  dets <- outer(G[1,],pc[2,1,])-outer(G[2,],pc[1,1,])
  stopifnot(all(pc[2,1,]>0),all(dets>0) || all(dets<0),all(x$variance>0),
            all(x$loadings[1:2,]==diag(2)))
  pred <- 0
  for(s in 1:2) for(j in 1:2) {
    X <- if(j==1) id$Zlags else embed(x$u[,1],id$H+1)
    X <- if(s==1) pmax(X,0) else pmin(X,0)
    if(j==2) X <- X-c(1,-1)[s]/sqrt(2*pi)
    imp <- if(j==1) G[,s] else pc[,1,s]
    lag <- vapply(seq_len(id$H),function(h)
      x$a[,j,s]*exp(-.5*((h-x$b[,j,s])/x$c[,j,s])^2),numeric(2))
    pred <- pred+tcrossprod(X,cbind(imp,lag))
  }
  stopifnot(max(abs(F-pred))<1e-8)
  invisible(TRUE)
}
