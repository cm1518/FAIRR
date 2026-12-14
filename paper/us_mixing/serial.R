# From paper/, after compiling the monitor and serial oracle in the same directory.
args <- commandArgs(TRUE)
source("us_mixing/run.R")
runner <- mixing_lib(args[1])
so <- dyn.load(file.path(args[1],paste0("serial",.Platform$dynlib.ext)))
call <- function(key,...) .Call(getNativeSymbolInfo(paste0("segment_",key),PACKAGE=so)$address,...)
data <- readRDS(args[2])
compare <- function(arm,powers,workers,k) {
  n <- 160L
  w <- 40L
  schedule <- c(n,w,1L,20L)
  seed <- 31821L+k
  id <- design(data[[k]])
  states <- list()
  actual <- run_ladder(runner,id,arm,seed,schedule,powers,workers,function(batch,info) {
    states <<- c(states,batch)
  })
  # Initialize each chunk and replay it with its own saved random number
  # stream. The exchange itself uses the direct in-memory package swap.
  span <- length(powers)%/%workers
  chunks <- vector("list",workers)
  streams <- vector("list",workers)
  for(i in seq_len(workers)) {
    set.seed(seed+(i-1L)*1000000L)
    chunks[[i]] <- call("start",id,powers,(i-1L)*span,i*span)
    streams[[i]] <- .Random.seed
  }
  for(t in seq_len(n)) {
    u <- numeric(workers)
    for(i in seq_len(workers)) {
      assign(".Random.seed",streams[[i]],envir=.GlobalEnv)
      u[i] <- call("step",chunks[[i]],t,w,arm=="full")
      streams[[i]] <- .Random.seed
    }
    reference <- call("combine",chunks,t,u)
    if(t>w) stopifnot(identical(reference,states[[t-w]]))
  }
  swap <- combine_exchanges(lapply(chunks,function(ptr) call("stats",ptr)),powers,schedule)
  stopifnot(identical(swap,actual$exchanges),identical(streams[[1]],actual$seed),
            all(swap$accepted<=swap$attempted))
  cat(arm,workers,"workers",length(powers),"temperatures",sum(swap$accepted),
      "swaps. All",n-w,"cold states, random stream and exchange statistics agree exactly.\n")
}
compare("tempered",seq(1,.99999,length.out=8L),4L,1L)
compare("full",c(1,.98,.94,.70,.35,.2,.1,.04,.01,.002,.0005,0),3L,4L)
compare("full",starting_ladder(),8L,3L)
