# Fixed independent pilot chains only. Never use pilot draws for inference.
source("us_mixing/run.R")
args <- commandArgs(TRUE)
lib <- mixing_lib(args[1])
input <- readRDS(args[2])
task <- as.integer(args[3])
workers <- as.integer(args[4])
out <- args[5]
stopifnot(task %in% 1:8,workers==8L,identical(names(input),targets))
id <- design(input[[1L+(task-1L)%%4L]])
method <- if(task<=4L) "tempered" else "full"

# Estimate local separation from the exchange probabilities. For normal
# energy increments the expected exchange rate is 2 Phi(-sd/2). Redistribute
# knots on cumulative separation and damp to avoid chasing transient modes.
refine <- function(x) {
  p <- x$expected/x$attempted
  dist <- pmax(.03,-qnorm(pmax(1e-10,p)/2))
  knots <- c(0,cumsum(dist))
  old <- log1p(x$powers*1e6)
  grid <- seq(0,max(knots),length.out=length(old))
  new <- approx(knots,old,grid,rule=2)$y
  b <- expm1(.2*old+.8*new)/1e6
  b[c(1,length(b))] <- c(1,0)
  stopifnot(all(diff(b)<0))
  b
}
beta <- starting_ladder()
steps <- list()
lengths <- c(4000L,6000L,8000L,12000L,20000L)
for(k in seq_along(lengths)) {
  n <- lengths[k]
  seed <- 18500000L+task*100L+k
  result <- run_ladder(lib,id,method,seed,c(n,n/2,100L,n/200L),beta,workers,
                       function(batch,info) invisible(NULL))
  e <- result$exchanges
  prob <- e$expected/e$attempted
  timings <- data.frame(target=id$target,method,stage=k,seed,sweeps=n,workers,
      seconds=result$elapsed,cpu=result$cpu,min_prob=min(prob),median_prob=median(prob),
      blocked=sum(e$accepted==0),min_swaps=min(e$accepted),trips=e$trips)
  edges <- data.frame(target=id$target,method,stage=k,edge=seq_along(prob),
      cold=head(beta,-1),hot=tail(beta,-1),attempts=e$attempted,accepts=e$accepted,prob)
  print(timings,row.names=FALSE)
  steps[[k]] <- list(timings=timings,edges=edges,powers=beta)
  beta <- refine(e)
}
publish_file(steps,file.path(out,"steps.rds"))
for (key in c("timings","edges")) write.csv(do.call(rbind,lapply(steps,"[[",key)),
                                           file.path(out,paste0(key,".csv")),row.names=FALSE)
