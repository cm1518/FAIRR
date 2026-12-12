# Isolate individual production proposals. Run a correct transition and a
# deliberately faulty version on disjoint seeds. Only the R decision changes.
library(FAIRR)
source("validation/factor_fair/geweke.R")
args <- commandArgs(TRUE)
workers <- if (length(args)) as.integer(args[1]) else 2L
out <- if (length(args)>1L) args[2] else "validation/factor_fair/joint_sampler/results"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
check <- getFromNamespace("fair_factor_joint_check_cpp","FAIRR")
prepare <- getFromNamespace("fair_impact_prepare","FAIRR")
H <- 3L
n <- 12L
paths <- 4096L
transition <- function(id, block, broken, spec) {
  shock <- block=="shock"
  set.seed(140000000L+id+10000L*shock+20000L*broken)
  sides <- if (shock) 2L else 1L
  st <- factors_prior(n,2L,1L,H,sides)
  st$target_impact <- matrix(rnorm(sides),1L)
  z <- rnorm(n+H)
  Z <- embed(z,H+1L)
  Y <- reference_panel(z,st,H)+sweep(matrix(rnorm(n*2),n),2,sqrt(st$variance),"*")
  moments <- function(x) {
    e <- sweep(Y-reference_panel(z,x,H),2,sqrt(x$variance),"/")
    energy <- pchisq(sum(e^2),length(e))
    if (shock) {
      u <- x$u[7:9,1]
      return(c(energy=energy, local_energy=pchisq(sum(e[4:9,]^2),12),
               magnitude=mean(abs(u)), sign=mean(u>0), adjacent=u[1]*u[2]))
    }
    b <- x$b[1,1,1]
    w <- x$c[1,1,1]
    lag <- Z[,-1,drop=FALSE] %*% exp(-.5*((1:H-b)/w)^2)
    design <- cbind(lag,Z[,1])
    metric <- sum(x$loadings^2/x$variance)
    A <- diag(2)+metric*crossprod(design)
    c(energy=energy, log_volume=sum(log(diag(chol(A)))), log_width=log(w),
      center=b, magnitude=abs(x$a[1,1,1]), impact=x$target_impact[1])
  }
  start <- moments(st)
  for (step in 1:8) {
    if (shock) {
      request <- list(block="shock", first=7L, dates=3L, normal=rnorm(3), log_uniform=-Inf)
    } else {
      old <- c(st$b[1,1,1]-H/2, log(st$c[1,1,1])/.55)
      request <- list(block="parameter", factor=1L, shock=0L, normal=rnorm(2),
                      shape=old+.85*rnorm(2), log_u=-Inf)
    }
    candidate <- check(Y,Z,st,!shock,request,impact_spec=spec)
    if (shock) {
      stopifnot(candidate$accepted)
      ratio <- if (broken) candidate$target_delta else candidate$log_ratio
      next_state <- candidate$state
    } else {
      stopifnot(candidate$status==0L)
      ratio <- candidate$ratio
      if (broken) ratio <- ratio-candidate$logdet_term
      next_state <- candidate$final
    }
    stopifnot(length(ratio)==1L,is.finite(ratio))
    if (log(runif(1))<ratio) st <- next_state
  }
  moments(st)-start
}
run <- function(block,broken) {
  spec <- prepare(fair_impact(),1L,block=="shock")
  results <- parallel::mclapply(seq_len(paths),transition,block=block,broken=broken,
                                spec=spec,mc.cores=workers,mc.set.seed=FALSE)
  stopifnot(all(vapply(results,is.numeric,logical(1))))
  d <- do.call(cbind,results)
  se <- apply(d,1,sd)/sqrt(paths)
  p <- 2*pt(-abs(rowMeans(d)/se),paths-1)
  stopifnot(ncol(d)==paths,all(is.finite(p)),all(se>0))
  data.frame(block,broken,paths,moment=rownames(d),delta=rowMeans(d),mcse=se,
             p,holm_p=p.adjust(p,"holm"),row.names=NULL)
}
tab <- rbind(run("shock",FALSE),run("shock",TRUE),
             run("parameter",FALSE),run("parameter",TRUE))
print(with(tab,table(block,broken,holm_p<.05)))
write.csv(tab,file.path(out,"controls.csv"),row.names=FALSE)
stopifnot(all(tapply(tab$holm_p[tab$broken]<.05,tab$block[tab$broken],any)))
