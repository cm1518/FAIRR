# Rscript --vanilla validation/factor_fair/square/controls.R [workers] [out]
# Test each move in isolation. In the deliberately broken arm only R's MH
# decision omits the Cholesky determinant. The C++ proposal stays unmodified.
source("validation/factor_fair/square/geweke.R")

# Reconstruct each volume statistic directly in dense matrices for the
# symmetric model with one unmeasured structural innovation and H=2.
volume <- function(st,prior,block) {
  W <- crossprod(st$loadings,st$loadings/st$variance)
  lag <- exp(-.5*((outer(st$b[,2,1],seq_len(H),"-"))/st$c[,2,1])^2)
  if (block=="column") {
    U <- embed(st$u[,1],H+1L)
    X <- cbind(tcrossprod(U[,-1L],lag),U[,1],U[,1])
    k <- c(1L,2L,1L,2L)
    P <- diag(4)
    P[3:4,3:4] <- prior$spec$precision[3:4,3:4]
    Q <- P+W[k,k]*crossprod(X)
  } else {
    psi <- cbind(st$impact[,1,1],st$a[,2,1]*lag)
    Q <- diag(T_obs)
    contribution <- crossprod(psi,W %*% psi)
    for (t in H+seq_len(n)) {
      k <- t-(0:H)
      Q[k,k] <- Q[k,k]+contribution
    }
  }
  sum(log(diag(chol(Q))))
}

test_path <- function(id,block,broken,prior,check) {
  d <- simulate_pair(id,prior,1L,FALSE)
  st <- d$state
  Z <- embed(d$z,H+1L)
  summary <- function(x) {
    pred <- sweep(tcrossprod(forward(x,d$z,1L),x$loadings),2,x$alpha,"+")
    energy <- pchisq(sum(sweep(d$Y-pred,2,sqrt(x$variance),"/")^2),length(d$Y))
    c(log_volume=volume(x,prior,block),energy=energy,log_width=log(x$c[1,2,1]),
      cross=x$impact[1,1,1],own=x$impact[2,1,1],magnitude=abs(x$a[2,2,1]))
  }
  first <- summary(st)
  for (step in 1:8) {
    shape <- as.vector(rbind(st$b[,2,1]-H/2,log(st$c[,2,1])/.55))
    request <- list(block=block,shock=1L,log_u=-Inf)
    if (block=="column") {
      request$shape <- shape+.55*rnorm(4)
      request$normal <- rnorm(4)
    } else {
      params <- c(shape,st$a[,2,1],st$impact[,1,1])
      request$parameters <- params+.16*rnorm(8)
    }
    proposal <- check(d$Y,Z,st,TRUE,request,impact_spec=prior$spec)
    stopifnot(proposal$status==0L)
    ratio <- proposal$ratio
    if (broken) ratio <- ratio-proposal$logdet_term
    stopifnot(length(ratio)==1L,is.finite(ratio))
    if (log(runif(1))<ratio) st <- proposal$final
  }
  summary(st)-first
}

control_run <- function(block,broken,workers,check) {
  prior <- prior_spec("orientation",1L)
  paths <- 4096L
  ids <- 161300000L+seq_len(paths)+10000L*(block=="transport")+20000L*broken
  pairs <- parallel::mclapply(ids,test_path,block=block,broken=broken,prior=prior,
                            check=check,mc.cores=workers,mc.set.seed=FALSE)
  stopifnot(all(vapply(pairs,is.numeric,logical(1))))
  diff <- do.call(cbind,pairs)
  mcse <- apply(diff,1,sd)/sqrt(paths)
  delta <- rowMeans(diff)
  p <- 2*pt(-abs(delta/mcse),paths-1)
  stopifnot(ncol(diff)==paths,all(is.finite(p)),all(mcse>0))
  data.frame(block,broken,paths,moment=rownames(diff),delta,mcse,p,row.names=NULL)
}

if (sys.nframe()==0L) {
  args <- commandArgs(TRUE)
  workers <- if (length(args)) as.integer(args[1]) else 2L
  out <- if (length(args)>1L) args[2] else "validation/factor_fair/square/results"
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  check <- getFromNamespace("fair_factor_joint_check_cpp","FAIRR")
  tab <- do.call(rbind,lapply(c("column","transport"),function(block) {
    rbind(control_run(block,FALSE,workers,check),control_run(block,TRUE,workers,check))
  }))
  tab$holm_p <- ave(tab$p,tab$broken,FUN=function(p) p.adjust(p,"holm"))
  write.csv(tab,file.path(out,"controls.csv"),row.names=FALSE)
  print(with(tab,table(block,broken,holm_p<.05)))
  stopifnot(all(with(subset(tab,broken),tapply(holm_p<.05,block,any))))
}
