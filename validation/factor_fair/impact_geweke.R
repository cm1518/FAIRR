# Rscript --vanilla validation/factor_fair/impact_geweke.R [workers] [output_directory]
# Draw independent parameter/data pairs from the model. A short posterior
# transition must preserve their joint distribution (Geweke, 2004).
source("validation/factor_fair/geweke.R")

impact_prior <- function(mode, sides) {
  fixed <- sign <- matrix(0,2,3*sides)
  fixed[] <- NA_real_
  mu <- matrix(0,2,3*sides)
  for (s in seq_len(sides)) {
    j <- 3*(s-1L)
    fixed[1,j+1L] <- 0
    if (mode == "recursive") fixed[1,j+3L] <- 0
    mu[,j+1L] <- c(0,-.25*s)
    mu[,j+2L] <- c(.85,-.40)
    mu[,j+3L] <- c(.25,.80)
    sign[2,j+2L] <- -1
    sign[1,j+2L] <- sign[2,j+3L] <- 1
  }
  keep <- is.na(fixed)
  k <- sum(keep)
  # Equicorrelation couples free target and background entries and branches.
  covariance <- .18*(.7*diag(k) + .3)
  list(spec=list(mode=mode, fixed=fixed, sign=sign,
                 mean=as.numeric(mu[keep]),precision=solve(covariance)),
       root=t(chol(covariance)))
}

impact_prior_draw <- function(prior,sides) {
  spec <- prior$spec
  B <- spec$fixed
  keep <- is.na(B)
  patterns <- expand.grid(rep(list(seq_len(sides)),2))
  # Direct independent rejection sampling from this small, truncated prior.
  repeat {
    B[keep] <- spec$mean+as.vector(prior$root %*% rnorm(sum(keep)))
    if (any(B[spec$sign!=0]*spec$sign[spec$sign!=0]<=0)) next
    dets <- apply(patterns,1,function(ss) det(cbind(B[,2+3*(ss[1]-1)],B[,3+3*(ss[2]-1)])))
    if (all(dets>0) || all(dets<0)) return(array(B,c(2,3,sides)))
  }
}

impact_geweke_path <- function(id, design, prior, sides, kernel) {
  set.seed(16180000L + design$seed + id)
  H <- 2L
  n <- 12L
  z <- rnorm(n+H)
  state <- factors_prior(n,4L,2L,H,sides)
  B <- impact_prior_draw(prior,sides)
  state$impact <- B[,-1,,drop=FALSE]
  state$target_impact <- matrix(B[,1,],2,sides)
  Y <- reference_panel(z,state,H) +
    sweep(matrix(rnorm(n*4),n),2,sqrt(state$variance),"*")
  proxy <- NULL
  observed <- z
  if (design$proxy) {
    state$target <- z
    state$proxy_rho <- c(.55,rbeta(1,2,3))
    state$proxy_mean <- rnorm(2,sd=2)
    state$proxy_omega <- exp(rnorm(2))
    signs <- c(1,-1)
    m <- sweep(outer(z,signs*sqrt(state$proxy_rho)) +
               sweep(matrix(rnorm(2*length(z)),ncol=2),2,sqrt(1-state$proxy_rho),"*"),
               2,state$proxy_omega,"*")
    m <- sweep(m,2,state$proxy_mean,"+")
    m[c(2,4),1] <- NA_real_
    proxy <- list(m=m,direction=signs,reliability=c(.55,NA_real_),
                  reliability_prior=rbind(c(2,3),c(2,3)))
    observed <- numeric(length(z))
  }
  moments <- function(st) {
    path <- if (is.null(proxy)) z else st$target
    F <- reference_factor(path,st,H)
    resid <- sweep(Y-sweep(tcrossprod(F,st$loadings),2,st$alpha,"+"),2,sqrt(st$variance),"/")
    target <- st$target_impact[2,sides]
    d <- st$impact[2,1,1]
    raw <- c(target=target, background=d, diagonal=st$impact[1,1,1],
             impact_cross=target*d, lag=st$a[1,1,sides], shock=st$u[5,1],
             end_factor=F[n,2], loading=st$loadings[3,2],
             sign_match=(st$u[5,2]>0)*tanh(Y[5-H,2]),
             target_score=tanh(target)*tanh(sum(resid[,2]*tail(path,n))/sqrt(n)))
    if (sides==2L) raw <- c(raw, branch_product=target*st$target_impact[2,1])
    if (design$mode=="dense") raw <- c(raw, upper=st$impact[1,2,sides])
    if (design$proxy) raw <- c(raw, z=st$target[5], reliability=st$proxy_rho[2],
                               reading_sign=as.numeric(path[5]>0)*tanh(proxy$m[5,1]))
    bounded <- tanh(raw)
    c(bounded,setNames(bounded^2,paste0(names(bounded),"_sq")),energy=pchisq(sum(resid^2),length(resid)))
  }
  # A deliberately mistimed target is an independently prespecified positive control.
  if (design$mistimed) observed <- rev(observed)
  res <- kernel(Y,embed(observed,H+1L),state$loadings,H,4L,0L,1L,sides==1L,state,FALSE,
                proxy=proxy,impact_spec=prior$spec)
  cbind(before=moments(state),after=moments(res$final))
}

if (sys.nframe()==0L) {
  args <- commandArgs(TRUE)
  workers <- if (length(args)) as.integer(args[1]) else 2L
  dest <- if (length(args)>1L) args[2] else "validation/factor_fair/results"
  design <- expand.grid(mode=c("recursive","dense"),proxy=c(FALSE,TRUE),sides=1:2,
                        mistimed=FALSE,stringsAsFactors=FALSE)
  design <- rbind(design,data.frame(mode="dense",proxy=FALSE,sides=2L,mistimed=TRUE))
  design$seed <- 10000L*seq_len(nrow(design))
  kernel <- getFromNamespace("fair_factor_chain_cpp","FAIRR")
  out <- lapply(seq_len(nrow(design)),function(k) {
    arm <- design[k,]
    prior <- impact_prior(arm$mode,arm$sides)
    npaths <- if (arm$mistimed) 384L else 1024L
    values <- parallel::mclapply(seq_len(npaths),impact_geweke_path,design=arm,prior=prior,
        sides=arm$sides,kernel=kernel,mc.cores=workers,mc.set.seed=FALSE)
    paired <- simplify2array(values)
    stopifnot(is.array(paired),length(dim(paired))==3L,all(is.finite(paired)))
    diffs <- paired[,"after",]-paired[,"before",]
    mcse <- apply(diffs,1,sd)/sqrt(npaths)
    delta <- rowMeans(diffs)
    p <- 2*pt(-abs(delta/mcse),df=npaths-1)
    stopifnot(all(is.finite(p)))
    data.frame(arm[rep(1,nrow(diffs)),],moment=rownames(diffs),npaths,delta,mcse,p,row.names=NULL)
  })
  tab <- do.call(rbind,out)
  tab$holm_p <- ave(tab$p,tab$mistimed,FUN=function(p) p.adjust(p,"holm"))
  dir.create(dest,recursive=TRUE,showWarnings=FALSE)
  write.csv(tab,file.path(dest,"impact_geweke.csv"),row.names=FALSE)
  print(with(tab,table(mistimed, rejected=holm_p<.05)))
}
