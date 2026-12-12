# Rscript --vanilla validation/factor_fair/joint_sampler/geweke.R [workers] [out] [seed offset]
# Repeat the five archived experiments with identical starting panels across
# methods. Each observation is an independent before/after difference.
source("validation/proxy_fair/geweke_factor.R")
source("validation/factor_fair/impact_geweke.R")
source("validation/factor_fair/audit/geweke_extended.R")
args <- commandArgs(TRUE)
workers <- if (length(args)) as.integer(args[1]) else 2L
out <- if (length(args)>1L) args[2] else "validation/factor_fair/joint_sampler/results"
offset <- if (length(args)>2L) as.integer(args[3]) else 0L
stopifnot(workers>0L, offset>=0L, offset<1e9)
dir.create(out, recursive=TRUE, showWarnings=FALSE)
set.seed(98321L+offset)
observed <- rnorm(15L)

# Include within-path sign transitions, dependence across dates, contemporaneous
# dependence across shocks, and the joint distribution of each response block.
extra <- function(st,H) {
  u <- st$u[,1]
  lag_product <- function(x) mean(head(x,-1)*tail(x,-1))
  j <- ncol(st$u)
  s <- ncol(st$target_impact)
  a <- st$a[j,1,s]
  b <- st$b[j,1,s] - H/2
  c_log <- log(st$c[j,1,s])
  g <- st$target_impact[j,s]
  z <- st[["target"]]
  v <- c(adjacent=u[H]*u[H+1], lag1=lag_product(u), lag2=mean(head(u,-2)*tail(u,-2)),
         sign_transitions=mean(diff(sign(u))!=0), impact_amplitude=g*a,
         impact_center=g*b, impact_width=g*c_log, amplitude_width=a*c_log,
         background_pair=st$impact[1,1,1]*st$a[1,2,1])
  if (j>1) v <- c(v, cross_history=mean(u*st$u[,j]))
  if (s==2) v <- c(v, gap_lag=(g-st$target_impact[j,1])*(a-st$a[j,1,1]))
  if (!is.null(z)) v <- c(v, target_lag=lag_product(z), target_u=mean(z*u),
                          missing_neighbor=z[7]*z[8], reliability_impact=st$proxy_rho[2]*g)
  tanh(v)
}

measure <- function(family, sides, proxies, mode, control, n, path) {
  pairs <- parallel::mclapply(seq_len(n)+offset, path, mc.cores=workers, mc.set.seed=FALSE)
  stopifnot(length(pairs)==n, all(vapply(pairs, is.numeric, logical(1))))
  d <- do.call(cbind,pairs)
  se <- apply(d,1,sd)/sqrt(n)
  stopifnot(ncol(d)==n, all(is.finite(d)), all(se>0))
  data.frame(family,sides,proxies,mode,control,paths=n,moment=rownames(d),
             delta=rowMeans(d),mcse=se,p=2*pt(-abs(rowMeans(d)/se),n-1),row.names=NULL)
}
difference <- function(pair) pair[,"after"]-pair[,"before"]

experiment <- function(method) {
  sampler <- function(...) kernel(..., joint_shock=method %in% c("shocks","both"),
                                  joint_parameter=method %in% c("parameters","both"))
  records <- list()
  save <- function(x) records[[length(records)+1L]] <<- x
  for (s in 1:2) for (bad in c(FALSE,TRUE)) {
    n <- if (bad) 256L else 1024L
    save(measure("observed",s,0L,"legacy",bad,n,function(i)
      difference(one_path(i,s,bad,observed,3L,sampler))))
    for (k in 1:2) save(measure("proxy",s,k,"legacy",bad,n,function(i)
      difference(proxy_factor_one_path(i,s,k,bad,sampler))))
  }
  design <- expand.grid(mode=c("recursive","dense"),proxy=c(FALSE,TRUE),sides=1:2,
                        mistimed=FALSE,stringsAsFactors=FALSE)
  design <- rbind(design,data.frame(mode="dense",proxy=FALSE,sides=2L,mistimed=TRUE))
  design$seed <- 10000L*seq_len(nrow(design))
  for (k in seq_len(nrow(design))) {
    arm <- design[k,]
    prior <- impact_prior(arm$mode,arm$sides)
    save(measure("restricted",arm$sides,2L*arm$proxy,arm$mode,arm$mistimed,
                 if (arm$mistimed) 384L else 1024L,function(i)
      difference(impact_geweke_path(i,arm,prior,arm$sides,sampler))))
  }
  for (dense in c(FALSE,TRUE)) for (s in 1:2) for (proxy in c(FALSE,TRUE)) {
    if (dense && (s==1L || !proxy)) next
    spec <- if (dense) prepare(dense_prior,1L,TRUE) else prepare(fair_impact(),2L,s==2L)
    for (bad in if (dense) c(FALSE,TRUE) else FALSE) {
      save(measure(if (dense) "orientation" else "default",s,2L*proxy,spec$mode,bad,
                   if (bad) 512L else 4096L, function(i) {
        a <- one(i,s,proxy,dense,bad,spec,sampler,extra)
        stopifnot(a$error<1e-9)
        a$diff
      }))
    }
  }
  tab <- do.call(rbind,records)
  tab$method <- method
  tab$seed_offset <- offset
  tab$holm_p <- ave(tab$p,tab$family,tab$control,FUN=function(p) p.adjust(p,"holm"))
  print(with(tab,table(family,control,holm_p<.05)))
  tab
}

if (sys.nframe()==0L) {
  methods <- c("current","shocks","parameters","both")
  results <- lapply(methods,function(m) {
    message(format(Sys.time()), " running ",m)
    experiment(m)
  })
  tab <- do.call(rbind,results)
  write.csv(tab,file.path(out,"geweke.csv"),row.names=FALSE)
  print(with(tab,table(method,control,rejected=holm_p<.05)))
  stopifnot(all(is.finite(tab$holm_p)))
}
