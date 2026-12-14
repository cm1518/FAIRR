# Summaries of the local replay, kept separate from CRC diagnostics.
args <- commandArgs(TRUE)
stopifnot(length(args)==2L,dir.exists(args[2]))
source("code/panel.R")
objects <- lapply(1:16, function(i) {
  j <- (i-1L)%/%4L+1L
  k <- (i-1L)%%4L+1L
  seed <- 912000L+100L*j+k-1L
  x <- readRDS(file.path(args[1],paste0(seed,".rds")))
  stopifnot(x$chain==k, x$target==targets[j],x$seed==seed,
            identical(dim(x$geometry),c(1200L,9L)),
            all(is.finite(x$geometry)),all(x$geometry[,"log_bound"]<=0),
            all(x$geometry[,-1L]>0))
  x
})
describe <- function(a) {
  z <- do.call(rbind,lapply(a,"[[","geometry"))
  sd <- z[,-1L]
  ub <- exp(z[,"log_bound"])
  q <- function(x,p) quantile(x,p,names=FALSE)
  data.frame(states=nrow(z),coordinates=length(sd),
             sd05=q(sd,.05), median_sd=median(sd), sd95=q(sd,.95),
             median_step_ratio=median(1/sd),
             ub_median=median(ub), ub95=q(ub,.95), ub_mean=mean(ub),
             ub_max=max(ub), less_than_one_per_million=sum(ub<1e-6))
}
rows <- lapply(objects,function(a)
  data.frame(target=a$target,chain=a$chain,seed=a$seed,describe(list(a))))
overall <- lapply(targets,function(t)
  data.frame(target=t,describe(Filter(function(a) a$target==t,objects))))
overall[[5L]] <- data.frame(target="all",describe(objects))
tables <- list(geometry=do.call(rbind,overall), geometry_chains=do.call(rbind,rows))
for (key in names(tables))
  write.csv(tables[[key]],file.path(args[2],paste0(key,".csv")),row.names=FALSE)
print(tables$geometry,digits=4,row.names=FALSE)
