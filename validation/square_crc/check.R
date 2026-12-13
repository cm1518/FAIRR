# Rscript --vanilla validation/square_crc/check.R [fits]
source("validation/square_crc/reduce.R")
for(truth in c("recursive","dense")) {
  d <- square_data(truth,1L,"pilot")
  stopifnot(identical(dim(d$shocks),c(271L,2L)),identical(dim(d$Y),c(271L,245L)),
            identical(dim(d$slopes),c(245L,2L,2L,9L)))
  x <- d$kernel
  stopifnot(abs(diff(x[1,1,,1])+.35)<1e-12,abs(diff(x[2,1,,4])+.22)<1e-12,
            abs(diff(x[1,2,,1])+.16*(truth=="dense"))<1e-12)
  # Check all mixed impact branches and bound the feedback from past
  # innovations in the weighted sup norm, independently of the sign sequence.
  s <- as.matrix(expand.grid(1:2,1:2))
  K <- matrix(0,2,2)
  inverse <- list()
  for(k in 1:4) {
    B <- cbind(x[,1,s[k,1],1],x[,2,s[k,2],1])
    stopifnot(det(B)>0)
    inverse[[k]] <- solve(B)
    bound <- Reduce("+",lapply(2:9,function(h) {
      pmax(abs(solve(B,x[,,1,h])),abs(solve(B,x[,,2,h])))
    }))
    K <- pmax(K,bound)
  }
  w <- if(truth=="dense") c(1.25,1) else c(1,1)
  contraction <- max((K%*%w)/w)
  stopifnot(contraction<1)
  # Starting from the first eight shocks and the true factors only, recover
  # each remaining shock. This also checks the centering and lag convention.
  u <- d$shocks
  u[9:271,] <- NA_real_
  for(t in 9:271) {
    residual <- d$F[t,]+(rowSums(x[,2,1,])-rowSums(x[,2,2,]))/sqrt(2*pi)
    for(j in 1:2) for(h in 1:8) {
      a <- u[t-h,j]
      residual <- residual-x[,j,1L+(a<0),h+1L]*a
    }
    candidate <- t(vapply(inverse,function(m) drop(m%*%residual),numeric(2L)))
    valid <- rowSums((candidate<0)==(s==2L))==2L
    stopifnot(sum(valid)==1L)
    u[t,] <- candidate[valid,]
  }
  err <- max(abs(u-d$shocks))
  stopifnot(err<1e-10)
  cat(truth," maximum inversion error ",err," contraction bound ",contraction,"\n",sep="")
}
stopifnot(identical(square_data("dense",1L)$m,square_data("recursive",1L)$m),
          !identical(square_data("dense",1L)$m,d$m))
pilot <- square_schedule(1L)
pilot$input <- square_cells$input[pilot$cell]
pilot$elapsed <- 200
pilot$min_bulk <- pilot$min_tail <- 150
pilot$max_rhat <- c(1.16,rep(1.02,31))
pilot$min_bulk[5] <- 25
sel <- square_select(pilot)
stopifnot(all(sel$iter[sel$cell==pilot$cell[1]]==4000000L),
          all(sel$iter[sel$cell==pilot$cell[5]]==2400000L),sum(sel$iter==600000L)==24L)
b <- square_budget(sel,"2026-12-01T00:00:00Z",as.POSIXct("2026-12-01 01:00",tz="UTC"))
stopifnot(b$tasks==32*b$replications,b$compute_hours<59,b$deadline_utc=="2026-12-04T00:00:00Z",
          b$compute_hours+sum(sel$allowance+150)/8/3600>59-600/3600)
check_fits <- function() {
  # Small panels run through the same four-chain driver and results verifier.
  tmp <- tempfile()
  stopifnot(dir.create(tmp))
  home <- setwd(tmp)
  on.exit(setwd(home))
  dir.create("plans")
  sel$iter <- 80L
  plan <- square_schedule(1L,sel)
  b$replications <- 1L
  b$tasks <- nrow(plan)
  sizes <- list(p=8L,T=28L,retained=10L,cores=1L)
  job <- Sys.getenv("JOB_ID","98765")
  Sys.setenv(JOB_ID=job)
  write.table(plan,"plans/production.tsv",sep="\t",row.names=FALSE,quote=FALSE)
  write.table(data.frame(production=job),"plans/jobs.tsv",sep="\t",row.names=FALSE,quote=FALSE)
  write.csv(b,"plans/budget.csv",row.names=FALSE)
  write.csv(sel,"plans/selected.csv",row.names=FALSE)
  write.csv(pilot,"plans/pilots.csv",row.names=FALSE)
  saveRDS(square_source(),"plans/source.rds")
  for(i in plan$task) {
    x <- do.call(square_run,c(list("report",plan[i,],square_file("report",i)),sizes))
    if(i %in% c(1L,32L)) {
      out <- paste0("result",i)
      square_reduce(job,out,sizes)
      s <- square_verify(out)
      stopifnot(sum(s$state=="returned")==i)
    }
  }
  z <- read.csv("result32/paired.csv")
  stopifnot(nrow(z)==4L*(5L+6L)*4L,all(z$n==1L))
  cat("Verified all 32 small fits, including interim and complete reports.\n")
}
if(identical(commandArgs(TRUE),"fits")) check_fits()
