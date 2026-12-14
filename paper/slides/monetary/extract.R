# Run from paper/. The task IDs are from the verified 96-temperature study.
# Only the temperature-one paths from the monetary fits enter this deck.
source("code/panel.R")
source("code/extract.R")
args <- commandArgs(TRUE)
dest <- if (length(args)) args[1] else "slides/monetary/results"
dir.create(dest, recursive=TRUE, showWarnings=FALSE)
root <- "cache/monetary-1947132"
in_dir <- "us_mixing/results"
tab <- function(n) read.csv(file.path(in_dir,paste0(n,".csv")))
store <- function(x,n) write.csv(x,file.path(dest,paste0(n,".csv")),row.names=FALSE)
near <- function(a,b,tol=1e-10) {
  stopifnot(length(a)==length(b), all(is.finite(a)), all(is.finite(b)),
            all(abs(a-b) <= tol * pmax(1,abs(b))))
}
mon <- function(z) subset(z,target=="monetary")
chains <- subset(mon(tab("chains")),method %in% c("tempered","full"))
stopifnot(identical(chains$task,c(1:4,17:20)),all(chains$job==1947132),
          identical(chains$chain,rep(1:4,2)),all(chains$seed==rep(912100:912103,2)))
check <- mon(tab("diagnostics"))
stopifnot(all(subset(check,method %in% c("tempered","full"))$pass))
support_m <- mon(read.csv("results/support.csv"))
panel <- load_panel()
avail <- which(is.finite(panel$z[,"monetary"]))
z <- panel$z[avail,"monetary"]
y <- panel$y[avail,]
scales <- apply(y,2,sd)
stopifnot(length(z)==155L,ncol(y)==209L,identical(names(z),rownames(y)),
          names(z)[1]=="1969Q2",names(z)[9]=="1971Q2",names(z)[155]=="2007Q4",
          support_m$first==names(z)[1], support_m$last==names(z)[155],
          identical(unname(panel$codes[outcomes]),c(5L,2L,5L,5L,5L,5L,2L,5L,5L,5L,6L)))
near(c(sum(z>0),sum(z<0),sum(z==0),sd(z),max(z^2)/sum(z^2)),
     unlist(support_m[c("positive","negative","zero","sd","largest_share")]))
stopifnot(names(z)[which.max(abs(z))]==support_m$extreme)
# Retain the economic zero. Only the quarterly sums in standard deviation
# units are needed for the chart. No source workbook or monthly data.
store(data.frame(quarter=names(z),standardized=unname(units(z)),
                 likelihood=seq_along(z)>8L),"narrative")
power <- mon(tab("temperatures"))
# One matrix of response paths per method and chain.
get_chain <- function(k) {
  row <- chains[k,]
  path <- file.path(root,row$task)
  meta <- readRDS(file.path(path,"setup.rds"))
  done <- readRDS(file.path(path,"complete.rds"))
  grid <- power[power$method==row$method,]
  stopifnot(meta$target=="monetary",meta$chain==row$chain,meta$seed==row$seed,
            meta$method==row$method, meta$job==row$job, meta$task==row$task,
            meta$series==209L, meta$quarters==155L,done$blocks==12L,
            identical(unname(meta$schedule),c(2400000L,1200000L,1000L,100L)),
            identical(meta$powers,c(grid$cold_hex,tail(grid$hot_hex,1))),
            all(done$exchanges$accepted>0),done$exchanges$trips==row$trips)
  near(meta$scales[outcomes],scales[outcomes])
  batches <- lapply(1:12,function(j) {
    d <- readRDS(file.path(path,sprintf("draws-%02d.rds",j)))
    b <- readRDS(file.path(path,sprintf("block-%02d.rds",j)))
    stopifnot(b$info$iteration==1200000+j*100000,nrow(b$trace)==100,
              identical(dimnames(d$loadings)[[1]],outcomes),all(d$c>0),
              all(d$full_impact[2,2,,]>0),all(d$loadings["GDPC1",1,]==1),
              all(d$loadings["GDPC1",2,]==0),all(d$loadings["PCECTPI",1,]==0),
              all(d$loadings["PCECTPI",2,]==1))
    dets <- do.call(cbind,lapply(1:2,function(s) sapply(1:2,function(t)
      d$full_impact[1,1,s,]*d$full_impact[2,2,t,]-d$full_impact[2,1,s,]*d$full_impact[1,2,t,])))
    near(sign(dets),rep(b$trace[,"orientation"],4))
    # Independent reconstruction, checking every series and sign against
    # the original paper's matrix multiplication in one_kernel().
    original <- one_kernel(d)
    paths <- array(NA_real_,c(100,length(outcomes),9,4),
      dimnames=list(NULL,outcomes,0:8,c("tightening","easing","gap","slope")))
    for(s in 1:2) {
      value <- d$full_impact[,1,s,]
      for(h in 0:8) {
        if(h) value <- value+d$a[,1,s,]*exp(-.5*((h-d$b[,1,s,])/d$c[,1,s,])^2)
        resp <- t(d$loadings[,1,])*value[1,]+t(d$loadings[,2,])*value[2,]
        ref <- apply(original[,1,s,seq_len(h+1L),,drop=FALSE],c(5,1),sum)
        near(resp,ref)
        # PCECTPI is twice differenced. Its cumulative response gives the
        # change in quarterly PCE inflation, not the change in the price level.
        paths[,,h+1L,s] <- sweep(resp,2,scales[outcomes],"*")*c(1,-1)[s]
      }
    }
    paths[,,,3] <- paths[,,,1]+paths[,,,2]
    paths[,,,4] <- (paths[,,,1]-paths[,,,2])/2
    for(i in 1:2) {
      ref <- b$trace[,c(if(i==1) c("gdp_plus","gdp_minus") else c("u_plus","u_minus"),outcomes[i])]
      near(paths[,i,4,1:3],ref,1e-13)
      # After comparing the two computations, preserve the original bytes
      # of the prespecified annual series. Even a last-bit change in a sum
      # can break the tie at the median in the folded rank diagnostic.
      paths[,i,4,1:3] <- ref
      paths[,i,4,4] <- (ref[,1]-ref[,2])/2
    }
    stopifnot(all(is.finite(paths)))
    paths
  })
  array(unlist(lapply(batches,function(a) aperm(a,c(2,3,4,1))),use.names=FALSE),
        c(length(outcomes),9L,4L,1200L),dimnames=c(dimnames(batches[[1]])[-1],list(NULL)))
}
all_paths <- lapply(seq_len(nrow(chains)),get_chain)
get_draws <- function(method,series,h,k) {
  x <- vapply(all_paths[chains$method==method],function(a) a[series,h+1L,k,],numeric(1200))
  stopifnot(identical(dim(x),c(1200L,4L)))
  x
}
# Each central interval uses that quantity's draws. Never add interval endpoints.
responses <- list()
bands <- list()
for(method in c("tempered","full")) {
  for(series in outcomes) for(h in 0:8) for(kind in c("tightening","easing","gap","slope")) {
    m <- get_draws(method,series,h,kind)
    info <- posterior_summary(m)
    responses[[length(responses)+1L]] <- data.frame(method,series,h,kind,
        info[c("mean","lo","hi","mcse","rhat","bulk","tail","pass")],
        sd=sd(c(m)),prob_positive=mean(m>0))
  }
  # Joint posterior box across both primary gap paths at all 9 horizons.
  # Standardize within each coordinate before taking a draw-by-draw maximum.
  keys <- expand.grid(h=0:8,series=c("GDPC1","UNRATE"),stringsAsFactors=FALSE)
  g <- vapply(seq_len(nrow(keys)),function(i)
    as.vector(get_draws(method,keys$series[i],keys$h[i],"gap")),numeric(4800))
  center <- colMeans(g)
  s <- apply(g,2,sd)
  statistic <- apply(abs(scale(g,center=center,scale=s)),1,max)
  critical <- quantile(statistic,.95,names=FALSE,type=1)
  stopifnot(mean(statistic<=critical)>=.95)
  bands[[method]] <- data.frame(method,keys,mean=center,sd=s,critical=critical,
        low=center-critical*s,high=center+critical*s,coverage=mean(statistic<=critical))
}
responses <- do.call(rbind,responses)
bands <- do.call(rbind,bands)
stable <- mon(tab("stable_gaps"))
for(i in seq_len(nrow(stable))) {
  x <- stable[i,]
  y1 <- subset(responses,method==x$method & series==x$field & kind=="gap" & h==3)
  y2 <- subset(check,method==x$method & field==x$field)
  stopifnot(nrow(y1)==1L,nrow(y2)==1L,y1$pass)
  near(as.numeric(y1[c("mean","sd","lo","hi","mcse")]),as.numeric(x[c("mean","sd","lower","upper","mcse")]))
  near(as.numeric(y1[c("rhat","bulk","tail")]),as.numeric(y2[c("rhat","bulk","tail")]))
}
store(responses,"responses")
store(bands,"joint_bands")
cat("Verified eight monetary chains, 9,600 retained states and all reconstructed signed response paths.\n")
print(with(responses,table(method,pass)))
print(subset(responses,method=="tempered" & h==3 & series %in% c("GDPC1","UNRATE","PCECTPI","FEDFUNDS")),
      digits=5,row.names=FALSE)
