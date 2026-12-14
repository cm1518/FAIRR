# Recompute the original Apple Silicon results from locally retained draws.
# Run after make posterior. This step never starts a fit.
source("us_crc/design.R")
source("us_crc/diagnose.R")
args <- commandArgs(TRUE)
stopifnot(length(args) == 1L)
outdir <- args[1]
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
detailed <- list()
overview <- list()
traces <- list()
ranks <- list()
for (target in targets) {
  name <- paste0(target,"_observed_2400000")
  x <- readRDS(file.path("cache",paste0(name,".rds")))
  ref <- read.csv(file.path("results",paste0("posterior_",name,".csv")))
  ori <- read.csv(file.path("results",paste0("orientation_",name,".csv")))
  stopifnot(x$sweeps==2400000L, x$thin==thin, x$data$warmup==warmup, x$target==target,
            identical(x$data$chain_seeds,ori$seed))
  a <- lapply(x$draws,responses,scales=x$scales)
  stopifnot(all(vapply(a,nrow,1L)==original))
  windows <- data.frame(window=c(rep("prefix",4),"last_half","last_quarter"),
                        first=c(1,1,1,1,601,901),last=c(300,600,900,1200,1200,1200))
  rows <- diagnose(a,target,windows,platform="Original")
  full <- subset(rows,window=="prefix" & through==2400000)
  relevant <- subset(ref,check=="primary")
  keys <- c("rhat","bulk","tail","first","second","third","fourth")
  stopifnot(identical(full$field,relevant$series),
            max(abs(as.matrix(full[,c(keys[1:3],paste0("chain",1:4))]) -
                      as.matrix(relevant[,keys])))<1e-9)
  overview[[target]] <- rows
  ranks[[target]] <- rank_counts(a,target,"Original",windows[4L,])
  detailed[[target]] <- bind(lapply(1:4,function(k) {
    t <- a[[k]]
    stopifnot(abs(mean(t[,"orientation"]<0) - ori$negative_fraction[k])<1e-12,
              sum(diff(t[,"orientation"])!=0)==ori$switches[k])
    data.frame(target, chain=k, seed=ori$seed[k], negative_fraction=ori$negative_fraction[k],
               switches=ori$switches[k], gdp=mean(t[,1]), unemployment=mean(t[,2]),
               gdp_sd=sd(t[,1]), unemployment_sd=sd(t[,2]))
  }))
  traces[[target]] <- bind(lapply(1:4,function(k) block_means(a[[k]],target,k,"Original")))
}
old <- bind(overview)
write.csv(old,file.path(outdir,"original.csv"),row.names=FALSE)
write.csv(bind(detailed),file.path(outdir,"original_chains.csv"),row.names=FALSE)
write.csv(bind(traces),file.path(outdir,"original_blocks.csv"),row.names=FALSE)
write.csv(bind(ranks),file.path(outdir,"original_ranks.csv"),row.names=FALSE)
print(subset(old, through==2400000 & window=="prefix"),digits=3)
