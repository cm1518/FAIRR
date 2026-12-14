# After collect.sh use "interim" for common prefixes within each target.
# A final reduction requires 16 verified task receipts, 608 full batches and
# diagnostics based on four complete chains for every quantity.
args <- commandArgs(TRUE)
stopifnot(length(args)==2L, args[1] %in% c("interim","final"))
final <- args[1] == "final"
dest <- args[2]
source("us_crc/diagnose.R")
base <- file.path("cache",paste0("us-",job),"runs",job)
dir.create(dest,showWarnings=FALSE,recursive=TRUE)

scores <- chains <- histories <- paths <- orientation <- fixed <- ranks <- proposals <- list()
for (j in 1:4) {
  target <- targets[j]
  tasks <- (j-1L)*4L + 1:4
  numbers <- vapply(tasks, function(i) {
    file <- list.files(file.path(base,i),"^block-[0-9]+\\.rds$")
    if (!length(file)) return(-1L)
    stopifnot(identical(file,sprintf("block-%02d.rds",seq_along(file)-1L)))
    length(file)-1L
  },1L)
  cat(target, numbers,"blocks\n")
  if (final) stopifnot(all(numbers == blocks))
  common <- min(numbers)
  if (common*block < original) next
  fits <- lapply(tasks,function(i) read_task(base,i,common,complete=final))
  stopifnot(all(vapply(fits, function(x) identical(x$meta$scales,fits[[1L]]$meta$scales),TRUE)))
  m <- lapply(fits,"[[","trace")
  n <- common * block
  windows <- intervals(n,interim=!final)
  ranks[[target]] <- rank_counts(m,target,"CRC",windows)
  scores[[target]] <- diagnose(m,target,windows,
        fields=if (final) setdiff(required,"orientation") else primary)
  end <- seq(original,n,by=original)
  rolling <- data.frame(window="fixed",first=end-original+1L,last=end)
  fixed[[target]] <- diagnose(m,target,rolling)
  cuts <- windows$last[windows$window=="prefix"]
  chains[[target]] <- bind(lapply(cuts,function(k)
    bind(lapply(fits,chain_stats,through=k))))
  proposals[[target]] <- bind(lapply(cuts,function(k)
    bind(lapply(fits,parameter_stats,through=k))))
  histories[[target]] <- bind(lapply(cuts,function(k) compare_histories(fits,k)))
  paths[[target]] <- bind(lapply(1:4,function(k) block_means(m[[k]],target,k,"CRC")))
  orientation[[target]] <- bind(lapply(fits,function(f) {
    bind(lapply(f$blocks,function(b) {
      a <- b$info
      data.frame(target=target,chain=f$meta$chain,through=a$iteration,
                 sweeps=step, switches=a$changes, negative=a$negative, endpoint=a$end_sign,
                 elapsed=a$elapsed,gdp=mean(b$trace[,"GDPC1"]),
                 unemployment=mean(b$trace[,"UNRATE"]))
    }))
  }))
}
if(!length(scores)) {
  cat("Awaiting four complete original-length chains for at least one shock.\n")
  quit(save="no",status=0L)
}
summary <- bind(scores)
out <- list(diagnostics=summary,ranks=bind(ranks),chains=bind(chains),histories=bind(histories),
            proposals=bind(proposals),
            blocks=bind(paths),orientation=bind(orientation),fixed=bind(fixed))
if (final) {
  stopifnot(nrow(summary)==4*7*14, nrow(out$chains)==16*5,
            nrow(out$histories)==4*6*5, nrow(out$blocks)==16*228,
            nrow(out$orientation)==38*16, nrow(out$fixed)==8*19)
}
for (name in names(out))
  write.csv(out[[name]],file.path(dest,paste0(name,".csv")),row.names=FALSE)
print(subset(summary, field %in% primary & window=="prefix",
      c("target","field","through","rhat","bulk","tail","spread","pass")),digits=4,row.names=FALSE)
