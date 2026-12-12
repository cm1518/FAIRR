# Check the paired local results and summarize all scalar quantities.
# Rscript --vanilla validation/factor_fair/joint_sampler/mixing.R [scored directory]
args <- commandArgs(TRUE)
out <- if (length(args)) args[1] else "validation/factor_fair/joint_sampler/results"
read_result <- function(x) read.csv(file.path(out,paste0("benchmark_",x,".csv")))
m <- read_result("fits")
b <- read_result("pairs")
a <- read_result("targets")
paths <- read_result("paths")
moves <- read_result("proposals")
stopifnot(nrow(m)==68L,all(m$ok),length(unique(m$binary))==1L,
          all(table(m$case,m$arm)==1L),all(m$chains==4L),
          all(m$elapsed>0),all(m$chain_seconds>0),
          !anyDuplicated(a[c("case","term","arm")]),all(is.finite(a$estimate)),
          all(a$pass==(is.finite(a$rhat) & a$rhat<1.01 & a$bulk>=400 & a$tail>=400)),
          all(moves$accepted<=moves$attempted),all(moves$failures==0),
          all(is.finite(paths$rmse)),all(abs(paths$correlation)<=1),
          all(paths$coverage>=0 & paths$coverage<=1),
          all(paths$sign_accuracy>=0 & paths$sign_accuracy<=1))
# Check truth, panel size, seeds, proxy channels and number of draws per case.
for (k in unique(m$case)) {
  rows <- subset(m,case==k)
  info <- rows[1L,]
  one <- subset(a,case==k)
  responses <- 2L+(info$r>1L) # impact, lag three and, if present, a cross-impact
  branches <- if (info$model=="symmetric") 1L else 3L
  quantities <- responses*branches+1L+3L*(info$input=="proxy")
  stopifnot(nrow(unique(rows[c("data_seed","seed","p","T","H","r","input","model",
                              "iter","warmup","thin","cores")]))==1L,
            all(table(one$arm,one$term)==1L),
            !anyDuplicated(unique(one[c("term","truth")])$term),
            nrow(one)==4L*quantities,
            all(table(paths$arm[paths$case==k])==info$r+(info$input=="proxy")),
            all(paths$dates[paths$case==k]==info$T-info$H))
}
# Match within the same simulation and functional. No ratios for failed pairs.
key <- c("case","term")
ref <- a[a$arm=="current",]
ref <- ref[match(paste(a$case,a$term),paste(ref$case,ref$term)),]
stopifnot(all(ref$case==a$case),all(ref$term==a$term),all(ref$truth==a$truth))
ok <- ref$pass & a$pass
a$bulk_ratio <- ifelse(ok,a$bulk_per_second/ref$bulk_per_second,NA_real_)
a$tail_ratio <- ifelse(ok,a$tail_per_second/ref$tail_per_second,NA_real_)
main <- merge(b,a,by=c(key,"arm"),suffixes=c(".saved",".recomputed"))
stopifnot(nrow(main)==68L)
for (field in c("bulk_ratio","tail_ratio","pass","rhat","estimate"))
  stopifnot(isTRUE(all.equal(main[[paste0(field,".saved")]],main[[paste0(field,".recomputed")]])))
short <- a[a$size!="delayed",]
s <- do.call(rbind,lapply(split(short,short[c("term","arm")],drop=TRUE),function(x) {
  data.frame(term=x$term[1],arm=x$arm[1],fits=nrow(x),pass=sum(x$pass),
             matched_pass=sum(!is.na(x$bulk_ratio)),
             median_bulk_ratio=median(x$bulk_ratio,na.rm=TRUE),
             median_tail_ratio=median(x$tail_ratio,na.rm=TRUE))
}))
write.csv(s,file.path(out,"benchmark_mixing.csv"),row.names=FALSE)
print(xtabs(pass~term+arm,s))
cat("Ratios in benchmark_mixing.csv apply to pairs passing for the same scalar quantity.\n")
