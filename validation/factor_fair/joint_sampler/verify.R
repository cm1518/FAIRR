# Check the saved Monte Carlo tables, including all replayed reference moments.
args <- commandArgs(TRUE)
root <- "validation/factor_fair"
out <- if (length(args)) args[1] else file.path(root,"joint_sampler","results")
load_table <- function(name) read.csv(file.path(out,paste0(name,".csv")))
a <- load_table("geweke")
b <- load_table("controls")
f <- load_table("fixed_panel")
follow <- load_table("replicate")
methods <- c("current","shocks","parameters","both")
stopifnot(setequal(unique(a$method),methods),all(a$seed_offset==0L),
          all(a$mcse>0),all(is.finite(a$holm_p)),
          !anyDuplicated(a[c("family","sides","proxies","mode","control","moment","method")]))
# Every sampler uses the same independent panels and the same moment list.
keys <- c("family","sides","proxies","mode","control","paths","moment")
reference <- a[a$method=="current",]
for (arm in methods) {
  arm_data <- a[a$method==arm,keys]
  rownames(arm_data) <- NULL
  stopifnot(identical(arm_data,reference[keys]))
}
# The earlier audit used smaller families for multiplicity correction. Compare
# unadjusted statistics on all shared moments, including the control paths.
match_old <- function(old, family, proxies, mode, control) {
  archived <- data.frame(family,sides=old$sides,proxies,mode,control,moment=old$moment)
  cols <- names(archived)
  archived$prior_delta <- if ("delta" %in% names(old)) old$delta else old$difference
  archived$prior_se <- old$mcse
  both <- merge(archived, reference, by=cols)
  stopifnot(nrow(both)==nrow(old),max(abs(both$prior_delta-both$delta))<1e-10,
            max(abs(both$prior_se-both$mcse))<1e-10)
  sum(!both$control)
}
x <- read.csv(file.path(root,"results","geweke.csv"))
n <- match_old(x,"observed",0,"legacy",x$arm!="production")
x <- read.csv("validation/proxy_fair/results/factor_geweke.csv")
n <- n+match_old(x,"proxy",x$proxies,"legacy",x$arm!="production")
x <- read.csv(file.path(root,"audit/results/impact_geweke.csv"))
n <- n+match_old(x,"restricted",2L*x$proxy,x$mode,x$mistimed)
x <- read.csv(file.path(root,"audit/results/geweke_extended.csv"))
n <- n+match_old(x,ifelse(x$family=="default","default","orientation"),2L*x$proxy,
                 ifelse(x$family=="default","recursive","dense"),x$family=="wrong_reflection")
stopifnot(n==631L)
cat(n,"previously reported production moments replicated.\n")

# Keep qualified and flagged outcomes in the report. Correct Holm families
# separately by sampler, experiment and deliberate-error status.
summary <- do.call(rbind,lapply(split(a,a[c("method","family","control")],drop=TRUE),function(x) {
  stopifnot(max(abs(x$holm_p-p.adjust(x$p,"holm")))<1e-10)
  data.frame(method=x$method[1],family=x$family[1],control=x$control[1],
             panels=sum(unique(x[c("sides","mode","proxies","paths")])$paths),
             moments=nrow(x),rejected=sum(x$holm_p<.05),min_holm=min(x$holm_p),
             max_z=max(abs(x$delta/x$mcse)))
}))
print(aggregate(cbind(panels,moments,rejected) ~ method+control,summary,sum))
write.csv(summary,file.path(out,"geweke_summary.csv"),row.names=FALSE)
print(subset(a,!control & holm_p<.05))
stopifnot(all(tapply(b$holm_p[b$broken]<.05,b$block[b$broken],any)),
          all(b$holm_p[!b$broken]>=.05))
first <- subset(a,method=="parameters" & family=="orientation" & !control)
stopifnot(nrow(follow)==nrow(first),all(follow$paths==32768L),all(follow$seed_offset>1e8),
          identical(follow$moment,first$moment))
print(follow[first$holm_p<.05,])
stopifnot(all(follow$holm_p>=.05))
old <- read.csv(file.path(root,"audit/results/fixed_panel.csv"))
same <- f[f$method=="current",names(old)]
stopifnot(nrow(f)==4*nrow(old),all(abs(same$chain-old$chain)<1e-10),
          all(is.finite(f$z)), max(abs(f$z))<4,max(f$rhat)<1.01)
print(aggregate(cbind(abs_z=abs(z),rhat) ~ method+iterations,f,max))
