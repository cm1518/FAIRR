# Regenerate the numeric section of benchmark.md from the tables in results/.
args <- commandArgs(TRUE)
dir <- "validation/factor_fair/joint_sampler"
src <- if (length(args)) args[1] else file.path(dir,"results")
template <- file.path(dir,"benchmark.md")
dest <- if (length(args)>1L) args[2] else template
read_table <- function(key) read.csv(file.path(src,paste0("benchmark_",key,".csv")))
fits <- read_table("fits")
pairs <- read_table("pairs")
summary_table <- read_table("summary")
proposals <- read_table("proposals")
targets <- read_table("targets")
arms <- c("current","shocks","parameters","both")
labels <- c("Current","Shocks","Parameters","Both")
numbers <- function(x,digits=0) {
  ifelse(is.finite(x),formatC(x,digits=digits,format="f"),"—")
}
line <- function(...) paste("|",paste(...,sep=" | "),"|")
report <- function() {
  cat("## Short runs\n\n")
  cat(sprintf("%d of %d short fits returned. ",sum(fits$ok[fits$size!="delayed"]),sum(fits$size!="delayed")))
  cat("Each entry gives the number passing the lag-three mixing checks, the median bulk ESS and the median elapsed seconds. Small panels have three matched datasets per design and wide panels have one. ESS estimates from poorly mixed chains are provisional.\n\n")
  cat(line("Panel, model and target","Current","Shocks","Parameters","Both"),"\n",sep="")
  cat("|---|---:|---:|---:|---:|\n")
  for (panel in c("small","wide")) for (design in c("symmetric","dense")) for (z in c("observed","proxy")) {
    x <- subset(summary_table,size==panel & model==design & input==z)
    x <- x[match(arms,x$arm),]
    stopifnot(identical(x$arm,arms))
    title <- paste(if (panel=="small") "Small" else "Wide",
                   if (design=="symmetric") "symmetric" else "dense asymmetric",
                   if (z=="observed") "observed" else "two proxies",sep=", ")
    entries <- paste0(x$pass,"/",x$attempted,", ",numbers(x$median_bulk),", ",numbers(x$seconds,1)," s")
    cat(line(title,paste(entries,collapse=" | ")),"\n",sep="")
  }
  eligible <- with(pairs,size!="delayed" & arm!="current" & qualified_pair)
  cat(sprintf("\n%d of %d short matched comparisons cleared the mixing checks in both arms for the lag-three target. ",
              sum(eligible),sum(pairs$size!="delayed" & pairs$arm!="current")))
  if (!any(eligible)) cat("These runs cannot establish an ESS-per-second gain on the main target. ")
  cat("For other quantities, the [individual diagnostics](results/benchmark_targets.csv) report separate mixing checks.\n\n")
  for (panel in c("small","wide")) {
    x <- subset(proposals,size==panel & model=="dense")
    rates <- function(kind) vapply(c("observed","proxy"),function(z)
      median(x$rate[x$input==z & x$block==kind])*100,0)
    a <- rates("shock")
    b <- rates("shock_sign_change")
    cat(sprintf("On %s panels, the dense model accepted a median %.1f%% of asymmetric shock blocks with an observed target and %.1f%% with two proxies. Among windows proposing a sign change the corresponding rates were %.1f%% and %.1f%%. ",
                panel,a[1],a[2],b[1],b[2]))
  }
  pr <- subset(proposals,size!="delayed" & block=="parameter")
  cat(sprintf("Joint parameter acceptance had a median of %.1f%% across the short fits with this move.\n\n",100*median(pr$rate)))
  cat("## Longer one-factor comparison\n\n")
  cat("The table follows the lag-three difference in signed slopes. Each ratio divides bulk ESS per second by the current sampler's value on the same data. The reported error is the Monte Carlo standard error of the posterior mean.\n\n")
  cat(line("Arm","Mean","MC error","R-hat","Bulk ESS","Tail ESS","Seconds","Bulk ESS/s","Ratio"),"\n",sep="")
  cat("|---|---:|---:|---:|---:|---:|---:|---:|---:|\n")
  x <- subset(pairs,size=="delayed")
  x <- x[match(arms,x$arm),]
  for (i in seq_along(arms)) {
    cat(line(labels[i],numbers(x$estimate[i],4),numbers(x$mcse[i],4),numbers(x$rhat[i],4),
             numbers(x$bulk[i]),numbers(x$tail[i]),numbers(x$elapsed[i],1),
             numbers(x$bulk_per_second[i],1),numbers(x$bulk_ratio[i],2)),"\n",sep="")
  }
  h0 <- subset(targets,size=="delayed" & term %in% c("impact_positive","impact_negative"))
  cat(sprintf("\n%d of %d reported impact responses in the long runs passed the mixing checks. The 95%% intervals included the true zero impact in %d of those %d reported responses.\n",
              sum(h0$pass),nrow(h0),sum(h0$cover),nrow(h0)))
}
lines <- readLines(template,encoding="UTF-8")
begin <- which(lines=="<!-- BEGIN LOCAL BENCHMARK -->")
end <- which(lines=="<!-- END LOCAL BENCHMARK -->")
stopifnot(length(begin)==1L,length(end)==1L,begin<end)
writeLines(c(lines[seq_len(begin)],capture.output(report()),lines[end:length(lines)]),dest)
