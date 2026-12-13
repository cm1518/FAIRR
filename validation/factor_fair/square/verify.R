# Verify the reported tests from their saved paired means and MCSEs.
args <- commandArgs(TRUE)
out <- if (length(args)) args[1] else "validation/factor_fair/square/results"
read_table <- function(name) read.csv(file.path(out,paste0(name,".csv")))
g <- read_table("geweke")
c0 <- read_table("controls")
f <- read_table("fixed")
arms <- c("baseline","column","transport","both")

verify_pairs <- function(tab,bad) {
  p <- with(tab,2*pt(-abs(delta/mcse),paths-1))
  holm <- ave(p,bad,FUN=function(x) p.adjust(x,"holm"))
  stopifnot(all(is.finite(p)),all(tab$mcse>0),max(abs(p-tab$p))<1e-10,
            max(abs(holm-tab$holm_p))<1e-10,all(holm[!bad]>=.05))
}
verify_pairs(g,g$control)
verify_pairs(c0,c0$broken)
regular <- subset(g,!control)
invalid <- subset(g,control)
totals <- unique(regular[c("arm","mode","S","proxy","paths","columns","transports")])
stopifnot(setequal(regular$arm,arms),all(table(regular$arm)==629L),
          !anyDuplicated(g[c("arm","mode","S","proxy","control","moment")]),
          all(tapply(totals$paths,totals$arm,sum)==34816L),
          all((totals$columns>0)==(totals$arm %in% c("column","both"))),
          all((totals$transports>0)==(totals$arm %in% c("transport","both"))),
          max(regular$max_factor_error)<1e-9,all(table(invalid$arm)==158L),
          all(with(invalid,tapply(holm_p<.05,list(arm,proxy),any))),
          all(table(c0$block,c0$broken)==6L),
          all(with(subset(c0,broken),tapply(holm_p<.05,block,any))))
z <- with(f,(chain-direct)/sqrt(chain_se^2+direct_se^2))
stopifnot(setequal(f$method,arms),all(table(f$method,f$quantity)==1L),
          length(unique(f$quantity))==13L,all(f$importance_ess>10000),
          all(f$draws==200000L),all(f$iterations==160000L),
          max(abs(z-f$z))<1e-9,max(abs(z))<4,max(f$rhat)<1.01)
print(with(g,table(arm,control,rejected=holm_p<.05)))
print(with(c0,table(block,broken,rejected=holm_p<.05)))
print(with(f,tapply(abs(z),method,max)))
