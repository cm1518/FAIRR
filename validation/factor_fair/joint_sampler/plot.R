# Produce the paired pilot figure from scored simulations only.
args <- commandArgs(TRUE)
out <- if (length(args)) args[1] else "validation/factor_fair/joint_sampler/results"
b <- read.csv(file.path(out, "benchmark_pairs.csv"))
b <- b[b$size %in% c("small","wide"),]
stopifnot(nrow(b)==64L, all(b$ok), all(is.finite(b$bulk)), all(is.finite(b$rhat)))
s <- c("current","shocks","parameters","both")
method <- c("Current", "Joint shocks", "Joint parameters", "Both")
color <- c("#667788", "#2776AB", "#008676", "#6446A1")
ink <- "#142D43"
slate <- "#476077"
grid <- "#DDE5EB"
# Plot from 1 to at least 2,000 on a common log scale, including all draws.
top <- max(2000,max(b$bulk)*1.1)
stopifnot(min(b$bulk)>=1)
png(file.path(out,"mixing.png"), width=2200, height=1550, res=170, bg="white")
par(mar=c(0,0,0,0), xaxs="i", yaxs="i", family="sans")
plot.new()
plot.window(c(0,100), c(0,100))
label <- function(x,y,name,cex=1,font=1,col=ink,align=0) {
  text(x,y,name,cex=cex,font=font,col=col,adj=c(align,.5))
}
label(2,96.8,"How well do the chains mix at horizon three?",1.47,2)
label(2,92.8,"Four chains per fit, 16,000 sweeps each. Dots show median bulk ESS and lines span the observed range.",.94,col=slate)
groups <- c("Symmetric   /   Observed shock","Symmetric   /   Two weak instruments",
            "Asymmetric dense   /   Observed shock","Asymmetric dense   /   Two weak instruments")
y0 <- 80-(0:3)*17.5
for (g in 1:4) {
  rect(1.7,y0[g]-1.55,98.3,y0[g]+1.55,col="#EFF4F7",border=NA)
  label(2.3,y0[g],groups[g],.9,2)
  for (i in 1:4) label(2.5,y0[g]-1.2-3.04*i,method[i],.85,col=color[i])
}
for (k in 1:2) {
  start <- c(20,61)[k]
  x <- function(z) start + 22*log10(z)/log10(top)
  ticks <- c(1,5,20,100,400,2000)
  label(start,88.6,c("12 series, 144 dates, 3 panels","245 series, 271 dates, 1 panel")[k],1.04,2)
  label(start+26.8,84.8,"ESS",.82,2,slate,1)
  label(start+32.4,84.8,"R-hat",.82,2,slate,1)
  label(start+38,84.8,"Pass",.82,2,slate,1)
  for (a in ticks) label(x(a),84.8,format(a),.8,if (a==400) 2 else 1,
                         if (a==400) "#AB5111" else slate,.5)
  for (g in 1:4) {
    z <- b[b$size==c("small","wide")[k] &
           b$input==c("observed","proxy")[(g-1)%%2+1] &
           b$model==if (g<=2) "symmetric" else "dense",]
    for (a in ticks) segments(x(a),y0[g]-1.6,x(a),y0[g]-15.1,
                              col=if (a==400) "#CB782F" else grid, lty=if (a==400) 2 else 1)
    for (i in 1:4) {
      group <- z[z$arm==s[i],]
      stopifnot(nrow(group)==c(3L,1L)[k])
      ess <- group$bulk
      y <- y0[g]-1.2-3.04*i
      passes <- sum(group$pass)
      segments(x(min(ess)),y,x(max(ess)),y,lwd=2,col=color[i])
      points(x(median(ess)),y,pch=16,cex=1.02,col=color[i])
      label(start+26.8,y,round(median(ess)),.84,1,ink,1)
      label(start+32.4,y,sprintf("%.3f",median(group$rhat)),.84,1,ink,1)
      label(start+38,y,paste0(passes,"/",nrow(group)),.84,if (passes) 2 else 1,
            if (passes) "#00705F" else slate,1)
    }
  }
}
segments(2,9.8,98,9.8,col=grid)
label(2,7.1,"Pass requires R-hat below 1.01 and both bulk and tail ESS of at least 400. The dashed lines mark 400 on a log scale.",.85,col=slate)
label(2,3.7,"The target is the first anchor's shared slope under symmetry and the signed slope difference under asymmetry. R-hat is the median.",.85,col=slate)
invisible(dev.off())
