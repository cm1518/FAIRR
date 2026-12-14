# Scientific figures for the study README. From paper/ with Poppler available.
args <- commandArgs(TRUE)
stopifnot(length(args)==2L)
src <- args[1]
out <- args[2]
dir.create(out,showWarnings=FALSE,recursive=TRUE)
d <- read.csv(file.path(src,"diagnostics.csv"))
b <- read.csv(file.path(src,"batches.csv"))
col_chain <- c("#155b91","#b5471e","#197356","#724690")
ink <- "#192d38"
light <- "#556b75"
labels <- c(monetary="Monetary policy",fiscal="Fiscal news",technology="Technology",oil="Oil supply news")
methods <- c(baseline="Baseline",local="Both local updates",tempered="With tempering",full="With tempering and history moves")
stopifnot(nrow(d)==448L,nrow(b)==1536L,
          !anyDuplicated(b[c("method","target","chain","through")]))
b <- b[b$method %in% names(methods),]
b <- b[order(b$chain,b$through),]
render <- function(stem,title,units,key) {
  tmp <- tempfile(fileext=".pdf")
  pdf(tmp,width=13.4,height=9.7,family="Helvetica",pointsize=12,useDingbats=FALSE)
  par(mai=rep(0,4),fg=ink,col=ink,xaxs="i",yaxs="i")
  plot.new()
  plot.window(c(0,1),c(0,1))
  text(.022,.965,title,adj=0,font=2,cex=1.62)
  text(.022,.927,paste0(units,". Each point averages 100 saved draws over 100,000 sweeps."),adj=0,cex=1.02,col=light)
  for(j in 1:4) {
    x <- .672+.078*(j-1)
    segments(x,.958,x+.019,.958,col=col_chain[j],lwd=2)
    points(x+.0095,.958,col=col_chain[j],pch=14+j,cex=.95)
    text(x+.025,.958,paste("Chain",j),adj=0,cex=.85)
  }
  segments(.022,.899,.982,.899,col="#a5b3b9",lwd=.8)
  x0 <- .168
  dx <- .207
  top <- .844
  dy <- .187
  for(i in seq_along(labels)) {
    y <- top-(i-1)*dy
    text(.022,y-.092,labels[i],font=2,cex=1.04,adj=0)
  }
  for(k in seq_along(methods)) {
    x <- x0+(k-1)*dx
    text(x+.09,.869,methods[k],font=2,cex=if(k==4) .90 else 1)
  }
  text(.576,.054,"Millions of sweeps, including 1.2 million warmup sweeps",cex=.97)
  text(.022,.018,"Each panel reports rank-normalized split R-hat for the four chains. Chain means serve as diagnostics only.",adj=0,col=light,cex=.93)
  y_lim <- ceiling(max(abs(b[[key]]))/.2)*.2
  for(i in seq_along(labels)) for(k in seq_along(methods)) {
    y <- top-(i-1)*dy
    x <- x0+(k-1)*dx
    sel <- function(table) table$target==names(labels)[i] & table$method==names(methods)[k]
    z <- b[sel(b),]
    rhat <- d$rhat[sel(d) & d$field==key]
    stopifnot(nrow(z)==48, length(rhat)==1L,is.finite(rhat),
              all(z$chain==rep(1:4,each=12)),all(z$through==rep(13:24,4)*1e5))
    par(fig=c(x,x+.18,y-.156,y-.028),mai=rep(0,4),new=TRUE)
    plot.new()
    plot.window(c(1.27,2.43),c(-1.06,1.06)*y_lim,xaxs="i",yaxs="i")
    at <- c(-y_lim,0,y_lim)
    abline(h=at,col=c("#d6dfe2","#8ea0a9","#d6dfe2"),lwd=c(.75,1,.75))
    if(k==1L) axis(2,at,formatC(at,format="f",digits=1),tick=FALSE,mgp=c(0,.36,0),
                    las=1,cex.axis=.85,col.axis=light)
    if(i==4L) axis(1,c(1.3,1.8,2.4),tick=FALSE,mgp=c(0,.42,0),cex.axis=.85,col.axis=light)
    for(j in 1:4) {
      a <- z[z$chain==j,]
      lines(a$through/1e6,a[[key]],col=col_chain[j],lwd=1.6)
      points(a$through/1e6,a[[key]],col=col_chain[j],pch=14+j,cex=.56)
    }
    mtext(sprintf("R-hat %.3f",rhat),side=3,adj=.5,line=.1,col=light,cex=.84)
  }
  dev.off()
  prefix <- file.path(out,stem)
  stopifnot(system2("pdftoppm",c("-singlefile","-r","145","-png",shQuote(tmp),shQuote(prefix)))==0,
            file.exists(paste0(prefix,".png")))
  unlink(tmp)
}
render("gdp","One-year GDP asymmetry","Log points","GDPC1")
render("unemployment","One-year unemployment asymmetry","Percentage points","UNRATE")
