# Reuse the wide panel's loadings, observation errors, Gaussian lag curves,
# and classical proxy design. Only horizon zero and the dataset seeds differ.
source("validation/large_panel_crc/design.R")
source("validation/large_panel_crc/score.R")

impact_cells <- expand.grid(estimator=c("legacy","recursive","dense"),
  input=c("oracle","two_weak_estimated"),truth=c("recursive","dense"),
  KEEP.OUT.ATTRS=FALSE,stringsAsFactors=FALSE)
impact_cells$cell <- seq_len(nrow(impact_cells))
impact_cells <- impact_cells[c("cell","truth","input","estimator")]
impact_dim <- c(p=245L,T=271L,H=8L,r=2L,chains=4L,retained=400L)

impact_data <- function(truth, rep, stage, p=245L, T=271L) {
  stopifnot(truth %in% c("recursive","dense"),stage %in% c("pilot","report"),
            rep>=1,rep<=100,rep==as.integer(rep))
  # Use a disjoint block of the earlier seeded design. Every cell for this
  # stage and replication shares the same shocks, readings, loadings and errors.
  d <- large_data("asymmetric",as.integer(rep)+400L,stage,p,T)
  old <- d$kernel[,,,1L]
  d$kernel[1,1,,1] <- 0
  d$kernel[2,1,,1] <- c(.3,.12)
  d$kernel[,2:3,1,1] <- rbind(c(1,if(truth=="dense") .48 else 0),c(-.25,.90))
  d$kernel[,2:3,2,1] <- rbind(c(.65,if(truth=="dense") .32 else 0),c(-.15,1.15))
  # The positive- and negative-branch matrices switch both background columns.
  # All four mixed matrices must be well oriented in the dense truth.
  for(i in 1:2) for(j in 1:2) {
    background <- cbind(d$kernel[,2,i,1],d$kernel[,3,j,1])
    stopifnot(det(background)>0)
  }
  innovation <- cbind(d$target,d$background)
  pos <- pmax(innovation,0); neg <- pmin(innovation,0)
  pos[,2:3] <- pos[,2:3]-1/sqrt(2*pi)
  neg[,2:3] <- neg[,2:3]+1/sqrt(2*pi)
  change <- pos %*% t(d$kernel[,,1,1]-old[,,1]) + neg %*% t(d$kernel[,,2,1]-old[,,2])
  d$F <- d$F+change
  d$Y[] <- d$Y+tcrossprod(change,d$L)
  d$slopes[,,,1] <- array(d$L %*% matrix(d$kernel[,,,1],2),
                           dim=dim(d$slopes)[1:3])
  d$rep <- as.integer(rep)
  d$truth <- truth
  # Independent full-horizon convolution on every likelihood date.
  dates <- seq.int(d$H+1L,d$T)
  fitted <- matrix(0,length(dates),2)
  for(h in 0:d$H) {
    fitted <- fitted+pos[dates-h,,drop=FALSE] %*% t(d$kernel[,,1,h+1L])+
                     neg[dates-h,,drop=FALSE] %*% t(d$kernel[,,2,h+1L])
  }
  stopifnot(max(abs(fitted-d$F[dates,]))<1e-10)
  d
}

impact_chain_seed <- function(stage,rep,cell) {
  stopifnot(stage %in% c("pilot","report"),cell %in% impact_cells$cell,rep %in% 1:100)
  as.integer(69200000L + ifelse(stage=="pilot",100000L,0L)+rep*100L+cell*4L)
}

impact_model <- function(estimator) {
  if(estimator!="dense") return(estimator)
  keys <- expand.grid(branch=c("positive","negative"),
                      entry=c("factor1:latent1","factor2:latent1","factor2:latent2"),
                      stringsAsFactors=FALSE)
  # Orient the first background shock by a positive activity impact and a
  # negative price impact; orient the second by a positive price impact.
  signs <- setNames(rep(c(1,-1,1),each=2),paste(keys$entry,keys$branch,sep=":"))
  FAIRR::fair_impact("dense",sign=signs)
}

impact_targets <- data.frame(role=c("target_impact","target_lag","cross_impact",
  "price_target_impact","other_cross_impact","own_impact","background_lag"),
  series=c(1L,1L,1L,2L,2L,2L,1L),shock=c(1L,1L,3L,1L,2L,3L,3L),
  horizon=c(0L,3L,0L,0L,0L,0L,3L),stringsAsFactors=FALSE)

impact_score <- function(fit,d,input) {
  irfs <- large_irfs(fit,d,input)
  eval_target <- function(role_index) {
    t <- impact_targets[role_index,]
    j <- t$shock
    draws <- lapply(fit$draws,function(z) {
      nd <- dim(z$a)[4L]
      slopes <- vapply(1:2,function(s) {
        if(t$horizon==0L) {
          # These series are identity anchors; this indexes factor space directly.
          return(as.numeric(z$full_impact[t$series,j,s,]))
        }
        as.numeric(z$a[t$series,j,s,]*
                   exp(-.5*((t$horizon-z$b[t$series,j,s,])/z$c[t$series,j,s,])^2))
      },numeric(nd))
      cbind(positive=slopes[,1],negative=-slopes[,2],contrast=slopes[,1]-slopes[,2])
    })
    tr <- simplify2array(draws)
    rows <- lapply(dimnames(tr)[[2]],function(kind) {
      x <- matrix(tr[,kind,],ncol=length(draws))
      scored <- irfs$selected[irfs$selected$series==colnames(d$Y)[t$series] &
        irfs$selected$shock==c("target","latent1","latent2")[j] &
        irfs$selected$kind==kind & irfs$selected$horizon==t$horizon,,drop=FALSE]
      probs <- if(kind=="contrast") c(.05,.95) else c(.025,.975)
      stopifnot(nrow(scored)==1,max(abs(c(scored$estimate,scored$low,scored$high)-
        c(mean(x),quantile(x,probs))))<1e-8)
      fixed <- all(x==x[1L])
      cbind(role=t$role,scored,constant=fixed,
        rhat=if(fixed) NA_real_ else posterior::rhat(x),
        bulk=if(fixed) NA_real_ else posterior::ess_bulk(x),
        tail=if(fixed) NA_real_ else posterior::ess_tail(x))
    })
    list(scores=do.call(rbind,rows),draws=tr)
  }
  selected <- lapply(seq_len(nrow(impact_targets)),eval_target)
  traces <- lapply(selected,"[[","draws")
  names(traces) <- impact_targets$role
  list(targets=do.call(rbind,lapply(selected,"[[","scores")),
       traces=traces,panel=irfs$panel_irf,paths=large_paths(fit,d,input))
}

impact_quality <- function(z,estimator) {
  # In particular do not count the recursive model's structural h=0 cross zero
  # as evidence of adequate posterior mixing.
  roles <- c("target_impact","target_lag",if(estimator=="dense") "cross_impact")
  test <- z[z$role %in% roles & z$kind=="contrast",,drop=FALSE]
  nrow(test)==length(roles) && all(is.finite(test$rhat) & test$rhat<1.01 &
       is.finite(test$bulk) & test$bulk>=400 & is.finite(test$tail) & test$tail>=400)
}
