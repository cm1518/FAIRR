# The original two-factor experiment defines the Gaussian factor kernels. This
# experiment truncates them at H=8 and varies only the target's negative branch.
source("validation/factor_fair/mc_design.R")

large_methods <- c("oracle", "two_weak_estimated")
large_truths <- c("symmetric", "asymmetric")
large_stage <- c("pilot", "report")
large_p <- 245L
large_T <- 271L
large_H <- 8L

large_loadings <- function(p) {
  # Eight blocks include positively and negatively correlated indicators. Every
  # seventh series after the anchors has a smaller common component.
  centers <- rbind(c(.90,.10),c(.15,.85),c(.65,.60),c(-.75,.40),
                   c(.45,-.75),c(-.25,-.80),c(.85,-.40),c(-.65,-.55))
  j <- seq_len(p)
  group <- pmax(1L,1L+floor((j-3L)*nrow(centers)/(p-2L)))
  L <- centers[group,,drop=FALSE] + cbind(.15*sin(j),.17*cos(1.3*j))
  L[j%%7L==0L,] <- .28*L[j%%7L==0L,,drop=FALSE]
  L[1:3,] <- rbind(c(1,0),c(0,1),c(.90,.45))
  dimnames(L) <- list(sprintf("series%03d",j),c("factor1","factor2"))
  L
}

large_data <- function(truth, rep, stage="report", p=large_p, T=large_T) {
  stopifnot(truth %in% large_truths,stage %in% large_stage,p>=4L,T>large_H+4L,
            p==trunc(p),T==trunc(T),rep>=1L,rep<=999L,rep==trunc(rep))
  H <- large_H
  h <- seq_len(H+1L)
  kernel <- factor_mc_truth("symmetric")$paths[,,,h,drop=FALSE]
  if(truth=="asymmetric") kernel[,1,2,] <- factor_mc_truth("asymmetric")$paths[,1,2,h]
  L <- large_loadings(p)
  alpha <- .15*sin(seq_len(p)/11)
  noise_sd <- .55 + .90*(seq_len(p)%%17L)/16
  noise_sd[1:3] <- c(.55,.55,.65)
  seed <- 51200000L + 100000L*(stage=="pilot") + as.integer(rep)
  set.seed(seed)
  u <- matrix(rnorm((T+H)*3L),T+H,3L)
  readings_error <- matrix(rnorm(T*2L),T,2L)
  e <- sweep(matrix(rnorm(T*p),T,p),2L,noise_sd,"*")
  pos <- pmax(u,0)
  neg <- pmin(u,0)
  pos[,2:3] <- pos[,2:3]-1/sqrt(2*pi)
  neg[,2:3] <- neg[,2:3]+1/sqrt(2*pi)
  F <- matrix(0,T,2L)
  for(lag in 0:H) {
    t <- H + seq_len(T) - lag
    F <- F + pos[t,,drop=FALSE] %*% t(kernel[,,1L,lag+1L]) +
             neg[t,,drop=FALSE] %*% t(kernel[,,2L,lag+1L])
  }
  dates <- sprintf("%dQ%d",1959L+(seq_len(T)-1L)%/%4L,1L+(seq_len(T)-1L)%%4L)
  u <- u[H+seq_len(T),,drop=FALSE]
  Y <- sweep(tcrossprod(F,L)+e,2L,alpha,"+")
  dimnames(Y) <- list(dates,rownames(L))
  m <- .5*u[,1L] + sqrt(.75)*readings_error
  dimnames(m) <- list(dates,c("m1","m2"))
  slopes <- array(L %*% matrix(kernel,nrow=2L),c(p,3L,2L,H+1L),
      dimnames=list(rownames(L),c("target","latent1","latent2"),c("positive","negative"),0:H))
  list(Y=Y,target=u[,1L],background=u[,2:3,drop=FALSE],F=F,m=m,L=L,
       alpha=alpha,noise_sd=noise_sd,kernel=kernel,slopes=slopes,
       data_seed=seed,p=p,T=T,H=H,truth=truth,rep=rep,stage=stage)
}

large_fit_seed <- function(x,method) {
  # Disjoint seed blocks reserve four consecutive chain seeds in every cell.
  as.integer(55200000L + 1000000L*(x$stage=="pilot") +
    100000L*match(x$truth,large_truths) + 10000L*match(method,large_methods) + 8L*x$rep)
}

large_targets <- function(d) {
  data.frame(role=c("primary","second_anchor","mixed_indicator","latent1_impact","latent2_impact"),
             series=colnames(d$Y)[c(1L,2L,3L,1L,2L)],shock=c("target","target","target","latent1","latent2"),
             horizon=c(3L,3L,3L,0L,0L),stringsAsFactors=FALSE)
}
