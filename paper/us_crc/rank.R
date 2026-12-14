# Split each chain into two halves. Use base R ranks and sums of squares
# for the bulk and folded normal-score statistics (Vehtari et al., 2021).
rank_split <- function(x) {
  stopifnot(nrow(x)%%2L == 0L, ncol(x)==4L)
  n <- nrow(x)%/%2L
  part <- function(y) {
    a <- (rank(c(y)) - 3/8)/(length(y) + 1/4)
    z <- matrix(qnorm(a), nrow=n)
    mu <- colMeans(z)
    w <- sum(sweep(z,2L,mu)^2)/(ncol(z)*(n-1))
    sqrt(1 - 1/n + var(mu)/w)
  }
  max(part(x),part(abs(x-median(x))))
}
