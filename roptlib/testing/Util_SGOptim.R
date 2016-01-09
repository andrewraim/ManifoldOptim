
#-------------------------------------------------------#
# These functions are use to run the examples of SOptim.#
# They are not needed for SOptim itself.                #
#-------------------------------------------------------#
kern.h <- function(x, h)
{
  kern.one <- function(x, h = NULL, d)
  {
    if (is.null(h)) h <- n^(-1/(d+4))
    u <- x/h  
    exp(-sum(u^2)/2)
  }
  n <- nrow(x)
  d <- ncol(x)
  
  if (is.null(h))	h <- n^(-1/(d+4))
  
  H <- matrix(h, n, d, byrow = TRUE)
  K <- apply(x / H, 1, kern.one, d=d)
  K / apply(H, 1, prod)
}

kern.weights.0 <- function(X, x0, B, h = NULL)
{
  n <- nrow(X)
  p <- ncol(X)
  d <- ncol(B)
  
  X0 <- matrix(x0, n, p, byrow = TRUE)
  Z <- t(B) %*% (t(X) - t(X0))
  w.raw <- kern.h(t(Z), h)
  w.raw / sum(w.raw)
}

kern.weights <- function(X, B, h = NULL)
{
  n <- nrow(X)
  p <- ncol(X)
  d <- ncol(B)
  
  W <- matrix(NA, n, n)
  for (j in 1:n) {
    W[,j] <- kern.weights.0(X, X[j,], B, h)
  }
  
  return(W)
}

randir <- function(p, d)
{
  A <- matrix(rnorm(p^2), p,p)
  A2 <- A%*%t(A)
  matrix(eigen(A2)$vectors[1:d,], ncol=d) 
}
