# Date Created: 10/13/15
# Description:
# This is a simple test of optimization over a Stiefel manifold using
# the Brockett cost function

set.seed(123)
library("MASS")

source("SOptim.R")
source("util.R")
source("Util_SGOptim.R")

#---- Generate data ----
p <- 2; n <- 5;
B <- matrix(rnorm(n*n), nrow=n)
B <- B + t(B); # force symmetric
D <- {m <- matrix(0,p,p); diag(m) <- p:1; m}

# --- objective function -------

objfun <- function(X)
{
  return(Trace(t(X)%*%B%*%X%*%D))
}

grad <- function(X)
{
  return(2*B%*%X%*%D)
}

# --- random initialization ---
initX <- orthonorm(matrix(rnorm(n*p), nrow=n, ncol=p))

# --- optimize ---
ans <- SOptim(initX, objfun, grad=grad, verbose=TRUE) 

ans$B