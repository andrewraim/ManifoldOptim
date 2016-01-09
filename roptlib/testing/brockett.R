# Date Created: 12/30/15
# Description:
# This is a simple test of optimization over a Stiefel manifold using
# the Brockett cost function

set.seed(123)

# supporting libraries & code for R implmentation
library("MASS")
source("SOptim.R")
source("util.R")
source("Util_SGOptim.R")

# supporting libraries & code for C++ implementation
library("RcppArmadillo")
library("roptlib")
Rcpp::sourceCpp("brockett_test.cpp")

#---- Generate data ----
p <- 5; n <- 150;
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

# --- optimize with C++ code ---
setVariables(B, D)

# Start the clock!
ptm <- proc.time()
rst <- sopt(initX, getObjFun(), getGradFun())
# Stop the clock
proc.time() - ptm

#rst

# --- optimize with R code ---

# Start the clock!
ptm <- proc.time()
ans <- SOptim(initX, objfun, grad=grad, verbose=TRUE) 
# Stop the clock
proc.time() - ptm

#ans$B

# lastly compare objective function values on the two calculated values
objfun(ans$B)
objfun(rst)