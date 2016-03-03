# Date Created: 2/23/16
# Description:
# This is a simple test of optimization of the Rayleigh quotient
# over a Grassman manifold


set.seed(12);

# supporting libraries & code for R implmentation
library("Matrix")
source("GOptim.R")
source("util.R")
source("Util_SGOptim.R")

# supporting libraries & code for C++ implementation
library("RcppArmadillo")
library("roptlib")
Rcpp::sourceCpp("rayleigh_test.cpp")

#---- Generate data ----
n=5; p=3; 
a <- matrix(rnorm(n**2), ncol=n); 
B <- t(a)%*%a; # force symmetric
W <- list(Qt=eigen(B)$vectors[,1:n], dim=c(p,n), B=B);

# --- random initialization ---
initX <- orthonorm(matrix(rnorm(n*p), nrow=n, ncol=p))

# --- objective function -------

objfun <- function(W){value <- f(W); gradient <- Grad(W);
return(list(value=value, gradient=gradient))}

f <- function(W){return(sum(t(W$Qt) %*% t(B) %*% W$Qt))}

Grad <- function(W){return(2 * B %*% W$Qt)}


# --- optimize with C++ code ---
setVariables(B)
rst <- gopt(W$Qt, getObjFun(), getGradFun())

# --- optimize with R code ---
ans <- GOptim(objfun, W, eps_conv=1e-5, verbose=TRUE);
ans$converged


plot(ans$fvalues)

WW <- list(Qt=rst, dim=c(p,n), B=B);
f(WW)


