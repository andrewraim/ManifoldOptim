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
Rcpp::sourceCpp("grassman_test.cpp")

# --- objective function -------

objfun <- function(W){value <- f(W); gradient <- Grad(W);
return(list(value=value, gradient=gradient))}

f <- function(W){d <- W$dim[1]; Y<-matrix(W$Qt[,1:d], ncol=d);
return(0.5*sum(diag(t(Y)%*%W$A%*%Y)))}

Grad <- function(W){
  Qt <- W$Qt; d <- W$dim[1]; p <- nrow(Qt); grad <- matrix (0, p, p);
  Y <- matrix(Qt[,1:d], ncol=d); Y0 <- matrix(Qt[,(d+1):p], ncol=(p-d));
  return(t(Y) %*% W$A %*% Y0)}

#---- Generate data ----
p=25; d=2; 
a <- matrix(rnorm(p**2), ncol=p); 
A <- t(a)%*%a; # force symmetric
W <- list(Qt=eigen(A)$vectors[,1:p], dim=c(d,p), A=A);

# --- optimize with C++ code ---
rst <- gopt(A, getObjFun(), getGradFun())

# --- optimize with R code ---
ans <- GOptim(objfun, W, eps_conv=1e-5, verbose=TRUE);
ans$converged


plot(ans$fvalues)
