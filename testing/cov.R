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
Rcpp::sourceCpp("cov_test.cpp")

p=25; d=2;
a <- matrix(rnorm(p**2), ncol=p); A <- t(a)%*%a;

# ----- objective functions -----

objfun <- function(W){value <- f(W); gradient <- Grad(W);
return(list(value=value, gradient=gradient))}

f <- function(W){d <- W$dim[1]; Y<-matrix(W$Qt[,1:d], ncol=d);
return(0.5*sum(diag(t(Y)%*%W$A%*%Y)))}

Grad <- function(W){
  Qt <- W$Qt; d <- W$dim[1]; p <- nrow(Qt); grad <- matrix (0, p, p);
  Y <- matrix(Qt[,1:d], ncol=d); Y0 <- matrix(Qt[,(d+1):p], ncol=(p-d));
  return(t(Y) %*% W$A %*% Y0)}


# Random starting matrix
m<-matrix(rnorm(p**2), ncol=p); m<-t(m)%*%m;
W <- list(Qt=eigen(m)$vectors, dim=c(d,p), A=A);


# --- optimize with C++ code ---
setVariables(A, d, p)
rst <- spdopt(orthonorm(W$Qt), getObjFun(), getGradFun())

# --- optimize with R code ---
ans <- GOptim(objfun, W, eps_conv=1e-3, verbose=TRUE);
ans$converged


plot(ans$fvalues)

WW <- list(Qt=rst, dim=c(d,p), A=A);
f(WW)


