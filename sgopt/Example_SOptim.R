

# This file runs an example of Stiefel optimization
# The example is ill-suited to check the accuracy of the estimate.

# --- Example 1: d=1 ------------------#

rm(list=ls(all=TRUE))

ct <- Sys.time()
set.seed(123)
library("MASS")
library("ldr")

source("SOptim.R")
source("util.R")
source("Util_SGOptim.R")

#---- Generate data ----
p <- 20; n <- 200; d=1
Beta <- randir(p, d=d)
X <- mvrnorm(n=n, mu=rep(0, p), Sigma=0.4*diag(p))
xbeta <- X %*% Beta
y <- rnorm(n, xbeta, sd = 0.4)
#plot(y, xbeta)

#--- Initial value for B given by PFC
fy <- bf(y, case="poly", degree=d+1) 
Xc <- scale(X, TRUE, FALSE)
P_F <- fy %*% solve(t(fy) %*% fy) %*% t(fy)
Sigmahat.fit <- t(Xc) %*% P_F %*% (Xc)
Q.init <- eigen(Sigmahat.fit)$vectors

B <- matrix(Q.init[,1:d], ncol=d)
W <- kern.weights(X, B=B, h=NULL)

#----Fixed values or the function
a <- rnorm(n, sd=0.1)
b <- mvrnorm(n, mu=rep(0, d), Sigma=diag(d))

# --- objective function -------

objfun <- function(B0)
{
  ff <- 0
  
  for (j in 1:n) {
    X.j <- matrix(X[j,], n, p, byrow = TRUE)
    theta.j <- a[j] + (X - X.j) %*% B0 %*% b[j,]
    ff <- ff + sum(W[,j] * (y*theta.j - theta.j^2/2))
  }
  return(-ff)
}

#Y0=B; grad = NULL; maxIter=100; Htol = 1e-4; verbose=TRUE
ans <- SOptim(B, objfun, grad=NULL, verbose=TRUE) 

ans$B



# --- Example 2: d=2 ------------------#


rm(list=ls(all=TRUE))

ct <- Sys.time()
set.seed(123)
library("MASS"); 
library("ldr")

source("SOptim.R")
source("util.R")
source("Util_SGOptim.R")

#---- Generate data ----
p <- 10; n <- 200; d=2
Beta <- randir(p, d=d)
X <- mvrnorm(n=n, mu=rep(0, p), Sigma=diag(p))
xbeta <- X %*% Beta
y <- rnorm(n, 2*xbeta[,1] + xbeta[,2]**2, sd = 0.4)


#--- Initial value for B given by PFC
fy <- bf(y, case="poly", degree=d+1) 
Xc <- scale(X, TRUE, FALSE)
P_F <- fy %*% solve(t(fy) %*% fy) %*% t(fy)
Sigmahat.fit <- t(Xc) %*% P_F %*% (Xc)
Q.init <- eigen(Sigmahat.fit)$vectors

B <- matrix(Q.init[,1:d], ncol=d)
W <- kern.weights(X, B=B, h=NULL)

#----Fixed values or the function
a <- rnorm(n, sd=0.1)
b <- mvrnorm(n, mu=rep(0, d), Sigma=diag(d))

# --- objective function -------

objfun <- function(B0)
{
  ff <- 0
  
  for (j in 1:n) {
    X.j <- matrix(X[j,], n, p, byrow = TRUE)
    theta.j <- a[j] + (X - X.j) %*% B0 %*% b[j,]
    ff <- ff + sum(W[,j] * (y*theta.j - theta.j^2/2))
  }
  return(-ff)
}

grad <- function(B0)
{
  gg  <- matrix(0, p, d)
  
  for (j in 1:n) {
    X.j <- matrix(X[j,], n, p, byrow = TRUE)
    theta.j <- a[j] + (X - X.j) %*% B0 %*% b[j,]
    C.j <- W[,j] * (y - theta.j)
    
    for (r in 1:p) {
      for (s in 1:d) {
        gg[r,s] <- gg[r,s] + sum(C.j * b[j,s] * (X[,r] - X.j[,r]))
      }
    }
  }
  
  return(-gg)
}

#Y0=B; grad = grad; maxIter=100; Htol = 1e-4; verbose=TRUE
ans <- SOptim(B, objfun, grad=grad, verbose=TRUE) 

ans$B
