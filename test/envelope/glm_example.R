# Date Created: 5/3/16
# Description:
# This is an implementation of an alternative algorithm based on product
# manifolds to algorithms 1 through 3 in:
# D. Cook, X. Zhang "Foundations for Envelope Models and Methods." 2014.
#
# Specifically this code uses the logistic regression example on the bottom 
# of page 23 on the Australia Institute of Sport (AIS) data set:
# http://www.statsci.org/data/oz/ais.html

require(MASS)
require(ldr)
library(Rcpp)
library(RcppArmadillo)
library(Roptlib)
library(mvtnorm)

set.seed(1234)

# start by loading in the data and building a data frame
ais_data = read.table("ais.txt",header=TRUE)

# fit a logistic regression
m1 <- glm(as.factor(Sex) ~ Ht + Wt, data = ais_data, family="binomial")
summary(m1)

# marginal covariance of predictors
Sx <- cov(data.frame(Ht = ais_data$Ht, Wt = ais_data$Wt));


# backout gammahat, alphahat, and etahat
tx <- function(x) {
      
	idx.gamma <- 1:r*u
	idx.alpha <- 1:r + r*u
	idx.eta <- 1:u + r + r*u

	gammahat <- matrix(x[idx.gamma], r, u)
	alphahat <- matrix(x[idx.alpha], r, 1)
	etahat <- matrix(x[idx.eta], u, 1)
	list(gammahat = gammahat, alphahat = alphahat, etahat = etahat)

}
f <- function(x) {
	par <- tx(x)
	Gamma <- par$gammahat
	alpha <- par$alphahat
	eta <- par$alphahat

	# calculate the objective function based on equation 3.7
	C_n <- 0
	for( i in 1:n){
	     C_n = C_n + ( some function of alpha and Gamma %*% eta)
        }

	M_n <- -(n / 2) * (log(det(t(Gamma) %*% Sx %*% Gamma)) + log(det(t(Gamma) %*% solve(Sx) %*% Gamma)) + log(det(Sx)))

	return(C_n + M_n)
}


# Take the problem above (defined in R) and make a Problem object for it.
# The Problem can be passed to the optimizer in C++
mod <- Module("Roptlib_module", PACKAGE = "Roptlib")
prob <- new(mod$RProblem, f)

# initialize randomly (SRM fix this...)
mu0 <- diag(1, p)[,1]
Sigma0 <- diag(1, p)
x0 <- c(mu0, as.numeric(Sigma0))

# Test the obj and grad fn
prob$objFun(x0)

mani.params <- get.manifold.params(IsCheckParams = TRUE)
solver.params <- get.solver.params(isconvex = TRUE, DEBUG = 0, Tolerance = 1e-4,
	Max_Iteration = 1000, IsCheckParams = TRUE, IsCheckGradHess = FALSE)
mani.defn <- get.product.defn(get.grassmann.defn(r,u), get.euclidean.defn(n,m,2), get.euclidean.defn(n2,m2,2))


res <- manifold.optim(prob, mani.defn, method = "LRBFGS", 
	mani.params = mani.params, solver.params = solver.params, x0 = x0)
print(res)
print(tx(res$xopt))
