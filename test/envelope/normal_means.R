# This is a normal means comparison example based on the simulation 
# described on page 30 of:
# Cook et. al. "Envelope Models for Parsimonious and Efficient Multivariate 
# Linear Regression" 2009

require(MASS)
require(ldr)
library(Rcpp)
library(RcppArmadillo)
library(Roptlib)
library(mvtnorm)

set.seed(1234)

n = 20; p = 1; r = 10; u = 1
beta = matrix(rep(sqrt(10),r),nr=r)

# Create a Gamma
A = matrix(rnorm(p^2), nc=p); D = t(A)%*%A
Gamma = eigen(D)$vectors[,1]

# Generate simulated data
Err <- t(mvrnorm(n=n, mu=c(rep(0, p)), Sigma=Delta));
X <- t(Gamma%*%t(fy) + Err); 





# It looks like optimizer can return matrices that are not quite symmetric.
# So let's symmetrize before we evaluate.
tx <- function(x) {
	idx.gamma <- 1:r*u

	gammahat <- matrix(x[idx.gamma], r, u)

	list(gammahat = gammahat)
}

f <- function(x) {

        # get Gammahat 
        par <- tx(x)
	Gammahat <- par$gammahat

	# calculate Gammahat_0
	Gammahat_0 = chol(I-Gammahat %*% t(Gammahat))

	# calculate eq 20.
	logD = log(det(t(Gammahat) %*% Sres %*% Gammahat)) + 
	       log(det(t(Gammahat_0) %*% Sy %*% Gammahat_0))

	return(logD)

}



# Take the problem above (defined in R) and make a Problem object for it.
# The Problem can be passed to the optimizer in C++
mod <- Module("Roptlib_module", PACKAGE = "Roptlib")
prob <- new(mod$RProblem, f)

# initialize randomly
x0 = 

# Test the obj and grad fn
prob$objFun(x0)
#head(prob$gradFun(x0))

mani.params <- get.manifold.params(IsCheckParams = TRUE)
solver.params <- get.solver.params(isconvex = TRUE, DEBUG = 0, Tolerance = 1e-12,
	Max_Iteration = 1000, IsCheckParams = TRUE, IsCheckGradHess = FALSE)
mani.defn <- get.grassmann.defn(r,u)

res <- manifold.optim(prob, mani.defn, method = "LRBFGS", 
	mani.params = mani.params, solver.params = solver.params, 
	x0 = x0)

print(res)
print(tx(res$xopt))
