library(Rcpp)
library(RcppArmadillo)
library(roptlib)

source("util.R")

set.seed(1234)

p <- 5
n <- 150
B <- matrix(rnorm(n*n), nrow=n)
B <- B + t(B) # force symmetric
D <- diag(p:1, p)

# The Problem class is written in C++. Get a handle to it from R
# Set it up from R
mod <- Module("Brockett_module", PACKAGE = "roptlib")
prob <- new(mod$ArmaProblemBrockett, B, D)

X0 <- orthonorm(matrix(rnorm(n*p), nrow=n, ncol=p))
prob$f(X0)			# Test the obj fn
prob$EucGrad(X0)	# Test the grad fn

solver.parms <- list(
	isconvex = 1,
	DEBUG = 0,
	Tolerance = 1e-4,
	Max_Iteration = 1000)
res <- stiefel.optim(X0, prob, method = "RTRSR1", solver.parms = solver.parms, verbose = TRUE)
print(res)
