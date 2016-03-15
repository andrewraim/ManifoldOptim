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

f <- function(X) { Trace( t(X) %*% B %*% X %*% D ) }
g <- function(X) { 2* B %*% X %*% D }

# Take the problem above (defined in R) and make a Problem for it
# The Problem can be passed to the optimizer in C++
mod <- Module("roptlib_module", PACKAGE = "roptlib")
prob <- new(mod$RProblem, f, g)

X0 <- orthonorm(matrix(rnorm(n*p), nrow=n, ncol=p))
prob$objRFun(X0)			# Test the obj fn
head(prob$gradRFun(X0))		# Test the grad fn

mani.params <- list(
	IsCheckParams = 1
)
solver.params <- list(
	isconvex = 1,
	DEBUG = 3,
	Tolerance = 1e-4,
	Max_Iteration = 1000,
	IsCheckParams = 1
)

mani.defn <- list()
mani.defn[[1]] <- list(
	name = 'Stiefel',
	m = 1,
	n = n,
	p = p,
	numofmani = 1,
	ParamSet = 1
)

# TBD: Some of the params above should be given defaults

res <- manifold.optim(X0 = NULL, prob, method = "RTRSR1", mani.defn = mani.defn,
	mani.params = mani.params, solver.params = solver.params)
print(res)
