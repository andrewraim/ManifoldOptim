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

# Variables within the optimizer are treated as a single vector.
# tx is a helper function that transforms the optimization variable
# into something we can directly use.
tx <- function(x) {
    matrix(x, n, p)
}
f <- function(x) {
	X <- tx(x)
	Trace( t(X) %*% B %*% X %*% D )
}
g <- function(x) {
	X <- tx(x)
	2 * B %*% X %*% D
}

# Take the problem above (defined in R) and make a Problem object for it.
# The Problem can be passed to the optimizer in C++
mod <- Module("roptlib_module", PACKAGE = "roptlib")
prob <- new(mod$RProblem, f, g)

# This uses default numerical gradient. It's extremly slow for this problem
# prob <- new(mod$RProblem, f)
#g.numeric <- function(x) { 
#	gg <- numDeriv::grad(func = f, x)
#	matrix(gg, n, p)
#}
#prob <- new(mod$RProblem, f, g = g.numeric)

X0 <- orthonorm(matrix(rnorm(n*p), nrow=n, ncol=p))
x0 <- as.numeric(X0)
prob$objFun(x0)			# Test the obj fn
head(prob$gradFun(x0))	# Test the grad fn

mani.params <- list(
	IsCheckParams = 1
)
solver.params <- list(
	isconvex = 1,
	DEBUG = 0,
	Tolerance = 1e-4,
	Max_Iteration = 1000,
	IsCheckParams = 1,
	IsCheckGradHess = 0
)

mani.defn <- list()
mani.defn[[1]] <- list(
	name = 'Stiefel',
	n = n,
	p = p,
	m = 1,
	numofmani = 1,
	ParamSet = 1
)

res <- manifold.optim(x0, prob, method = "RTRSR1", mani.defn = mani.defn,
	mani.params = mani.params, solver.params = solver.params)
print(res)
head(tx(res$xopt))

