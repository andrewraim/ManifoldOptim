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

# Take the problem above (defined in R) and make a Problem for it
# The Problem can be passed to the optimizer in C++
mod <- Module("roptlib_module", PACKAGE = "roptlib")
prob <- new(mod$RProblem, f, g)

X0 <- orthonorm(matrix(rnorm(n*p), nrow=n, ncol=p))
x0 <- as.numeric(X0)
prob$objFun(x0)			# Test the obj fn
head(prob$gradFun(x0))	# Test the grad fn

solver.parms <- list(
	isconvex = 1,
	DEBUG = 0,
	Tolerance = 1e-4,
	Max_Iteration = 1000)
res <- stiefel.optim(X0, prob, method = "RTRSR1", solver.parms = solver.parms, verbose = TRUE)
print(res)
head(tx(res$xopt))
