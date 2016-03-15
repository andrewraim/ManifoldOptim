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

f <- function(x) {
	X <- x[[1]]; dim(X) <- dim(X)[1:2]
	Trace( t(X) %*% B %*% X %*% D )
}
g <- function(x) {
	X <- x[[1]]; dim(X) <- dim(X)[1:2]
	2 * B %*% X %*% D
}

# Take the problem above (defined in R) and make a Problem for it
# The Problem can be passed to the optimizer in C++
mod <- Module("roptlib_module", PACKAGE = "roptlib")
prob <- new(mod$RProblem, f, g)

X0 <- orthonorm(matrix(rnorm(n*p), nrow=n, ncol=p))
prob$objRFun(list(X0))			# Test the obj fn
head(prob$gradRFun(list(X0)))		# Test the grad fn

solver.parms <- list(
	isconvex = 1,
	DEBUG = 0,
	Tolerance = 1e-4,
	Max_Iteration = 1000)
res <- stiefel.optim(X0, prob, method = "RTRSR1", solver.parms = solver.parms, verbose = TRUE)
print(res)
