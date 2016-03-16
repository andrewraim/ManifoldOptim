# AMR: I'm not sure if I understand this problem correctly...

library(Rcpp)
library(RcppArmadillo)
library(roptlib)

source("util.R")
set.seed(1234)

p <- 25
d <- 2
a <- matrix(rnorm(p^2), ncol = p)
A <- t(a) %*% a

tx <- function(x) {
	matrix(x, p, d)
}
f <- function(x) {
	X <- tx(x)
	Y <- X[,1:d]
	0.5 * sum(diag(t(Y) %*% A %*% Y))
}
g <- function(x) {
	X <- tx(x)
	t(X) %*% A %*% X
}

# Create an RProblem for the above
mod <- Module("roptlib_module", PACKAGE = "roptlib")
prob <- new(mod$RProblem, f, g)

# Random starting matrix
m <- matrix(rnorm(p^2), ncol=p)
M <- t(m) %*% m
W <- list(Qt=eigen(M)$vectors, dim=c(d,p), A=A)
decomp <- svd(W$Qt, nu=2, nv=2)
X0 <- decomp$u
x0 <- as.numeric(X0)

# Test the obj and grad fn
prob$objFun(x0)
head(prob$gradFun(x0))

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
	name = 'Grassmann',
	n = p,
	p = 2,
	m = 1,
	numofmani = 1,
	ParamSet = 1
)

# TBD: R crashes if dimensions don't match up

res <- manifold.optim(x0, prob, method = "LRBFGS", mani.defn = mani.defn,
	mani.params = mani.params, solver.params = solver.params)
print(res)
head(tx(res$xopt))

