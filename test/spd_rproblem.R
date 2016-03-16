library(Rcpp)
library(RcppArmadillo)
library(roptlib)
library(mvtnorm)

set.seed(1234)

n <- 2000
p <- 5
mu.true <- rep(0,p)
Sigma.true <- diag(2,p) + 0.01
y <- rmvnorm(n, mean = mu.true, sigma = Sigma.true)

# It looks like optimizer can return matrices that are not quite symmetric.
# dmvnorm does not accept this, so let's symmetrize before we evaluate.

tx <- function(x) {
	S <- matrix(x, p, p)
	S[lower.tri(S)] <- t(S)[lower.tri(S)]
	return(S)
}
f <- function(x) {
	Sigma <- tx(x)
	-sum(dmvnorm(y, mean = mu.true, sigma = Sigma, log = TRUE))
}

# Take the problem above (defined in R) and make a Problem object for it.
# The Problem can be passed to the optimizer in C++
mod <- Module("roptlib_module", PACKAGE = "roptlib")
prob <- new(mod$RProblem, f)

X0 <- diag(1, p)
x0 <- as.numeric(X0)

# Test the obj and grad fn
prob$objFun(x0)
# head(prob$gradFun(x0))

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
	name = 'SPDManifold',
	n = p,
	p = p,
	m = 1,
	numofmani = 1,
	ParamSet = 1
)

res <- manifold.optim(x0, prob, method = "LRBFGS", mani.defn = mani.defn,
	mani.params = mani.params, solver.params = solver.params)
print(res)
head(tx(res$xopt))

