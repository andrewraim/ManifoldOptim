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

tx <- function(x) { matrix(x, n, p) }

# The Problem class is written in C++. Get a handle to it from R
# Set it up from R
mod <- Module("Brockett_module", PACKAGE = "roptlib")
prob <- new(mod$BrockettProblem, B, D)

X0 <- orthonorm(matrix(rnorm(n*p), nrow=n, ncol=p))
x0 <- as.numeric(X0)
prob$objFun(X0)			# Test the obj fn
head(prob$gradFun(X0))	# Test the grad fn

solver.parms <- list(
	isconvex = 1,
	DEBUG = 0,
	Tolerance = 1e-4,
	Max_Iteration = 1000)
res <- stiefel.optim(X0, prob, method = "RTRSR1", solver.parms = solver.parms, verbose = TRUE)
print(res)
head(tx(res$xopt))

# ----- Try it through manifold.optim -----
mani.params <- list(
    IsCheckParams = 1
)
solver.params <- list(
    isconvex = 1,
    DEBUG = 0,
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

res2 <- manifold.optim(X0 = x0, prob, method = "RTRSR1", mani.defn = mani.defn,
	mani.params = mani.params, solver.params = solver.params)
print(res2)
head(tx(res2$xopt))
