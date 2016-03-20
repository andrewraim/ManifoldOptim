library(Rcpp)
library(RcppArmadillo)
library(roptlib)

# source("util.R")

set.seed(1234)

p <- 5
n <- 150
B <- matrix(rnorm(n*n), nrow=n)
B <- B + t(B) # force symmetric
D <- diag(p:1, p)

tx <- function(x) { matrix(x, n, p) }

# This is currently necessary to compile from outside of the project.
# Is there a nicer way to do this, without changing the source code too much?
# base.dir should point to the area where the roptlib package is installed. For
# example, my R packages are installed in
# /home/araim/R/x86_64-pc-linux-gnu-library/3.2
base.dir <- .libPaths()[1]
Sys.setenv(PKG_CPPFLAGS =
	paste(
		sprintf("-I%s/roptlib/include", base.dir),
		sprintf("-I%s/roptlib/include/roptlib", base.dir),
		sprintf("-I%s/roptlib/include/roptlib/Manifolds", base.dir),
		sprintf("-I%s/roptlib/include/roptlib/Manifolds/Euclidean", base.dir),
		sprintf("-I%s/roptlib/include/roptlib/Manifolds/Grassmann", base.dir),
		sprintf("-I%s/roptlib/include/roptlib/Manifolds/L2Sphere", base.dir),
		sprintf("-I%s/roptlib/include/roptlib/Manifolds/LowRank", base.dir),
		sprintf("-I%s/roptlib/include/roptlib/Manifolds/Oblique", base.dir),
		sprintf("-I%s/roptlib/include/roptlib/Manifolds/OrthGroup", base.dir),
		sprintf("-I%s/roptlib/include/roptlib/Manifolds/PreShapeCurves", base.dir),
		sprintf("-I%s/roptlib/include/roptlib/Manifolds/SPDManifold", base.dir),
		sprintf("-I%s/roptlib/include/roptlib/Manifolds/SPDTensor", base.dir),
		sprintf("-I%s/roptlib/include/roptlib/Manifolds/Sphere", base.dir),
		sprintf("-I%s/roptlib/include/roptlib/Manifolds/Stiefel", base.dir),
		sprintf("-I%s/roptlib/include/roptlib/Others", base.dir),
		sprintf("-I%s/roptlib/include/roptlib/Problems", base.dir),
		sprintf("-I%s/roptlib/include/roptlib/Problems/ElasticCurvesRO", base.dir),
		sprintf("-I%s/roptlib/include/roptlib/Problems/EucFrechetMean", base.dir),
		sprintf("-I%s/roptlib/include/roptlib/Problems/EucQuadratic", base.dir),
		sprintf("-I%s/roptlib/include/roptlib/Problems/GrassRQ", base.dir),
		sprintf("-I%s/roptlib/include/roptlib/Problems/ObliqueTestSparsePCA", base.dir),
		sprintf("-I%s/roptlib/include/roptlib/Problems/PreShapePathStraighten", base.dir),
		sprintf("-I%s/roptlib/include/roptlib/Problems/SPDMean", base.dir),
		sprintf("-I%s/roptlib/include/roptlib/Problems/SPDTensorDL", base.dir),
		sprintf("-I%s/roptlib/include/roptlib/Problems/StieBrockett", base.dir),
		sprintf("-I%s/roptlib/include/roptlib/Problems/StieSoftICA", base.dir),
		sprintf("-I%s/roptlib/include/roptlib/Problems/StieSumBrockett", base.dir),
		sprintf("-I%s/roptlib/include/roptlib/Problems/WeightedLowrank", base.dir),
		sprintf("-I%s/roptlib/include/roptlib/Solvers", base.dir)
	)
)
Sys.setenv(PKG_LIBS = sprintf("%s/roptlib/libs/roptlib.so", base.dir))

Sys.getenv("PKG_CPPFLAGS")
Sys.getenv("PKG_LIBS")

# The Problem class is written in C++. Get a handle to it and set it up from R
Rcpp::sourceCpp("brockett_problem.cpp")
prob <- new(BrockettProblem, B, D)

X0 <- orthonorm(matrix(rnorm(n*p), nrow=n, ncol=p))
x0 <- as.numeric(X0)
prob$objFun(X0)			# Test the obj fn
head(prob$gradFun(X0))	# Test the grad fn

# ----- Run manifold.optim -----
mani.params <- get.manifold.params(IsCheckParams = TRUE)
solver.params <- get.solver.params(isconvex = TRUE, DEBUG = 0, Tolerance = 1e-4,
	Max_Iteration = 1000, IsCheckParams = TRUE, IsCheckGradHess = FALSE)
mani.defn <- list()
mani.defn[[1]] <- get.stiefel.defn(n, p)

res <- manifold.optim(prob, mani.defn, method = "RTRSR1",
	mani.params = mani.params, solver.params = solver.params, x0 = x0)
print(res)
head(tx(res$xopt))
