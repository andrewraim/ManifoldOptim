print.Roptim <- function(x)
{
	cat("-----", "Roptim result", "-----\n")
	cat("xopt: <length ", length(x$xopt), ">\n", sep = "")
	cat("fval:", x$fval, "\n")
	cat("normgf:", x$normgf, "\n")
	cat("normgfgf0:", x$normgfgf0, "\n")
	cat("iter:", x$iter, "\n")
	cat("num.obj.eval:", x$num.obj.eval, "\n")
	cat("num.grad.eval:", x$num.grad.eval, "\n")
	cat("nR:", x$nR, "\n")
	cat("nV:", x$nV, "\n")
	cat("nVp:", x$nVp, "\n")
	cat("nH:", x$nH, "\n")
	cat("elapsed:", x$elapsed, "\n")
	# head(x$funSeries)
	# head(x$gradSeries)
	# head(x$timeSeries)
}

default.grad <- function(x) {
	stop("By default, numerical differentiation method was set. This cannot be called from R")
}

get.solver.params <- function(isconvex = FALSE, DEBUG = 0, Tolerance = 1e-4,
	Max_Iteration = 1000, IsCheckParams = FALSE, IsCheckGradHess = FALSE) {
	structure(
		list(isconvex = as.integer(isconvex),
			 DEBUG = as.integer(DEBUG),
			 Tolerance = as.numeric(Tolerance),
			 Max_Iteration = as.integer(Max_Iteration),
			 IsCheckParams = as.integer(IsCheckParams),
			 IsCheckGradHess = as.integer(IsCheckGradHess)),
		class = c("roptlib::solver.params")
	)
}

get.manifold.params <- function(IsCheckParams = FALSE) {
	structure(
		list(IsCheckParams = as.integer(IsCheckParams)),
		class = c("roptlib::manifold.params")
	)
}

get.stiefel.defn <- function(n, p, m = 1, numofmani = 1, ParamSet = 1) {
	structure(
		list(name = "Stiefel",
			 n = n,
			 p = p,
			 m = 1,
			 numofmani = numofmani,
			 ParamSet = ParamSet),
		class = c("roptlib::manifold.defn")
	)
}

get.grassmann.defn <- function(n, p, numofmani = 1, ParamSet = 1) {
	structure(
		list(name = "Grassmann",
			 n = n,
			 p = p,
			 m = 1,
			 numofmani = numofmani,
			 ParamSet = ParamSet),
		class = c("roptlib::manifold.defn")
	)
}

get.spd.defn <- function(n, numofmani = 1, ParamSet = 1) {
	structure(
		list(name = "SPDManifold",
			 n = n,
			 p = n,
			 m = 1,
			 numofmani = numofmani,
			 ParamSet = ParamSet),
		class = c("roptlib::manifold.defn")
	)
}

get.sphere.defn <- function(n, numofmani = 1, ParamSet = 1) {
	structure(
		list(name = "Sphere",
			 n = n,
			 p = n,
			 m = 1,
			 numofmani = numofmani,
			 ParamSet = ParamSet),
		class = c("roptlib::manifold.defn")
	)
}

get.oblique.defn <- function(n, m, numofmani = 1, ParamSet = 1) {
	structure(
		list(name = "Oblique",
			 n = n,
			 p = 1,
			 m = m,
			 numofmani = numofmani,
			 ParamSet = ParamSet),
		class = c("roptlib::manifold.defn")
	)
}

get.euclidean.defn <- function(n, m, numofmani = 1, ParamSet = 1) {
	structure(
		list(name = "Euclidean",
			 n = n,
			 p = 1,
			 m = m,
			 numofmani = numofmani,
			 ParamSet = ParamSet),
		class = c("roptlib::manifold.defn")
	)
}

get.lowrank.defn <- function(n, m, p, numofmani = 1, ParamSet = 1) {
	structure(
		list(name = "LowRank",
			 n = n,
			 p = p,
			 m = m,
			 numofmani = numofmani,
			 ParamSet = ParamSet),
		class = c("roptlib::manifold.defn")
	)
}

get.orthgroup.defn <- function(n, numofmani = 1, ParamSet = 1) {
	structure(
		list(name = "OrthGroup",
			 n = n,
			 p = 1,
			 m = 1,
			 numofmani = numofmani,
			 ParamSet = ParamSet),
		class = c("roptlib::manifold.defn")
	)
}

get.l2sphere.defn <- function(n, numofmani = 1, ParamSet = 1) {
	structure(
		list(name = "L2Sphere",
			 n = n,
			 p = 1,
			 m = 1,
			 numofmani = numofmani,
			 ParamSet = ParamSet),
		class = c("roptlib::manifold.defn")
	)
}
