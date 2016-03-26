get.solver.params <- function(isconvex = FALSE, DEBUG = 0, Tolerance = 1e-4,
	Max_Iteration = 1000, IsCheckParams = FALSE, IsCheckGradHess = FALSE) {
	structure(
		list(isconvex = as.integer(isconvex),
			 DEBUG = as.integer(DEBUG),
			 Tolerance = as.numeric(Tolerance),
			 Max_Iteration = as.integer(Max_Iteration),
			 IsCheckParams = as.integer(IsCheckParams),
			 IsCheckGradHess = as.integer(IsCheckGradHess)),
		class = c("Roptlib::solver.params")
	)
}

get.manifold.params <- function(IsCheckParams = FALSE) {
	structure(
		list(IsCheckParams = as.integer(IsCheckParams)),
		class = c("Roptlib::manifold.params")
	)
}

