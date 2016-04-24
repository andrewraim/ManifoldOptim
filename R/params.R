#' Get parameters to initialize solver
#'
#' @param isconvex Indicator for whether the function is convex
#' @param DEBUG 0,1,2, or 3; 0 = no messages printed, 3 = most verbose
#' @param Tolerance TBD
#' @param Max_Iteration Maximum iterations to be used by the solver
#' @param IsCheckParams Should solver check inputs and print summary message
#'        before solving.
#' @param IsCheckGradHess TBD
#'
#' @return List containing input arguments for solver
#'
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

#' Get parameters to initialize manifold
#'
#' @param IsCheckParams TBD
#'
#' @return List containing input arguments for manifold
#'
get.manifold.params <- function(IsCheckParams = FALSE) {
	structure(
		list(IsCheckParams = as.integer(IsCheckParams)),
		class = c("Roptlib::manifold.params")
	)
}

