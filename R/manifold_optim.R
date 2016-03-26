#' Manifold optimization
#'
#' Optimizes a function on a manifold
#'
#' @param prob Problem definition
#' @param mani.defn Manifold definition
#' @param method Name of optimization method
#' @param mani.params Arguments to configure the manifold
#' @param solver.params Arguments to configure the solver
#' @param x0 Starting point for optimization
#' @param H0 Initial value of Hessian
#' @param has.hhr TBD
#'
#' @return
#' \item{xopt}{Point returned by the solver}
#' \item{fval}{Value of the function evaluated at \code{xopt}}
#' \item{normgf}{0.01388839}
#' \item{normgfgf0}{5.768093e-05}
#' \item{iter}{Number of iterations taken by the solver}
#' \item{num.obj.eval}{349}
#' \item{num.grad.eval}{349}
#' \item{nR}{349}
#' \item{nV}{349}
#' \item{nVp}{0}
#' \item{nH}{1939}
#' \item{elapsed}{Elapsed time of the solve (in seconds)}
#'
# @author Karl W Broman, \email{kbroman@@biostat.wisc.edu}
# @references \url{http://en.wikipedia.org/wiki/List_of_Crayola_crayon_colors}
# @seealso \code{\link{brocolors}}
# @keywords hplot
#'
#' @examples
#' @example test/brockett/rproblem/driver-minimal.R
#'
# @export
# @importFrom grDevices rgb2hsv
# @importFrom graphics par plot rect text
#'
manifold.optim <- function(prob, mani.defn, method = "LRBFGS", 
	mani.params = get.manifold.params(), solver.params = get.solver.params(),
	x0 = NULL, H0 = NULL, has.hhr = FALSE)
{
	if (class(mani.params) != "Roptlib::manifold.params") {
		stop("mani.params argument should be of class Roptlib::manifold.params")
	}
	
	if (class(solver.params) != "Roptlib::solver.params") {
		stop("solver.arams argument should be of class Roptlib::solver.params")
	}

	if (is.null(x0)) {
		x0 <- matrix(0, 0, 0)
	}

	if (is.null(H0)) {
		H0 <- matrix(0, 0, 0)
	}

	if (is.null(solver.params$IsCheckParams)) { solver.params$IsCheckParams = 0 }
	if (is.null(solver.params$IsCheckGradHess)) { solver.params$IsCheckGradHess = 0 }
	if (is.null(mani.params$IsCheckParams)) { mani.params$IsCheckParams = 0 }
	if (length(mani.defn) == 0) { stop("mani.defn must specify at least one manifold") }

	for (i in 1:length(mani.defn)) {
		if (class(mani.defn[[i]]) != "Roptlib::manifold.defn") {
			stop("Each entry of mani.defn argument should be of class Roptlib::manifold.defn")
		}
	}

	res <- .Call('manifold_optim', PACKAGE = 'Roptlib', x0, H0, prob,
		mani.defn, mani.params, solver.params, method, has.hhr)
	class(res) <- "Roptim"
	return(res)
}

