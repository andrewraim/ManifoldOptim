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
#' \item{normgf}{TBD}
#' \item{normgfgf0}{TBD}
#' \item{iter}{Number of iterations taken by the solver}
#' \item{num.obj.eval}{TBD}
#' \item{num.grad.eval}{TBD}
#' \item{nR}{TBD}
#' \item{nV}{TBD}
#' \item{nVp}{TBD}
#' \item{nH}{TBD}
#' \item{elapsed}{Elapsed time for the solver (in seconds)}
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

	if (class(mani.defn) == "Roptlib::manifold.defn") {
		mani.defn.list <- get.product.defn(mani.defn)
	} else if (class(mani.defn) == "Roptlib::product.manifold.defn") {
		mani.defn.list <- mani.defn
	} else {
		stop("mani.defn is not a valid manifold definition")
	}

	res <- .Call('manifold_optim', PACKAGE = 'Roptlib', x0, H0, prob,
		mani.defn.list, mani.params, solver.params, method, has.hhr)
	class(res) <- "Roptim"
	return(res)
}

