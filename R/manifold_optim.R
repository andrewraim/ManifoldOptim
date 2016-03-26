#' Illustration of crayon colors
#'
#' Creates a plot of the crayon colors in \code{\link{brocolors}}
#'
#' @param method2order method to order colors (\code{"hsv"} or \code{"cluster"})
#' @param cex character expansion for the text
#' @param mar margin paramaters; vector of length 4 (see \code{\link[graphics]{par}})
#'
#' @return None
#'
#' @author Karl W Broman, \email{kbroman@@biostat.wisc.edu}
#' @references \url{http://en.wikipedia.org/wiki/List_of_Crayola_crayon_colors}
#' @seealso \code{\link{brocolors}}
#' @keywords hplot
#'
#' @examples
#' plot_crayons()
#'
#' @export
#' @importFrom grDevices rgb2hsv
#' @importFrom graphics par plot rect text
#'
manifold.optim <- function(prob, mani.defn, method = "LRBFGS", 
	mani.params = get.manifold.params(), solver.params = get.solver.params(),
	x0 = NULL, H0 = NULL, has.hhr = FALSE)
{
	if (class(mani.params) != "roptlib::manifold.params") {
		stop("mani.params argument should be of class roptlib::manifold.params")
	}
	
	if (class(solver.params) != "roptlib::solver.params") {
		stop("solver.arams argument should be of class roptlib::solver.params")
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
		if (class(mani.defn[[i]]) != "roptlib::manifold.defn") {
			stop("Each entry of mani.defn argument should be of class roptlib::manifold.defn")
		}
	}

	res <- .Call('manifold_optim', PACKAGE = 'roptlib', x0, H0, prob,
		mani.defn, mani.params, solver.params, method, has.hhr)
	class(res) <- "Roptim"
	return(res)
}

