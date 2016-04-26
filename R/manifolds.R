#' Product manifold definition
#'
#' Define a product manifold composed of simpler manifolds
#'
#' @param ... One or more simpler \link{Manifold definitions}
#'
#' @return List containing manifold definitions for the product manifold
#'
#' @name Product manifold definition
#'
#' @export
get.product.defn <- function(...) {
	x <- list(...)
	L <- length(x)
	if (L == 0) { stop("Must provide at least one simple manifold") }
	
	for (i in 1:L) {
		if (class(x[[i]]) != "Roptlib::manifold.defn") {
			stop("Each entry of mani.defn argument should be of class Roptlib::manifold.defn")
		}
	}
	
	structure(x, class = c("Roptlib::product.manifold.defn"))
}

#' Manifold definitions
#'
#' Get definitions for simple manifolds
#'
#' @details The functions define manifolds as follows:
#' \itemize{
#' \item{\code{get.stiefel.defn}}: Stiefel manifold
#'    \eqn{\{X \in R^{n \times p} : X^T X = I\}}
#' \item{\code{get.grassmann.defn}}: Grassmann manifold of \eqn{p}-dimensional
#'   subspaces in \eqn{R^n}
#' \item{\code{get.spd.defn}}: Manifold of \eqn{n \times n} symmetric positive
#'    definite matrices
#' \item{\code{get.sphere.defn}}: Manifold of \eqn{n}-dimensional vectors on
#'    the unit sphere
#' \item{\code{get.euclidean.defn}}: Euclidean \eqn{R^{n \times m}} space
#' \item{\code{get.lowrank.defn}}: Low-rank manifold
#'    \eqn{\{ X \in R^{n \times m} : \textrm{rank}(X) = p \}}
#' \item{\code{get.orthgroup.defn}}: Orthonormal group
#'    \eqn{\{X \in R^{n \times n} : X^T X = I\}}
#' }
#'
#' @param n Dimension for manifold object (see Details)
#' @param p Dimension for manifold object (see Details)
#' @param m Dimension for manifold object (see Details)
#' @param numofmani Multiplicity of this space. For example, use
#'        \code{numofmani = 2} if problem requires 2 points from this manifold
#' @param ParamSet A positive integer indicating a set of properties for the
#'        manifold which can be used by the solver. See Huang et al (2015)
#'        for details.
#'
#' @return List containing input arguments and name field denoting the type of manifold
#'
#' @name Manifold definitions
#'
#' @references Wen Huang, Kyle A. Gallivan, and P.A. Absil (2015).
#'   Riemannian Manifold Optimization Library.
#'   URL \url{www.math.fsu.edu/~whuang2/pdf/USER_MANUAL_for_2015-11-30.pdf}
NULL


#' @name Manifold definitions
#' @export
get.stiefel.defn <- function(n, p, numofmani = 1, ParamSet = 1) {
	structure(
		list(name = "Stiefel",
			 n = n,
			 p = p,
			 m = 1,
			 numofmani = numofmani,
			 ParamSet = ParamSet),
		class = c("Roptlib::manifold.defn")
	)
}

#' @name Manifold definitions
#' @export
get.grassmann.defn <- function(n, p, numofmani = 1, ParamSet = 1) {
	structure(
		list(name = "Grassmann",
			 n = n,
			 p = p,
			 m = 1,
			 numofmani = numofmani,
			 ParamSet = ParamSet),
		class = c("Roptlib::manifold.defn")
	)
}

#' @name Manifold definitions
#' @export
get.spd.defn <- function(n, numofmani = 1, ParamSet = 1) {
	structure(
		list(name = "SPDManifold",
			 n = n,
			 p = n,
			 m = 1,
			 numofmani = numofmani,
			 ParamSet = ParamSet),
		class = c("Roptlib::manifold.defn")
	)
}

#' @name Manifold definitions
#' @export
get.sphere.defn <- function(n, numofmani = 1, ParamSet = 1) {
	structure(
		list(name = "Sphere",
			 n = n,
			 p = n,
			 m = 1,
			 numofmani = numofmani,
			 ParamSet = ParamSet),
		class = c("Roptlib::manifold.defn")
	)
}

# @name Manifold definitions
#get.oblique.defn <- function(n, m, numofmani = 1, ParamSet = 1) {
#	structure(
#		list(name = "Oblique",
#			 n = n,
#			 p = 1,
#			 m = m,
#			 numofmani = numofmani,
#			 ParamSet = ParamSet),
#		class = c("Roptlib::manifold.defn")
#	)
#}

#' @name Manifold definitions
#' @export
get.euclidean.defn <- function(n, m, numofmani = 1, ParamSet = 1) {
	structure(
		list(name = "Euclidean",
			 n = n,
			 p = 1,
			 m = m,
			 numofmani = numofmani,
			 ParamSet = ParamSet),
		class = c("Roptlib::manifold.defn")
	)
}

#' @name Manifold definitions
#' @export
get.lowrank.defn <- function(n, m, p, numofmani = 1, ParamSet = 1) {
	structure(
		list(name = "LowRank",
			 n = n,
			 p = p,
			 m = m,
			 numofmani = numofmani,
			 ParamSet = ParamSet),
		class = c("Roptlib::manifold.defn")
	)
}

#' @name Manifold definitions
#' @export
get.orthgroup.defn <- function(n, numofmani = 1, ParamSet = 1) {
	structure(
		list(name = "OrthGroup",
			 n = n,
			 p = 1,
			 m = 1,
			 numofmani = numofmani,
			 ParamSet = ParamSet),
		class = c("Roptlib::manifold.defn")
	)
}

# @name Manifold definitions
#get.l2sphere.defn <- function(n, numofmani = 1, ParamSet = 1) {
#	structure(
#		list(name = "L2Sphere",
#			 n = n,
#			 p = 1,
#			 m = 1,
#			 numofmani = numofmani,
#			 ParamSet = ParamSet),
#		class = c("Roptlib::manifold.defn")
#	)
#}

