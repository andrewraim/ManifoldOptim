#' Simple manifold definitions
#'
#' Get definitions for simple manifolds
#'
#' @param n First dimension for manifold objects
#' @param p Second dimension for manifold objects
#' @param m TBD
#' @param numofmani Multiplicity of the space
#' @param ParamSet TBD
#'
#' @return List of containing input arguments and name field denoting the type of manifold
#'
# @examples
# plot_crayons()
#'
#' @name Manifold definitions
#'
get.stiefel.defn <- function(n, p, m = 1, numofmani = 1, ParamSet = 1) {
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

#' @name Manifold definitions
get.oblique.defn <- function(n, m, numofmani = 1, ParamSet = 1) {
	structure(
		list(name = "Oblique",
			 n = n,
			 p = 1,
			 m = m,
			 numofmani = numofmani,
			 ParamSet = ParamSet),
		class = c("Roptlib::manifold.defn")
	)
}

#' @name Manifold definitions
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

#' @name Manifold definitions
get.l2sphere.defn <- function(n, numofmani = 1, ParamSet = 1) {
	structure(
		list(name = "L2Sphere",
			 n = n,
			 p = 1,
			 m = 1,
			 numofmani = numofmani,
			 ParamSet = ParamSet),
		class = c("Roptlib::manifold.defn")
	)
}

