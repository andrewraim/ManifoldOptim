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

	return(x)
}

default.grad <- function(x) {
	stop("By default, numerical differentiation method was set. This cannot be called from R")
}

