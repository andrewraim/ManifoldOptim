# This example was adapted from:
# http://mcglinn.web.unc.edu/blog/linking-c-with-r-in-windows/
# It was translated to run in Linux

dyn.load("sequence_example.so")

sum.seq <- function(start, size)
{
	sum.vect <- as.integer(rep(0, size))
	res <- .C("sumSeq", start = as.integer(start), size = as.integer(size),
		sumVect = sum.vect)
	return(res$sumVect)
}

fibo.seq <- function(size)
{
	sum.vect <- as.integer(rep(0, size))
	res <- .C("fiboSeq", size = as.integer(size),
	   sumVect = sum.vect)
	return(res$sumVect)
}

sum.seq(10, 5)
fibo.seq(10)