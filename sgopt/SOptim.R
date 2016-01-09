
SOptim <- function(Y0, objfun, grad = NULL, max_iter=100, Htol = 1e-4, miter=10, verbose=FALSE)
{
	dd <- ncol(Y0)
	nn <- nrow(Y0)
	Y0 <- orthonorm(Y0)

	if (is.null(grad)) {
		if (verbose) printf("No gradient function provided. Using finite differences.\n")
		grad <- function(x) { numDeriv::grad(func = objfun, x = x) }
	}
	
	fy <- grad(Y0)
	G <- fy - Y0 %*% t(fy) %*% Y0
	H <- -G; Yk <- Y0; Ynew <- Y0

	iter <- 1
	Yklist <- list()
	fvalues <- rep(NA,max_iter+1)
	converge <- FALSE

	if (verbose) printf("%s\t%s\t%s\n", "iter", "    objfun", "     Hnorm")

	while (iter < max_iter)
	{
		A <- t(Yk) %*% H
		if (dd > 1) A <- (A - t(A))/2	

		fvalue <- objfun(Yk)
		Hnorm <- Trace(t(H) %*% H) - (1/2) * Trace(A %*% t(A))

		if (verbose) printf("%4.0i\t%1.4e\t%1.4e\n", iter, fvalue, Hnorm)

		# Test for convergence of Hnorm
		if (Hnorm < Htol) {converge=TRUE; break}
    
		mat <- H - Yk %*% A; QR <- qr(mat); Q <- qr.Q(QR); R <- qr.R(QR)

		repeat
		{
			optimize.out <- optimize(f = fun_t, interval = c(-miter,miter), objfun, Yk, A, Q, R, dd)
			tmin <- optimize.out$minimum
      
			if(is.na(optimize.out$objective)) break
			newfvalue <- optimize.out$objective
      
			if ((newfvalue <= fvalue) || (miter < 1e-5)) break
		 	miter <- miter/2
		}

		YtMN <- fun_YtMN(tmin, Yk, A, Q, R, dd)
		M <- YtMN$M
		N <- YtMN$N
		Ynew <- YtMN$Yt

		fynew <- grad(Ynew)
		Gnew <- fynew - Ynew %*% t(fynew) %*% Ynew

		### See last step of algorithm in paper ###
		df <- dd*(nn-dd) + dd*(dd-1)/2

		if ((iter+1)%%df == 0) Hnew <- -Gnew else 
		{
			### Parallel Transport ###
			tauH <- H %*% M - Yk %*% t(R) %*% N

			### Conjugate Gradient ###
			term <- Gnew - G # Can also set term = Gnew
			gamma_numerator <- Trace(t(term) %*% Gnew) - (1/2) * Trace((t(term) %*% Ynew) %*% (t(Ynew) %*% Gnew))
			tGY <- t(G) %*% Ynew
			gamma_denom <- Trace(t(G) %*% G) - (1/2) * Trace(tGY * t(tGY))

			if (gamma_denom == 0) stop("error/convergence")

			gamma <- gamma_numerator/gamma_denom
			Hnew <- -Gnew + gamma * tauH
		}

		# Update H, G and Yk  
		H <- Hnew; G <- Gnew; Yk <- Ynew

		Yklist[[iter+1]] <- Yk
		fvalues[iter+1] <- newfvalue

		iter <- iter + 1
	}
	return(list(B=Ynew, AllY=Yklist, values=fvalues, converge=converge))
}


