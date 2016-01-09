fGOptim <-
  function (objfun, W, sim_anneal = FALSE, temp_init = 20, cooling_rate = 2, 
            max_iter_sa = 100, eps_conv = 1e-05, max_iter = 300, eps_grad = 1e-05, 
            eps_f = .Machine$double.eps, verbose = FALSE) 
  {
    call <- match.call()
    if ((is.null(W$Qt)) & (is.null(W$dim))) stop("Missing initial values")
    
    if (!is.null(W$Qt))
    {
      Qt <- forthonorm(W$Qt)
      p <- nrow(Qt)
      d <- W$dim[1]
    }
    else 
    {
      dimx <- W$dim
      p = dimx[2]
      d <- dimx[1]
      tempQ <- matrix(rnorm(p^2), ncol = p)
      Qt <- Re(eigen(t(tempQ) %*% tempQ)$vectors)
    }
    
    if (verbose) cat("Initialization...", "\n")
    
    if (sim_anneal) 
    {
      temperature <- temp_init
      
      if (verbose) 
      {
        cat("Simulated Annealing...", "This may take a while.")
        cat("\nInitial temperature=", temp_init, "\n")
        cat("Cooling...\n")
        cat("Current temperature:\n")
      }
      while (temperature > 0.1) 
      {
        for (i in 1:max_iter_sa) 
        {
          W$Qt <- Qt
          alpha <- matrix(0, p, p)
          fvalue <- objfun(W)$value
          ws <- matrix(rnorm(d * (p - d)), nrow = d, ncol = (p - d))
	  temp_alpha <- fgetGrad(W$Qt, W$sigmas$S, W$sigmas$S_res, fvalue, eps_grad, p, d) + sqrt(temperature) * ws	
          #temp_alpha <- getGradient(objfun, W, fvalue, eps_grad) + sqrt(temperature) * ws
          alpha[1:d, (d + 1):p] <- temp_alpha
	  #cat("alpha: ", alpha, "\n")
	  #print("alpha:\n")
	  #print(alpha)
	  #cat("\np: ", p, "\n")
	  #cat("d: ", d, "\n")
          matA <- fgetA(alpha, p, d)
          
          delta0 <- optimize(f=func_delta, interval=c(-.2,.2), maximum=TRUE, cW=W, matA=matA)$maximum
          
          Expm <- matrix(attributes(Matrix::expm(Matrix(-delta0 * matA)))$x, nrow = nrow(matA), ncol = ncol(matA))
          c_W <- W      
          c_Qt <- forthonorm(Qt %*% t(Expm))       
          c_W$Qt <- c_Qt     
          c_fvalue <- objfun(c_W)$value

          diff_ratio <- exp((c_fvalue - fvalue)/temperature)
          selector <- as.numeric(runif(1) < min(diff_ratio, 1))
          newQt <- c_Qt
          Qt <- selector * newQt + (1 - selector) * Qt
        }
        temperature <- temperature/cooling_rate
        if (verbose) cat(temperature, "\n")
      }
    }
    
    iter = 1
    converged = FALSE
    norm_grads <- NULL
    W$Qt <- Qt
    fvalue <- objfun(W)$value
    alpha <- matrix(0, p, p)
    
    temp_alpha <- fgetGrad(W$Qt, W$sigmas$S, W$sigmas$S_res, fvalue, eps_grad, p, d)	
    #temp_alpha <- getGradient(objfun, W, fvalue, eps_grad)
    
    alpha[1:d, (d + 1):p] <- temp_alpha
    norm_grad <- Matrix::norm(alpha, type="F") 
    
    if (verbose) 
    {
      cat(sprintf("%s %s %s", "iter", "   loglik", "         gradient"), "\n")
      cat(sprintf("%4.0i\t%1.4e\t%1.4e\t", iter, fvalue, norm_grad), "\n")
    }
    new_fvalue <- fvalue
    fvalues <- fvalue
    norm_grads <- norm_grad
    
    if ((norm_grad <= eps_conv)) 
    {
      converged = TRUE
      return(invisible(list(Qt = round(Qt, digits = 4), d = d,  norm_grads = norm_grads, 
                            fvalues = fvalues, converged = converged, call = call)))
    }
    
    repeat 
    {
      iter = iter + 1
      matA <- fgetA(alpha, p, d)
            
      delta0 <- try(optimize(f=func_delta, interval=c(-.2,.2), 
                             maximum=TRUE, cW=W, matA=matA)$maximum, silent=TRUE)
      
      if (class(delta0) == "try-error") 
        return(invisible(list(Qt = round(Qt, digits = 4), d = d,  norm_grads = norm_grads, 
                              fvalues = fvalues, converged = converged, call = call)))
      
      Expm <- matrix(attributes(Matrix::expm(Matrix(-delta0 * matA)))$x, nrow = nrow(matA), ncol = ncol(matA))
      candidate_W <- W      
      candidate_Qt <- forthonorm(Qt %*% t(Expm))       
      candidate_W$Qt <- candidate_Qt     
      candidate_fvalue <- objfun(candidate_W)$value

      temp_alpha <- fgetGrad(candidate_W$Qt, candidate_W$sigmas$S, candidate_W$sigmas$S_res, candidate_fvalue, eps_grad, p, d)	
      #temp_alpha <- getGradient(objfun, candidate_W, candidate_fvalue, eps_grad)
      
      alpha[1:d, (d + 1):p] <- temp_alpha
      norm_grad <- Matrix::norm(alpha, type="F") 
      
      if ((norm_grad <= eps_conv)) 
      {
        if (verbose) cat(sprintf("%4.0i\t%1.4e\t%1.4e\t", iter, candidate_fvalue, norm_grad), "\n")    
        converged = TRUE
        break
      }
      
      if ((candidate_fvalue - fvalue) > eps_f) 
      {
        if (verbose) cat(sprintf("%4.0i\t%1.4e\t%1.4e\t", iter, candidate_fvalue, norm_grad), "\n")
        
        fvalue <- candidate_fvalue
        Qt <- candidate_Qt
        W$Qt <- Qt
        fvalues <- c(fvalues, fvalue)
        norm_grads <- c(norm_grads, norm_grad)
      }
      if (iter >= max_iter) 
      {
        if (verbose) message("Convergence may not have been reached.\nMaximum iterations is reached")
        break
      }
    }
    return(invisible(list(Qt = round(Qt, digits = 4), d = d, norm_grads = norm_grads, 
                          fvalues = fvalues, converged = converged, call = call)))
  }
