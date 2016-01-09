sgoptim <- function(Y, objfun, method = "steifel", verbose = TRUE)
{

  if("grassman" %in% method){
    print("Running Grassman...")
    GOptim(objfun, Y, verbose=verbose)
    #ans <- 
    #return ans
  }else if("steifel" %in% method){
    print("Running Steifel...")
    SOptim(Y, objfun, verbose=verbose)
    #ans <- 
    #return ans
  }
}