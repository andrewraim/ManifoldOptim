// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>

#include "Problems/RProblem.h"
#include "GrassVector.h"
#include "GrassVariable.h"
#include "Grassmann.h"
#include "RTRSR1.h"
#include "RBroydenFamily.h"
#include "def.h"

using namespace arma; 
using namespace Rcpp;
using namespace ROPTLIB;

/**
 * Optimization over Grassman manifolds with User supplied 
 * initial matrix, objective function, and gradient function
 */
// [[Rcpp::export]]
arma::mat gopt(arma::mat& initX, SEXP sexpobjfun, SEXP sexpgrad){

  // obtain the passed objective function
  XPtr<objFuncPtr> xpobjfun(sexpobjfun);
  objFuncPtr objfun = *xpobjfun;

  // obtain the passed gradient function
  XPtr<gradFuncPtr> xpgrad(sexpgrad);
  gradFuncPtr grad = *xpgrad;

  size_t n = initX.n_rows;
  size_t p = initX.n_cols;

  // initialize
  GrassVariable GrassX(n, p);

  double *GrassXptr = GrassX.ObtainWriteEntireData();
  
  for(integer i = 0; i < n; ++i)
    for(integer j = 0; j < p; ++j)
      GrassXptr[COLM(i, j, n)] = initX(i,j);

  // Define the manifold
  Grassmann Domain(n, p);

  // Define the problem
  RProblem Prob(objfun, grad, 1);
  Prob.SetDomain(&Domain);

  Domain.CheckParams();

  // Run the optimization algorithm
  // (Riemannian trust-region symmetric rank-one update)
  RTRSR1 RTRSR1solver(&Prob, &GrassX);
  RTRSR1solver.CheckParams();
  RTRSR1solver.Run();

  // return the result
  const Variable *xopt = RTRSR1solver.GetXopt();
  const double *xoptptr = xopt->ObtainReadData();

  // RBroydenFamily RBroydenFamilysolver(&Prob, &StieX);
  // RBroydenFamilysolver.LineSearch_LS = static_cast<LSAlgo> (0);
  // RBroydenFamilysolver.DEBUG = FINALRESULT;
  // RBroydenFamilysolver.CheckParams();
  // RBroydenFamilysolver.Run();

  // // return the result
  // const Variable *xopt = RBroydenFamilysolver.GetXopt();
  // const double *xoptptr = xopt->ObtainReadData();

  arma::mat result(n, p);

  for(integer i = 0; i < n; ++i)
    for(integer j = 0; j < p; ++j)
      //result(i, j) = xoptptr[i*p + j];
      result(i, j) = xoptptr[COLM(i, j, n)];

  return result;
}
