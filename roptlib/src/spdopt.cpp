// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>

#include "Problems/RProblem.h"
#include "SPDVector.h"
#include "SPDVariable.h"
#include "SPDManifold.h"
#include "RTRSR1.h"
#include "RBroydenFamily.h"
#include "def.h"

using namespace arma; 
using namespace Rcpp;
using namespace ROPTLIB;

/**
 * Optimization over symmetric positive definite manifolds with User supplied 
 * initial matrix, objective function, and gradient function
 */
// [[Rcpp::export]]
arma::mat spdopt(arma::mat& initX, SEXP sexpobjfun, SEXP sexpgrad){

  // obtain the passed objective function
  XPtr<objFuncPtr> xpobjfun(sexpobjfun);
  objFuncPtr objfun = *xpobjfun;

  // obtain the passed gradient function
  XPtr<gradFuncPtr> xpgrad(sexpgrad);
  gradFuncPtr grad = *xpgrad;

  size_t n = initX.n_rows;
  size_t p = initX.n_cols;

  if(n != p){
    cout << "ERROR: need square matrix." << endl;
    exit(0);
  }

  // initialize
  SPDVariable SPDX(n);

  double *SPDXptr = SPDX.ObtainWriteEntireData();
  
  for(integer i = 0; i < n; ++i)
    for(integer j = 0; j < p; ++j)
      SPDXptr[COLM(i, j, n)] = initX(i,j);

  // Define the manifold
  SPDManifold Domain(n);
  Domain.SetHasHHR(true); /*set whether the manifold uses the idea in [HGA2015, Section 4.3] or not*/


  // Define the problem
  RProblem Prob(objfun, grad, 2);
  Prob.SetDomain(&Domain);

  Domain.CheckParams();

  // Run the optimization algorithm
  // (Riemannian trust-region symmetric rank-one update)
  RTRSR1 RTRSR1solver(&Prob, &SPDX);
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
