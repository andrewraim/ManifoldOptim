// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
#include <iostream>

using namespace arma;
using namespace Rcpp;

typedef vec (*funcPtr)(const vec& x);

// used for passing C++ functions from R as objective functions and 
// gradient functions
typedef arma::vec (*gradFuncPtr)(const arma::mat& x);
typedef double (*objFuncPtr)(const arma::mat& x);


/**
 * User defined gradient function
 */
arma::vec grad_fun(const arma::mat& x){

  std::cout << "GRAD_FUN" << std::endl;
  exit(0);

  arma::vec grad;
  return grad;
}

/**
 * User defined objective function
 */

double obj_fun(const arma::mat& x){

  std::cout << "OBJ_FUN" << std::endl;
  exit(0);

  return 0.0;
}

// [[Rcpp::export]]
XPtr<gradFuncPtr> getGradFun() {
  return(XPtr<gradFuncPtr>(new gradFuncPtr(&grad_fun)));
}

// [[Rcpp::export]]
XPtr<objFuncPtr> getObjFun() {
  return(XPtr<objFuncPtr>(new objFuncPtr(&obj_fun)));
}

