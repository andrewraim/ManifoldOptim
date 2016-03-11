// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
#include <iostream>

using namespace arma;
using namespace Rcpp;

typedef vec (*funcPtr)(const vec& x);

// used for passing C++ functions from R as objective functions and 
// gradient functions
typedef arma::mat (*gradFuncPtr)(const arma::mat& x);
typedef double (*objFuncPtr)(const arma::mat& x);


// Global variables
arma::mat B;
arma::mat D;

/**
 * User defined gradient function
 */
arma::mat grad_fun(const arma::mat& X){

  arma::mat grad = 2 * B * X * D;
  //  std::cout << X << std::endl;
  return grad;

}

/**
 * User defined objective function
 */
double obj_fun(const arma::mat& X){

  return arma::trace(X.t() * B * X * D);

}

// [[Rcpp::export]]
XPtr<gradFuncPtr> getGradFun() {
  return(XPtr<gradFuncPtr>(new gradFuncPtr(&grad_fun)));
}

// [[Rcpp::export]]
XPtr<objFuncPtr> getObjFun() {
  return(XPtr<objFuncPtr>(new objFuncPtr(&obj_fun)));
}

// [[Rcpp::export]]
void setVariables(const arma::mat& B_, const arma::mat& D_){
  B = B_;
  D = D_;
}
