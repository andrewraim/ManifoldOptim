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
arma::mat A;
int p;
int d;

/**
 * User defined gradient function
 */
arma::mat grad_fun(const arma::mat& X){

  arma::mat Y = X.cols(0, d-1);
  arma::mat YO = X.cols(d, p-1);

  //return Y.t() * A * YO;
  return X.t() * A * X;

}

/**
 * User defined objective function
 */
double obj_fun(const arma::mat& X){

  //arma::mat Y = X.cols(0, d-1);
  arma::mat Y = X;
  double val = 0.5 * arma::accu(arma::diagvec(Y.t() * A * Y));

  return val;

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
void setVariables(const arma::mat& A_, int d_, int p_){
  A = A_;
  d = d_;
  p = p_;
}
