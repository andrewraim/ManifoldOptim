#include "RProblem.h"

// This constructor uses numerical differentiation rather than a given _gradFun.
// If the user attempts to call _gradFun, it will call out to default.grad in R.
// This function informs the R user that they can't access gradFun from there.
// TBD: Is this better than asking for the user to set up numDeriv themselves?
RProblem::RProblem(const Rcpp::Function& objFun)
: VectorManifoldOptimProblem(true), _objFun(objFun), 
  _gradFun(Environment::namespace_env("Roptlib")["default.grad"])
{
}

RProblem::RProblem(const Rcpp::Function& objFun, const Rcpp::Function& gradFun)
: VectorManifoldOptimProblem(false), _objFun(objFun), _gradFun(gradFun)
{
}

double RProblem::objFun(const arma::vec &X) const
{
	return Rcpp::as<double>(_objFun(X));
}

arma::mat RProblem::gradFun(const arma::vec &X) const
{
	return Rcpp::as<arma::mat>(_gradFun(X));
}

