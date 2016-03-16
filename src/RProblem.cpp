#include "RProblem.h"

// This constructor uses numerical differentiation rather than a given _gradFun.
// If the user attempts to call _gradFun, it will call out to default.grad in R.
// This function informs the R user that they can't access gradFun from there.
// TBD: Is this better than asking for the user to set up numDeriv themselves?
RProblem::RProblem(const Rcpp::Function& objFun)
: _objFun(objFun), _gradFun(Environment::namespace_env("roptlib")["default.grad"]),
  _useNumericalGrad(true), ManifoldOptimProblem()
{
}

RProblem::RProblem(const Rcpp::Function& objFun, const Rcpp::Function& gradFun)
: _objFun(objFun), _gradFun(gradFun), _useNumericalGrad(false), ManifoldOptimProblem()
{
}

// x can represent multiple vectors and matrices combined together
// Let's extract the individual elements into a list (of arrays)
// and return them to R

double RProblem::f(Variable* x) const
{
	const Rcpp::NumericVector& X = ToNumericVector(x);
	return Rcpp::as<double>(_objFun(X));
}

void RProblem::EucGrad(Variable* x, Vector* egf) const
{
	if (_useNumericalGrad) {
		ManifoldOptimProblem::EucGrad(x, egf);
	} else {
		const Rcpp::NumericVector& X = ToNumericVector(x);
		// TBD: A NumericVector below should be okay. Don't need to keep track of dimensions
		Rcpp::NumericMatrix G = _gradFun(X);
		CopyFrom(egf, G);
	}
}

