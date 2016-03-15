#include "RProblem.h"

RProblem::RProblem(const Rcpp::Function& objFun, const Rcpp::Function& gradFun)
: _objFun(objFun), _gradFun(gradFun), Problem()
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
	const Rcpp::NumericVector& X = ToNumericVector(x);
	Rcpp::NumericMatrix G = _gradFun(X);
	CopyFrom(egf, G);
}

