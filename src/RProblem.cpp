#include "RProblem.h"

RProblem::RProblem(const Rcpp::Function& objRFun, const Rcpp::Function& gradRFun)
: _objRFun(objRFun), _gradRFun(gradRFun), Problem()
{
}

// x can represent multiple vectors and matrices combined together
// Let's extract the individual elements into a list (of arrays)
// and return them to R

double RProblem::f(Variable* x) const
{
	Rcpp::List args = ExtractElements(x);
	return Rcpp::as<double>(_objRFun(args));
}

void RProblem::EucGrad(Variable* x, Vector* egf) const
{
	Rcpp::List args = ExtractElements(x);
	Rcpp::NumericMatrix G = _gradRFun(args);
	CopyFrom(egf, G);
}

