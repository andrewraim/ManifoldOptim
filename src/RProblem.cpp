#include "RProblem.h"

RProblem::RProblem(const Rcpp::Function& objRFun, const Rcpp::Function& gradRFun)
: _objRFun(objRFun), _gradRFun(gradRFun), Problem()
{
}

double RProblem::f(Variable* x) const
{
	// x can represent multiple vectors and matrices combined together
	int nn = x->Getlength();
	Rcpp::NumericVector X(nn);
	CopyFrom(X, x);
	return Rcpp::as<double>(_objRFun(X));
}

void RProblem::EucGrad(Variable* x, Vector* egf) const
{
	int nn = x->Getlength();
	Rcpp::NumericVector X(nn);
	CopyFrom(X, x);

	Rcpp::NumericMatrix G = _gradRFun(X);
	CopyFrom(egf, G);
}

