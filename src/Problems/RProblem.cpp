/**
 * Date Created: 12/2/15
 * Description:
 * This is an interface to the roptlib software from R
 */
#include "RProblem.h"

namespace ROPTLIB{

RProblem::RProblem(const Rcpp::Function& objRFun, const Rcpp::Function& gradRFun)
: _objRFun(objRFun), _gradRFun(gradRFun), Problem()
{
}

double RProblem::f(Variable *x) const
{
	// access memory where matrices are stored	
	const double *xx_d = x->ObtainReadData();

	// access the size of this matrix (n by p)
	size_t n = x->Getsize()[0];
	size_t p = x->Getsize()[1];

	Rcpp::NumericMatrix X(n,p);
	for (integer i = 0; i < n; ++i) {
		for (integer j = 0; j < p; ++j) {
			X(i,j) = xx_d[COLM(i, j, n)];
		}
	}

	return Rcpp::as<double>(_objRFun(X));
}

void RProblem::EucGrad(Variable *x, Vector *egf) const
{
	// access memory where matrices are stored
	const double *xx_d = x->ObtainReadData();
	double *egf_d = egf->ObtainWriteEntireData();

	// access the size of this matrix (n by p)
	size_t n = x->Getsize()[0];
	size_t p = x->Getsize()[1];

	Rcpp::NumericMatrix X(n,p);
	for (integer i = 0; i < n; ++i) {
		for (integer j = 0; j < p; ++j) {
			X(i,j) = xx_d[COLM(i, j, n)];
		}
	}

	Rcpp::NumericMatrix G = _gradRFun(X);

	// convert back to an roptlib variable

	// Variable* grad_ropt_ptr = x->ConstructEmpty();
	for (integer i = 0; i < G.nrow(); ++i) {
		for (integer j = 0; j < G.ncol(); ++j) {
			egf_d[COLM(i, j, G.nrow())] = G(i,j);
		}
	}
	// grad_ropt_ptr->CopyTo(egf);
	// delete grad_ropt_ptr;
}

};


RCPP_MODULE(roptlib_module) {
	class_<RProblem>("RProblem")
	.constructor<Function,Function>()
	// .method("f", &RProblem::f)
	// .method("EucGrad", &RProblem::EucGrad)
	.field_readonly("objRFun", &RProblem::_objRFun)
	.field_readonly("gradRFun", &RProblem::_gradRFun)
	;
}

