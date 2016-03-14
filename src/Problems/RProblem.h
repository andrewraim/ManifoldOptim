#ifndef R_PROBLEM_H
#define R_PROBLEM_H

//#include <RcppArmadillo.h>
#include <Rcpp.h>
#include "Problems/Problem.h"
#include "Util.h"
#include <cstring>
#include <def.h>
#include <assert.h>
#include <iostream>

using namespace Rcpp;
using namespace ROPTLIB;

namespace ROPTLIB
{

class RProblem : public Problem
{

public:
	RProblem(const Rcpp::Function& objRFun, const Rcpp::Function& gradRFun);
	// virtual ~RProblem(){}

	virtual double f(Variable *x) const;
	virtual void EucGrad(Variable *x, Vector *egf) const;
	// virtual void EucHessianEta(Variable *x, Vector *etax, Vector *exix) const

//private:
	Rcpp::Function _objRFun;
	Rcpp::Function _gradRFun;
};

};

/*
RCPP_MODULE(roptlib_module) {
	class_<RProblem>("RProblem")
	.constructor<Function,Function>()
	// .method("f", &RProblem::f)
	// .method("EucGrad", &RProblem::EucGrad)
	.field_readonly("objRFun", &RProblem::_objRFun)
	.field_readonly("gradRFun", &RProblem::_gradRFun)
	;
}
*/

#endif
