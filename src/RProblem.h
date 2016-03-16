#ifndef R_PROBLEM_H
#define R_PROBLEM_H

#include <RcppArmadillo.h>
//#include <Rcpp.h>
#include "ManifoldOptimProblem.h"
#include "Util.h"
#include <cstring>
#include <def.h>
#include <assert.h>
#include <iostream>

using namespace Rcpp;
using namespace ROPTLIB;

class RProblem : public ManifoldOptimProblem
{

public:
	RProblem(const Rcpp::Function& objFun);
	RProblem(const Rcpp::Function& objRFun, const Rcpp::Function& gradRFun);
	// virtual ~RProblem(){}

	virtual double f(Variable *x) const;
	virtual void EucGrad(Variable *x, Vector *egf) const;
	// virtual void EucHessianEta(Variable *x, Vector *etax, Vector *exix) const

	Rcpp::Function _objFun;
	Rcpp::Function _gradFun;

private:
	bool _useNumericalGrad;
};

#endif

