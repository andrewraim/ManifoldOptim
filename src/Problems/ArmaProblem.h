/**
 * Date Created: 12/2/15
 * Description:
 * This is an interface to the roptlib software using arma
 */
#ifndef ARMA_PROBLEM_H
#define ARMA_PROBLEM_H

// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
// #include <arma.h>
#include "Problem.h"
#include "Util.h"
#include <cstring>
#include <def.h>
#include <assert.h>
#include <iostream>

// used for passing C++ functions from R as objective functions and 
// gradient functions
// typedef arma::mat (*gradFuncPtr)(const arma::mat& x);
// typedef double (*objFuncPtr)(const arma::mat& x);

namespace ROPTLIB{

class ArmaProblem : public Problem {

public:
	ArmaProblem();
	// virtual ArmaProblem() = 0;
	// ArmaProblem(objFuncPtr objfun, gradFuncPtr grad, int manifold_type);
	// virtual ~RProblem(){}

	virtual double f(Variable *x) const;
	virtual void EucGrad(Variable *x, Vector *egf) const;
	// virtual void EucHessianEta(Variable *x, Vector *etax, Vector *exix) const;

	virtual double f(const arma::mat& X) const = 0;
	virtual arma::mat EucGrad(const arma::mat& X) const = 0;
	// void EucHessianEta(Variable *x, Vector *etax, Vector *exix) const;
protected:

//private:
//	objFuncPtr objfun;
//	gradFuncPtr grad;
//	int manifold_type;
};
}

#endif
