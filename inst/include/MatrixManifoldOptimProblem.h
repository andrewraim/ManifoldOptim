#ifndef MATRIX_MANIFOLD_OPTIM_PROBLEM_H
#define MATRIX_MANIFOLD_OPTIM_PROBLEM_H

#include <RcppArmadillo.h>
#include <cstring>
#include <assert.h>
#include <iostream>
#include "ManifoldOptimProblem.h"

class MatrixManifoldOptimProblem : public ManifoldOptimProblem
{

public:
	MatrixManifoldOptimProblem(bool useNumericalGrad)
	: ManifoldOptimProblem(useNumericalGrad)
	{
	}

	virtual ~MatrixManifoldOptimProblem() {}

	virtual double objFun(const arma::mat &X) const = 0;
	virtual arma::mat gradFun(const arma::mat &X) const = 0;
};

#endif

