#ifndef VECTOR_MANIFOLD_OPTIM_PROBLEM_H
#define VECTOR_MANIFOLD_OPTIM_PROBLEM_H

#include <RcppArmadillo.h>
#include <cstring>
#include <assert.h>
#include <iostream>
#include "ManifoldOptimProblem.h"

class VectorManifoldOptimProblem : public ManifoldOptimProblem
{
public:
	VectorManifoldOptimProblem(bool useNumericalGrad)
	: ManifoldOptimProblem(useNumericalGrad)
	{
	}
	virtual ~VectorManifoldOptimProblem() {}

	virtual double objFun(const arma::vec &X) const = 0;
	virtual arma::mat gradFun(const arma::vec &X) const = 0;
};

#endif

