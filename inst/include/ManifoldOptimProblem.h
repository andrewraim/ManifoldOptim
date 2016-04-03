#ifndef MANIFOLD_OPTIM_PROBLEM_H
#define MANIFOLD_OPTIM_PROBLEM_H

#include <RcppArmadillo.h>
#include <cstring>
#include <assert.h>
#include <iostream>

class ManifoldOptimProblem
{

public:
	ManifoldOptimProblem(bool useNumericalGrad)
	: _useNumericalGrad(useNumericalGrad)
	{
	}
	//virtual ~ManifoldOptimProblem() = 0;
	virtual ~ManifoldOptimProblem() {};
	bool UseNumericalGrad() const { return _useNumericalGrad; }
	//bool UseNumericalGrad() const;

protected:
	bool _useNumericalGrad;
};

#endif

