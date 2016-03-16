#ifndef MANIFOLD_OPTIM_PROBLEM_H
#define MANIFOLD_OPTIM_PROBLEM_H

#include "Problems/Problem.h"
//#include "Util.h"
#include <cstring>
#include <def.h>
#include <assert.h>
#include <iostream>

using namespace ROPTLIB;

class ManifoldOptimProblem : public Problem
{

public:
	ManifoldOptimProblem() { _eps = 1e-8; }
	virtual ~ManifoldOptimProblem() {}

	virtual void EucGrad(Variable *x, Vector *egf) const;

protected:
	double GetEps() const { return _eps; }
	void GetEps(double eps) { _eps = eps; }

	double _eps;
};

#endif

