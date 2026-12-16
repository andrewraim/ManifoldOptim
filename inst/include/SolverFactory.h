#ifndef MANIFOLD_OPTIM_SOLVER_FACTORY_H
#define MANIFOLD_OPTIM_SOLVER_FACTORY_H

#include "ROPTLIB.h"
#include "ManifoldOptimException.h"

using namespace ROPTLIB;

class SolverFactory
{
public:
	static Solvers* GetSolver(const std::string& solverName, const Problem* prob,
		const Variable* X_init, LinearOPE* H_init);
};

#endif

