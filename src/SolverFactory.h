#ifndef SOLVER_FACTORY_H
#define SOLVER_FACTORY_H

#include "Util.h"
#include "Solvers/Solvers.h"
#include "Solvers/LRBFGS.h"
#include "Solvers/LRTRSR1.h"
#include "Solvers/RBFGS.h"
#include "Solvers/RBroydenFamily.h"
#include "Solvers/RCG.h"
#include "Solvers/RNewton.h"
#include "Solvers/RSD.h"
#include "Solvers/RTRNewton.h"
#include "Solvers/RTRSD.h"
#include "Solvers/RTRSR1.h"
#include "Solvers/RWRBFGS.h"
#include "Problems/Problem.h"
#include "def.h"

using namespace ROPTLIB;

class SolverFactory
{
public:
	static Solvers* GetSolver(const std::string& solverName, const Problem& prob,
		const Variable& X_init, LinearOPE& H_init);
};

#endif

