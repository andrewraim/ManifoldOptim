#ifndef SOLVER_FACTORY_OPTIM
#define SOLVER_FACTORY_OPTIM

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

// using namespace arma; 
// using namespace Rcpp;
using namespace ROPTLIB;

//namespace ROPTLIB
//{

enum SolverType
{
	LRBFGS_Type = 1,
	LRTRSR1_Type = 2,
	RBFGS_Type = 3,
	RBroydenFamily_Type = 4,
	RCG_Type = 5,
	RNewton_Type = 6,
	RSD_Type = 7,
	RTRNewton_Type = 8,
	RTRSD_Type = 9,
	RTRSR1_Type = 10,
	RWRBFGS_Type = 11
	// MRankAdaptive,		// This one takes an extra input
};

class SolverFactory
{
public:
	// static void GetSolver(SolverType s, const Problem& prob,
	//	const Variable& X_init, LinearOPE& H_init, Solvers* solver);
	static Solvers* GetSolver(SolverType s, const Problem& prob,
		const Variable& X_init);
};

//};

#endif

