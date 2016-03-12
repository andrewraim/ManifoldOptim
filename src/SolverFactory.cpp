#include "SolverFactory.h"

//namespace ROPTLIB
//{

// void SolverFactory::GetSolver(SolverType s, const Problem& prob,
//	const Variable& X_init, LinearOPE& H_init, Solvers* solver)
Solvers* SolverFactory::GetSolver(SolverType s, const Problem& prob,
	const Variable& X_init)
{
	Solvers* solver;

	switch(s)
	{
		case LRBFGS_Type:
			solver = static_cast<Solvers*>(new LRBFGS(&prob, &X_init));
			break;
		case LRTRSR1_Type:
			solver = static_cast<Solvers*>(new LRTRSR1(&prob, &X_init));
			break;
		// case MRankAdaptive:
		//	solver = new MRankAdaptive(&prob, &X_init, Solvers *inSolver);
		//	break;
		case RBFGS_Type:
			// solver = static_cast<Solvers*>(new RBFGS(&prob, &X_init, &H_init));
			solver = static_cast<Solvers*>(new RBFGS(&prob, &X_init, nullptr));
			break;
		case RBroydenFamily_Type:
			// solver = static_cast<Solvers*>(new RBroydenFamily(&prob, &X_init, &H_init));
			solver = static_cast<Solvers*>(new RBroydenFamily(&prob, &X_init, nullptr));
			break;
		case RCG_Type:
			solver = static_cast<Solvers*>(new RCG(&prob, &X_init));
			break;
		case RNewton_Type:
			solver = static_cast<Solvers*>(new RNewton(&prob, &X_init));
			break;
		case RSD_Type:
			solver = static_cast<Solvers*>(new RSD(&prob, &X_init));
			break;
		case RTRNewton_Type:
			solver = static_cast<Solvers*>(new RTRNewton(&prob, &X_init));
			break;
		case RTRSD_Type:
			solver = static_cast<Solvers*>(new RTRSD(&prob, &X_init));
			break;
		case RTRSR1_Type:
			// solver = static_cast<Solvers*>(new RTRSR1(&prob, &X_init, &H_init));
			solver = static_cast<Solvers*>(new RTRSR1(&prob, &X_init, nullptr));
			break;
		case RWRBFGS_Type:
			// solver = static_cast<Solvers*>(new RWRBFGS(&prob, &X_init, &H_init));
			solver = static_cast<Solvers*>(new RWRBFGS(&prob, &X_init, nullptr));
			break;
		default:
			solver = nullptr;
	}

	return solver;
}

//}