#include "StiefelOptim.h"

// How can we read a Problem object, originally created in C++ via Rcpp module,
// back into C++?
// See: http://rcpp-devel.r-forge.r-project.narkive.com/5MzKnjRd/rcpp-modules-passing-object-pointer-back-to-c

Rcpp::List stiefel_optim(const arma::mat& initX, const arma::mat& initH,
	Problem& prob, const Rcpp::StringVector& solverKeys,
	const Rcpp::NumericVector& solverVals, int method, bool verbose)
{
	size_t n = initX.n_rows;
	size_t p = initX.n_cols;

	// Initial X
	StieVariable StieX(n, p);
	CopyFrom(&StieX, initX);

	// Initial H
	LinearOPE* linearOPE = nullptr;
	if (initH.n_rows > 0 && initH.n_cols > 0) {
		linearOPE = new LinearOPE(n);
		CopyFrom(linearOPE, initH);
	}

	// Set up params for solver
	PARAMSMAP solver_parms;
	for (integer i = 0; i < solverKeys.length(); i++) {
		std::string key = Rcpp::as<std::string>(solverKeys[i]);
		double val = solverVals[i];
		solver_parms[key] = val;
	}

	// Define the manifold
	Stiefel domain(n, p);

	// Initialize the problem
	prob.SetDomain(&domain);

	if (verbose) {
		domain.CheckParams();
	}

	// Initialize and run the optimization algorithm
	SolverType st = static_cast<SolverType>(method);
	Solvers* solver = SolverFactory::GetSolver(st, prob, StieX, *linearOPE);
	solver->SetParams(solver_parms);
	if (verbose) {
		solver->CheckParams();
	}
	solver->Run();

	// return the result
	const Variable *xopt = solver->GetXopt();
	arma::mat X(n, p);
	CopyFrom(X, xopt);

	List ret = List::create(Named("X", X),
		Named("fval", solver->Getfinalfun()),
		Named("elapsed", solver->GetComTime()),
		Named("iter", solver->GetIter()),
		Named("num.obj.eval", solver->Getnf()),
		Named("num.grad.eval", solver->Getng()),
		Named("normgf", solver->Getnormgf()),
		Named("normgfgf0", solver->Getnormgfgf0())
	);

	delete solver;
	return ret;
}

