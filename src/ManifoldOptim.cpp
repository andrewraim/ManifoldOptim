#include "ManifoldOptim.h"

Rcpp::List ManifoldOptim(const arma::vec& initX, const arma::mat& initH,
	Problem& prob, 
	const Rcpp::List& maniDefn,
	const Rcpp::List& maniParams,
	const Rcpp::List& solverParams,
	const std::string& method, 
	bool hasHHR)
{
	// Rprintf("Checkpoint 1\n");

	// Obtain manifold and iterate structure
	Manifold** manifolds;
	Variable* initialX;
	Element** elements;
	integer* powsinterval;
	integer numoftype;
	integer numoftotal;

	// Rprintf("Checkpoint 2\n");
	ParseManiDefn(maniDefn, manifolds, elements, powsinterval, numoftype, numoftotal);

	// Rprintf("Checkpoint 3\n");
	ProductManifold domain(manifolds, numoftype, powsinterval, numoftotal);

	// Rprintf("Checkpoint 4\n");
	bool isCheckManiParams = Rcpp::as<bool>(maniParams["IsCheckParams"]);
	if (isCheckManiParams) {
		domain.CheckParams();
	}

	// Rprintf("Checkpoint 5\n");
	domain.SetHasHHR(hasHHR);
   
	// Rprintf("Checkpoint 6\n");
	// Initial iterate
	// TBD: Maybe an ARMA matrix isn't quite general enough anymore??
	initialX = new ProductElement(elements, numoftotal, powsinterval, numoftype);
	if (initX.n_rows == 0 || initX.n_cols == 0) {
		// Rprintf("Using a random starting point\n");
		initialX->RandInManifold();
	} else {
		// Rprintf("Using the given starting point\n");
		CopyFrom(initialX, initX);
	}

	// Rprintf("Checkpoint 7\n");
	// Initial H
	// TBD: What should be the dimension?
	LinearOPE* linearOPE = nullptr;
	/*
	if (initH.n_rows > 0 && initH.n_cols > 0) {
		linearOPE = new LinearOPE(n);
		CopyFrom(linearOPE, initH);
	}
	*/

	// Rprintf("Checkpoint 8\n");
	// Set up the problem
	prob.SetDomain(&domain);

	// Rprintf("Checkpoint 9\n");
	// Set up the solver
	PARAMSMAP solver_params;
	Rcpp::StringVector keys(solverParams.names());
	for (integer i = 0; i < solverParams.size(); i++) {
		const std::string& key = Rcpp::as<std::string>(keys(i));
		double val = Rcpp::as<double>(solverParams[key]);
		solver_params[key] = val;
	}

	// AMR: Get the solver here
	// Rprintf("Checkpoint 10\n");
	Solvers* solver = SolverFactory::GetSolver(method, &prob, initialX, linearOPE);
	solver->SetParams(solver_params);

	/*
	RMEX::isstopped = mexProblem::GetFieldbyName(solverParams, 0, "IsStopped");
	if (RMEX::isstopped != nullptr)
	{
		solver->StopPtr = &RMEX::mexInnerStop;
	}

	RMEX::LinesearchInput = mexProblem::GetFieldbyName(solverParams, 0, "LinesearchInput");
	if (RMEX::LinesearchInput != nullptr)
	{
		SolversLS *solverLS = dynamic_cast<SolversLS *> (solver);
		if (solverLS != nullptr) {
			solverLS->LinesearchInput = &RMEX::mexLinesearchInput;
		}
	}
	*/

	// Rprintf("Checkpoint 11\n");
	bool isCheckSolverParams = Rcpp::as<bool>(solverParams["IsCheckParams"]);
	if (isCheckSolverParams) {
		solver->CheckParams();
	}
	/*
	mxArray* tmp = mexProblem::GetFieldbyName(solverParams, 0, "IsCheckParams");
	if (tmp != nullptr)
	{
		if (fabs(mxGetScalar(tmp)) > std::numeric_limits<double>::epsilon()) // if the value is nonzero
		{
			solver->CheckParams();
		}
	}
	*/

	// Rprintf("Checkpoint 12\n"); fflush(stdout);
	// Rprintf("Address of solver is %p\n", solver);
	solver->Run();

	// Rprintf("Checkpoint 13\n"); fflush(stdout);
	// integer len = solver->GetXopt()->Getlength();
	const arma::vec& Xopt = ToArmaVec(solver->GetXopt());

	integer lenSeries = solver->GetlengthSeries();
	Rcpp::NumericVector funSeries(lenSeries);
	Rcpp::NumericVector gradSeries(lenSeries);
	Rcpp::NumericVector timeSeries(lenSeries);
	for (integer i = 0; i < lenSeries; i++) {
		funSeries[i] = solver->GetfunSeries()[i];
		gradSeries[i] = solver->GetgradSeries()[i];
		timeSeries[i] = solver->GettimeSeries()[i];
	}

	// Rprintf("Checkpoint 14\n");
	Rcpp::List ret = Rcpp::List::create(Rcpp::Named("xopt", Xopt),
		Rcpp::Named("fval", solver->Getfinalfun()),
		Rcpp::Named("normgf", solver->Getnormgf()),
		Rcpp::Named("normgfgf0", solver->Getnormgfgf0()),
		Rcpp::Named("iter", solver->GetIter()),
		Rcpp::Named("num.obj.eval", solver->Getnf()),
		Rcpp::Named("num.grad.eval", solver->Getng()),
		Rcpp::Named("nR", solver->GetnR()),
		Rcpp::Named("nV", solver->GetnV()),
		Rcpp::Named("nVp", solver->GetnVp()),
		Rcpp::Named("nH", solver->GetnH()),
		Rcpp::Named("elapsed", solver->GetComTime()),
		Rcpp::Named("funSeries", funSeries),
		Rcpp::Named("gradSeries", gradSeries),
		Rcpp::Named("timeSeries", timeSeries)
	);

	// Rprintf("Checkpoint 15\n");
	bool isCheckGradHess = Rcpp::as<bool>(solverParams["IsCheckGradHess"]);

	/*
	tmp = mexProblem::GetFieldbyName(solverParams, 0, "IsCheckGradHess");
	if (tmp != nullptr)
	{
		if (fabs(mxGetScalar(tmp)) > std::numeric_limits<double>::epsilon()) // if the value is nonzero
		{
			prob.CheckGradHessian(initialX);

			// Check gradient and Hessian
			const Variable *xopt = solver->GetXopt();
			Variable *xoptcopy = xopt->ConstructEmpty();
			xopt->CopyTo(xoptcopy);
			xoptcopy->RemoveAllFromTempData();
			prob.CheckGradHessian(xoptcopy);
		}
	}
	*/

	// Rprintf("Checkpoint 16\n");
	delete solver;
	delete initialX;
	for (integer i = 0; i < numoftype; i++)
	{
		delete manifolds[i];
		delete elements[i];
	}
	delete[] manifolds;
	delete[] elements;
	delete[] powsinterval;

	return ret;
}

void ParseManiDefn(const Rcpp::List& maniDefn, Manifold**& manifolds, Element**& elements,
	integer*& powsinterval, integer& numoftype, integer& numoftotal)
{
	// Rprintf("Checkpoint 2.1\n");
	numoftype = maniDefn.size();
	powsinterval = new integer[numoftype + 1];
	manifolds = new Manifold*[numoftype];

	// Rprintf("Checkpoint 2.2\n");
	powsinterval[0] = 0;
	for (integer i = 0; i < numoftype; i++) {
		const Rcpp::List& mani = maniDefn[i];
		powsinterval[i+1] = powsinterval[i] + Rcpp::as<int>(mani["numofmani"]);
	}

	// Rprintf("Checkpoint 2.3\n");
	numoftotal = powsinterval[numoftype];
	elements = new Element*[numoftotal];

	// Rprintf("Checkpoint 2.4\n");
	PARAMSMAP params;
	for (integer i = 0; i < numoftype; i++)
	{
		// Rprintf("Checkpoint 2.5\n");
		const Rcpp::List& mani = maniDefn[i];

		// Rprintf("Checkpoint 2.6\n");
		// Rprintf("Checkpoint 2.6.1\n");
		const std::string& name = Rcpp::as<std::string>(mani["name"]);
		// Rprintf("Checkpoint 2.6.2\n");
		integer n = Rcpp::as<int>(mani["n"]);
		// Rprintf("Checkpoint 2.6.3\n");
		integer m = Rcpp::as<int>(mani["m"]);
		// Rprintf("Checkpoint 2.6.4\n");
		integer p = Rcpp::as<int>(mani["p"]);
		// Rprintf("Checkpoint 2.6.5\n");
		params[static_cast<std::string> ("ParamSet")] = mani["ParamSet"];

		// Rprintf("Checkpoint 2.7\n");
		manifolds[i] = ManifoldFactory::GetManifold(name, n, m, p);
		manifolds[i]->SetParams(params);

		// Rprintf("Checkpoint 2.8\n");
		for (integer j = powsinterval[i]; j < powsinterval[i + 1]; j++) {
			elements[j] = VariableFactory::GetVariable(name, n, m, p);
		}

		// Rprintf("Checkpoint 2.9\n");
		if (manifolds[i] == nullptr || elements[i] == nullptr) {
			throw std::range_error("Could not construct manifold, Please check your definition");
		}
	}
}

/*
namespace RMEX
{
	mxArray *isstopped = nullptr;
	//This function defines the stopping criterion that may be used in the C++ solver
	bool mexInnerStop(Variable *x, Vector *gf, double f, double ngf, double ngf0)
	{
		mxArray *Xmx, *gfmx, *fmx, *ngfmx, *ngf0mx;
		mexProblem::ObtainMxArrayFromElement(Xmx, x);
		mexProblem::ObtainMxArrayFromElement(gfmx, gf);
		fmx = mxCreateDoubleScalar(f);
		ngfmx = mxCreateDoubleScalar(ngf);
		ngf0mx = mxCreateDoubleScalar(ngf0);

		mxArray *lhs[1], *rhs[6];
		rhs[0] = const_cast<mxArray *> (isstopped);
		rhs[1] = const_cast<mxArray *> (Xmx);
		rhs[2] = const_cast<mxArray *> (gfmx);
		rhs[3] = const_cast<mxArray *> (fmx);
		rhs[4] = const_cast<mxArray *> (ngfmx);
		rhs[5] = const_cast<mxArray *> (ngf0mx);
		mexCallMATLAB(1, lhs, 6, rhs, "feval");
		double result = mxGetScalar(lhs[0]);
		mxDestroyArray(Xmx);
		mxDestroyArray(gfmx);
		mxDestroyArray(fmx);
		mxDestroyArray(ngfmx);
		mxDestroyArray(ngf0mx);
		mxDestroyArray(lhs[0]);
		return (result != 0);
	};

	mxArray *LinesearchInput = nullptr;

	// This function defines the line search algorithm that may be used in the C++ solver
	double mexLinesearchInput(Variable *x1, Vector *eta1, double initialstepsize, double initialslope)
	{
		mxArray *Xmx, *eta1mx, *tmx, *smx;
		mexProblem::ObtainMxArrayFromElement(Xmx, x1);
		mexProblem::ObtainMxArrayFromElement(eta1mx, eta1);
		tmx = mxCreateDoubleScalar(initialstepsize);
		smx = mxCreateDoubleScalar(initialslope);

		mxArray *lhs[1], *rhs[5];
		rhs[0] = const_cast<mxArray *> (LinesearchInput);
		rhs[1] = const_cast<mxArray *> (Xmx);
		rhs[2] = const_cast<mxArray *> (eta1mx);
		rhs[3] = const_cast<mxArray *> (tmx);
		rhs[4] = const_cast<mxArray *> (smx);
		mexCallMATLAB(1, lhs, 5, rhs, "feval");
		double result = mxGetScalar(lhs[0]);
		mxDestroyArray(Xmx);
	 	mxDestroyArray(eta1mx);
		mxDestroyArray(tmx);
		mxDestroyArray(smx);
		mxDestroyArray(lhs[0]);
		return result;
	}
};
*/
