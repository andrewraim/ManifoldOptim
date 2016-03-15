#include "ManifoldOptim.h"

// void ManifoldOptim(int &nlhs, mxArray ** &plhs, int &nrhs, const mxArray ** &prhs)
Rcpp::List ManifoldOptim(const arma::mat& initX, const arma::mat& initH,
	Problem& prob, 
	const Rcpp::List& maniDefn,
	const Rcpp::List& maniParams,
	const Rcpp::List& solverParams,
	int method, 
	bool hasHHR, bool verbose)
{
	// Obtain manifold and iterate structure
	Manifold** manifolds;
	Variable* initialX;
	Element** elements;
	integer* powsinterval;
	integer numoftype;
	integer numoftotal;

	ParseManiDefn(maniDefn, manifolds, elements, powsinterval, numoftype, numoftotal);

	ProductManifold domain(manifolds, numoftype, powsinterval, numoftotal);

	bool isCheckManiParams = Rcpp::as<bool>(maniParams["IsCheckParams"]);
	if (isCheckManiParams) {
		domain.CheckParams();
	}

	domain.SetHasHHR(hasHHR);
   
	// Initial iterate
	// TBD: Maybe an ARMA matrix isn't quite general enough for every problem??
	initialX = new ProductElement(elements, numoftotal, powsinterval, numoftype);
	if (initX.n_rows == 0 || initX.n_cols == 0) {
		initialX->RandInManifold();
	} else {
		CopyFrom(initialX, initX);
	}

	// Initial H
	// TBD: What should be the dimension?
	LinearOPE* linearOPE = nullptr;
	/*
	if (initH.n_rows > 0 && initH.n_cols > 0) {
		linearOPE = new LinearOPE(n);
		CopyFrom(linearOPE, initH);
	}
	*/

	// Set up the problem
	prob.SetDomain(&domain);

	// Set up the solver
	PARAMSMAP solver_params;
	//for (integer i = 0; i < solverParams.size(); i++) {
	//	const std::string& key = Rcpp::as<std::string>(solverParams.names()[i]);
	//	double val = Rcpp::as<double>(solverParams[key]);
	//	solver_params[key] = val;
	//}
	for (Rcpp::List::const_iterator itr = solverParams.begin(); itr != solverParams.end(); ++itr) {
		const std::string& key = Rcpp::as<std::string>(*itr);
		double val = Rcpp::as<double>(solverParams[key]);
		solver_params[key] = val;
	}

	// AMR: Get the solver here
	SolverType st = static_cast<SolverType>(method);
	Solvers* solver = SolverFactory::GetSolver(st, prob, *initialX, *linearOPE);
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

	bool isCheckSolverParams = solverParams["IsCheckParams"];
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

	solver->Run();

	integer len = solver->GetXopt()->Getlength();
	arma::vec Xopt(len);
	CopyFrom(Xopt, solver->GetXopt());

	Rcpp::NumericVector funSeries;
	Rcpp::NumericVector gradSeries;
	Rcpp::NumericVector timeSeries;
	for (integer i = 0; i < solver->GetlengthSeries(); i++) {
		funSeries[i] = solver->GetfunSeries()[i];
		gradSeries[i] = solver->GetgradSeries()[i];
		timeSeries[i] = solver->GettimeSeries()[i];
	}

	Rcpp::List ret = Rcpp::List::create(Rcpp::Named("X", Xopt),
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

	integer isCheckGradHess = solverParams["IsCheckGradHess"];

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
	numoftype = maniDefn.size();
	powsinterval = new integer[numoftype + 1];
	manifolds = new Manifold*[numoftype];

	powsinterval[0] = 0;
	for (integer i = 0; i < numoftype; i++) {
		powsinterval[i+1] = powsinterval[i] + maniDefn[i]["numofmani"];
	}

	numoftotal = powsinterval[numoftype];
	elements = new Element*[numoftotal];

	PARAMSMAP params;
	for (integer i = 0; i < numoftype; i++)
	{
		const Rcpp::List& mani = maniDefn[i];

		const std::string& name = Rcpp::as<std::string>(mani["name"]);
		integer n = Rcpp::as<int>(mani["n"]);
		integer m = Rcpp::as<int>(mani["m"]);
		integer p = Rcpp::as<int>(mani["p"]);
		params[static_cast<std::string> ("ParamSet")] = mani["ParamSet"];

		manifolds[i] = ManifoldFactory::GetManifold(name, n, m, p);
		manifolds[i]->SetParams(params);

		for (integer j = powsinterval[i]; j < powsinterval[i + 1]; j++) {
			elements[j] = VariableFactory::GetVariable(name, n, m, p);
		}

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
