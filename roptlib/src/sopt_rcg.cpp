// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>

#include "Problems/RProblem.h"
#include "StieVector.h"
#include "StieVariable.h"
#include "Stiefel.h"
#include "RCG.h"
#include "def.h"

using namespace arma; 
using namespace Rcpp;
using namespace ROPTLIB;

/**
 * Optimization over Stiefel manifolds with User supplied 
 * initial matrix, objective function, and gradient function
 */
// [[Rcpp::export]]
arma::mat sopt_rcg(arma::mat& initX, SEXP sexpobjfun, SEXP sexpgrad){

	// obtain the passed objective function
	XPtr<objFuncPtr> xpobjfun(sexpobjfun);
	objFuncPtr objfun = *xpobjfun;

	// obtain the passed gradient function
	XPtr<gradFuncPtr> xpgrad(sexpgrad);
	gradFuncPtr grad = *xpgrad;

	size_t n = initX.n_rows;
	size_t p = initX.n_cols;

	// initialize
	StieVariable StieX(n, p);
	double *StieXptr = StieX.ObtainWriteEntireData();

	for(integer i = 0; i < n; ++i) {
		for(integer j = 0; j < p; ++j) {
			StieXptr[COLM(i, j, n)] = initX(i,j);
		}
	}

	// Define the manifold
	Stiefel Domain(n, p);

	// Define the problem
	RProblem Prob(objfun, grad, 0);
	Prob.SetDomain(&Domain);

	Domain.CheckParams();

	// Run the optimization algorithm
	// (Riemannian trust-region symmetric rank-one update)
	RCG solver(&Prob, &StieX);
	//solver.DEBUG = FINALRESULT;
	solver.CheckParams();
	solver.Run();

	// return the result
	const Variable *xopt = solver.GetXopt();
	const double *xoptptr = xopt->ObtainReadData();

	arma::mat result(n, p);

	for(integer i = 0; i < n; ++i) {
		for(integer j = 0; j < p; ++j) {
			result(i, j) = xoptptr[COLM(i, j, n)];
		}
	}

	return result;
}

