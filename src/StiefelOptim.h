#ifndef STIEFEL_OPTIM_H
#define STIEFEL_OPTIM_H

// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
#include "SolverFactory.h"
#include "StieVector.h"
#include "StieVariable.h"
#include "Stiefel.h"
#include "Util.h"
#include "def.h"

using namespace arma; 
using namespace Rcpp;
using namespace ROPTLIB;

/**
 * Optimization over Stiefel manifolds
 */
// [[Rcpp::export]]
Rcpp::List stiefel_optim(const arma::mat& initX, const arma::mat& initH,
	Problem& prob, const Rcpp::StringVector& solverKeys,
	const Rcpp::NumericVector& solverVals, int method, bool verbose);

#endif
