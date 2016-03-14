#ifndef UTIL_H
#define UTIL_H

// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
#include "Manifolds/SmartSpace.h"
#include "def.h"

using namespace arma; 
// using namespace Rcpp;
using namespace ROPTLIB;

void CopyFrom(SmartSpace* s, const arma::mat& x);
void CopyFrom(arma::mat& x, const SmartSpace* s);

#endif
