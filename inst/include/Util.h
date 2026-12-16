#ifndef MANIFOLD_OPTIM_UTIL_H
#define MANIFOLD_OPTIM_UTIL_H

#include "ROPTLIB.h"
// #include "SmartSpace.h"
// #include "ProductElement.h"
// #include "def.h"
#include "ManifoldOptimException.h"
#include <RcppArmadillo.h>

void CopyFrom(ROPTLIB::SmartSpace* s, const arma::mat& x);
arma::vec ToArmaVec(const ROPTLIB::SmartSpace* s);
arma::mat ToArmaMat(const ROPTLIB::SmartSpace* s);
arma::mat ToArmaMat(const ROPTLIB::ProductElement* s);

void CopyFrom(ROPTLIB::SmartSpace* s, const Rcpp::NumericMatrix& x);
void CopyFrom(Rcpp::NumericMatrix& x, const ROPTLIB::SmartSpace* s);

void CopyFrom(ROPTLIB::SmartSpace* s, const Rcpp::NumericVector& x);
Rcpp::NumericVector ToNumericVector(const ROPTLIB::SmartSpace* s);

Rcpp::List ExtractElements(const ROPTLIB::SmartSpace* s);
Rcpp::List ExtractElements(const ROPTLIB::ProductElement* s);

#endif
