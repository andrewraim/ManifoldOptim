#ifndef UTIL_H
#define UTIL_H

// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
#include "Manifolds/SmartSpace.h"
#include "Manifolds/ProductElement.h"
#include "def.h"
#include <exception>

using namespace arma; 
using namespace Rcpp;
using namespace ROPTLIB;

void CopyFrom(SmartSpace* s, const arma::mat& x);
// void CopyFrom(arma::mat& x, const SmartSpace* s);
arma::vec ToArmaVec(const SmartSpace* s);
arma::mat ToArmaMat(const SmartSpace* s);
arma::mat ToArmaMat(const ProductElement* s);

void CopyFrom(SmartSpace* s, const NumericMatrix& x);
void CopyFrom(NumericMatrix& x, const SmartSpace* s);

void CopyFrom(SmartSpace* s, const NumericVector& x);
NumericVector ToNumericVector(const SmartSpace* s);

List ExtractElements(const SmartSpace* s);
List ExtractElements(const ProductElement* s);

class ManifoldOptimException : public std::exception
{
public:
	ManifoldOptimException(const std::string& msg)
		: _msg(msg)
	{
	}

	~ManifoldOptimException() throw() {}

	virtual const char* what() const throw()
	{
		return _msg.c_str();
	}

private:
	std::string _msg;
};


#endif
