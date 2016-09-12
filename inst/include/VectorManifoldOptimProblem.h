#ifndef VECTOR_MANIFOLD_OPTIM_PROBLEM_H
#define VECTOR_MANIFOLD_OPTIM_PROBLEM_H

#include <RcppArmadillo.h>
#include <cstring>
#include <assert.h>
#include <iostream>
#include "ManifoldOptimProblem.h"

class VectorManifoldOptimProblem : public ManifoldOptimProblem
{
public:
	VectorManifoldOptimProblem(bool useNumericalGrad, bool useNumericalHessEta)
	: ManifoldOptimProblem(useNumericalGrad, useNumericalHessEta)
	{
	}
	virtual ~VectorManifoldOptimProblem() {}

	virtual double objFun(const arma::vec& X) const = 0;

	virtual arma::mat gradFun(const arma::vec& X) const
	{
		std::cout << "gradFun is not implemented" << std::endl << std::flush;
	}

	virtual arma::vec hessEtaFun(const arma::vec& X, const arma::vec& eta) const
	{
		std::cout << "hessEtaFun is not implemented" << std::endl << std::flush;
	}
};

#endif

