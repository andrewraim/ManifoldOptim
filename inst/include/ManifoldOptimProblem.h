#ifndef MANIFOLD_OPTIM_PROBLEM_H
#define MANIFOLD_OPTIM_PROBLEM_H

#include <RcppArmadillo.h>
#include <cstring>
#include <assert.h>
#include <iostream>
#include "ManifoldOptimException.h"

class ManifoldOptimProblem
{

public:
	ManifoldOptimProblem(bool useNumericalGrad, bool useNumericalHessEta)
	: m_useNumericalGrad(useNumericalGrad), m_useNumericalHessEta(useNumericalHessEta)
	{
	}
	virtual ~ManifoldOptimProblem() {};
	bool UseNumericalGrad() const { return m_useNumericalGrad; }
	bool UseNumericalHessEta() const { return m_useNumericalHessEta; }

	virtual double objFun(const arma::vec& x) const = 0;

	virtual arma::mat gradFun(const arma::vec& x) const
	{
		throw ManifoldOptimException("gradFun is not implemented");
	}

	virtual arma::vec hessEtaFun(const arma::vec& x, const arma::vec& eta) const
	{
		throw ManifoldOptimException("hessEtaFun is not implemented");
	}

protected:
	bool m_useNumericalGrad;
	bool m_useNumericalHessEta;
};

#endif

