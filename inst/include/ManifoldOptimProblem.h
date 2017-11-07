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
	ManifoldOptimProblem()
	: m_epsNumericalGrad(1e-6), m_epsNumericalHessEta(1e-4), m_usedNumericalHessian(false)
	{
	}
	virtual ~ManifoldOptimProblem() {};
	void SetEpsNumericalGrad(double eps);
	void SetEpsNumericalHessEta(double eps);
	bool GetUsedNumericalHessian() const { return m_usedNumericalHessian; };

	virtual double objFun(const arma::vec& x) const = 0;
	virtual arma::vec gradFun(const arma::vec& x) const;
	virtual arma::vec hessEtaFun(const arma::vec& x, const arma::vec& eta) const;

protected:
	double m_epsNumericalGrad;
	double m_epsNumericalHessEta;
	mutable bool m_usedNumericalHessian;
};

#endif

