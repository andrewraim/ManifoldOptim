#ifndef PROBLEM_ADAPTER_H
#define PROBLEM_ADAPTER_H

#include <RcppArmadillo.h>
#include <iostream>
#include "Problem.h"
#include "Util.h"
#include "ManifoldOptimProblem.h"

class ProblemAdapter : public Problem
{
public:
	ProblemAdapter(ManifoldOptimProblem* up);
	virtual ~ProblemAdapter();

	double f(Variable* x) const;
	void EucGrad(Variable* x, Vector* egf) const;
	void EucHessianEta(Variable *x, Vector *etax, Vector *exix) const;
	bool UseNumericalGrad() const;
	bool UseNumericalHessEta() const;
	void SetEpsNumericalGrad(double eps);
	void SetEpsNumericalHessEta(double eps);

private:
	void NumericalEucGrad(Variable* x, Vector* egf) const;
	void NumericalEucHessianEta(Variable *x, Vector *etax, Vector *exix) const;

	mutable ManifoldOptimProblem* m_up;
	double m_EpsNumericalGrad;
	double m_EpsNumericalHessEta;
};

#endif
