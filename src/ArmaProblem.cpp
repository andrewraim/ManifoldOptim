#include "ArmaProblem.h"

ArmaProblem::ArmaProblem()
: Problem()
{
}

double ArmaProblem::f(Variable *x) const
{
	size_t nn = x->Getlength();
	arma::vec X(nn);
	CopyFrom(X, x);
	return f(X);
}

void ArmaProblem::EucGrad(Variable *x, Vector *egf) const
{
	size_t nn = x->Getlength();
	arma::vec X(nn);
	CopyFrom(X, x);

	arma::mat G = EucGrad(X);
	CopyFrom(egf, G);
}

