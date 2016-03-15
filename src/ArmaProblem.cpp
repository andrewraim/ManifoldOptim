/**
 * Date Created: 12/2/15
 * Description:
 * This is an interface to the roptlib software from R
 */
#include "ArmaProblem.h"

/* 
ArmaProblem::ArmaProblem(objFuncPtr objfun, gradFuncPtr grad, int manifold_type){
	this->objfun = objfun;
	this->grad = grad;
	this->manifold_type = manifold_type;
}
*/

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

