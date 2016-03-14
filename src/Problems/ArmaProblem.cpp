/**
 * Date Created: 12/2/15
 * Description:
 * This is an interface to the roptlib software from R
 */
#include "ArmaProblem.h"

namespace ROPTLIB
{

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
	// Convert x to an arma::mat
	size_t n = x->Getsize()[0];
	size_t p = x->Getsize()[1];
	arma::mat X(n,p);

	//const double *xx_d = x->ObtainReadData();
	//for (integer i = 0; i < n; ++i) {
	//	for (integer j = 0; j < p; ++j) {
	//		X(i,j) = xx_d[COLM(i, j, n)];
	//	}
	//}

	CopyFrom(X, x);

	return f(X);
}

void ArmaProblem::EucGrad(Variable *x, Vector *egf) const
{
	// access memory where matrices are stored

	// access the size of this matrix (n by p)
	//(x->Getls() != 2 ? exit(0) : cout << "2D" << endl);

	size_t n = x->Getsize()[0];
	size_t p = x->Getsize()[1];

	arma::mat X(n,p);
	//const double *xx_d = x->ObtainReadData();
	//for (integer i = 0; i < n; ++i) {
	//	for (integer j = 0; j < p; ++j) {
	//		X(i,j) = xx_d[COLM(i, j, n)];
	//	}
	//}
	CopyFrom(X, x);

	arma::mat G = EucGrad(X);

	//double *egf_d = egf->ObtainWriteEntireData();
	//for (integer i = 0; i < G.n_rows; ++i) {
	//	for (integer j = 0; j < G.n_cols; ++j) {
	//		egf_d[COLM(i, j, G.n_rows)] = G(i,j);
	//	}
	//}

	CopyFrom(egf, G);
}

};

