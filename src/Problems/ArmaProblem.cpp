/**
 * Date Created: 12/2/15
 * Description:
 * This is an interface to the roptlib software from R
 */
#include "ArmaProblem.h"

namespace ROPTLIB{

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

	// access memory where matrices are stored	
	const double *xx_d = x->ObtainReadData();

	// access the size of this matrix (n by p)
	//(x->Getls() != 2 ? exit(0) : cout << "2D" << endl);

	size_t n = x->Getsize()[0];
	size_t p = x->Getsize()[1];
	arma::mat X(n,p);

	for(integer i = 0; i < n; ++i) {
		for(integer j = 0; j < p; ++j) {
			X(i,j) = xx_d[COLM(i, j, n)];
		}
	}

	return f(X);
}

void ArmaProblem::EucGrad(Variable *x, Vector *egf) const
{
	// access memory where matrices are stored
	const double *xx_d = x->ObtainReadData();
	double *egf_d = egf->ObtainWriteEntireData();

	// access the size of this matrix (n by p)
	//(x->Getls() != 2 ? exit(0) : cout << "2D" << endl);

	size_t n = x->Getsize()[0];
	size_t p = x->Getsize()[1];

	arma::mat X(n,p);
	for(integer i = 0; i < n; ++i) {
		for(integer j = 0; j < p; ++j) {
			X(i,j) = xx_d[COLM(i, j, n)];
		}
	}

	arma::mat G = EucGrad(X);

	// convert back to an roptlib variable
	//StieVariable grad_ropt(grad_arma.n_rows, grad_arma.n_cols);
	//grad_ropt.ObtainWriteEntireData();

	// Variable* grad_ropt_ptr = x->ConstructEmpty();
	for (integer i = 0; i < G.n_rows; ++i) {
		for (integer j = 0; j < G.n_cols; ++j) {
			// grad_ropt_ptr[COLM(i, j, G.n_rows)] = G(i,j);
			egf_d[COLM(i, j, G.n_rows)] = G(i,j);
		}
	}
	// grad_ropt_ptr->CopyTo(egf);
	// delete grad_ropt_ptr;
}

};

