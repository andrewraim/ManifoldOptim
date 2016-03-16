#include "ManifoldOptimProblem.h"

// Calculate a numerical approximation to the Jacobian (Euclidean Gradient)
// Reference:
// www.maths.lth.se/na/courses/FMN081/FMN081-06/lecture7.pdf
//
// function [J]=jacobian(func,x)
//   % computes the Jacobian of a function
//   n=length(x);
// fx=feval(func,x);
// eps=1.e-8; % could be made better
//		 xperturb=x;
// for i=1:n
//	      xperturb(i)=xperturb(i)+eps;
// J(:,i)=(feval(func,xperturb)-fx)/eps;
// xperturb(i)=x(i);
// end;

void ManifoldOptimProblem::EucGrad(Variable* x, Vector* egf) const
{
	double fx = f(x);
	integer nn = x->Getlength();
	Variable* x_eps = x->ConstructEmpty();

	const double* x_ptr = x->ObtainReadData();
	double* x_eps_ptr = x_eps->ObtainWriteEntireData();
	double* egf_ptr = egf->ObtainWriteEntireData();

	for (size_t i = 0; i < nn; ++i) {
		x_eps_ptr[i] = x_ptr[i];
	}

	for (size_t i = 0; i < nn; ++i) {
		x_eps_ptr[i] += _eps;
		double fp = f(x_eps);
		egf_ptr[i] = (fp - fx) / _eps;
		x_eps_ptr[i] = x_ptr[i];
	}

	delete x_eps;
}


// TBD: Haven't worked out Problem form of Hessian yet

// Calculate a numerical approximation to the Hessian
// Reference:
// http://objectmix.com/fortran/730003-how-calculate-hessian-matrix.html
/*
arma::mat ManifoldOptimProble::NumericalHess(const arma::vec& X, double eps = 1e-8) const
{
	arma::mat H = X;
	arma::mat Jx = NumericalGrad(X);
	arma::mat xperturbed = X;

	for (size_t r = 0; r < X.n_rows; ++r) {
		for (size_t c = 0; c < X.n_cols; ++c) {
			xperturbed(r,c) = xperturbed(r,c) + eps;
			arma::mat Jp = NumericalGrad(xperturbed);
			H(r,c) = (Jp(r,c) - Jx(r,c)) / eps;
			xperturbed(r,c) = X(r,c);
		}
	}

	return H;
}
*/
