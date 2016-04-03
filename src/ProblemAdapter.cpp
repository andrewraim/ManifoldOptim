#include "ProblemAdapter.h"

using namespace Rcpp;
using namespace ROPTLIB;
using namespace arma;


ProblemAdapter::ProblemAdapter(VectorManifoldOptimProblem* up)
: _upVec(up), _upMat(NULL), _useMatrix(false)
{
}
 
ProblemAdapter::ProblemAdapter(MatrixManifoldOptimProblem* up)
: _upVec(NULL), _upMat(up), _useMatrix(true)
{
} 

ProblemAdapter::~ProblemAdapter(){}

double ProblemAdapter::f(Variable* x) const
{
	if (_useMatrix) {
		const arma::mat& X = ToArmaMat(x);
		return _upMat->objFun(X);
	} else {
		const arma::vec& X = ToArmaVec(x);
		return _upVec->objFun(X);
	}
}

void ProblemAdapter::EucGrad(Variable* x, Vector* egf) const
{
	if (_useMatrix) {
		if (_upMat->UseNumericalGrad()) {
			NumericalEucGrad(x, egf);
		}

		arma::mat X = ToArmaMat(x);
		const arma::mat& G = _upMat->gradFun(X);
		CopyFrom(egf, G);
	} else {
		if (_upVec->UseNumericalGrad()) {
			NumericalEucGrad(x, egf);
		}

		arma::vec X = ToArmaVec(x);
		const arma::mat& G = _upVec->gradFun(X);
		CopyFrom(egf, G);
	}
}

// // When using ManifoldOptim, x is an element from a product manifold.
// // For this problem, it only has a single element.
// void ProblemAdapter::ToArmaMat(Variable* x) const
// {
//	 const double* sptr = x->ObtainReadData();

//	 size_t n = up->getN(); 
//	 size_t p = up->getP(); 

//	 _X.resize(n,p);

//	 for (int i = 0; i < n; i++) {
//		 for (int j = 0; j < p; j++) {
//			 _X(i,j) = sptr[i + j*n];
//		 }
//	 }
// }


// Calculate a numerical approximation to the Jacobian (Euclidean Gradient)
// Reference:
// www.maths.lth.se/na/courses/FMN081/FMN081-06/lecture7.pdf
//
// function [J]=jacobian(func,x)
//	 % computes the Jacobian of a function
//	 n=length(x);
// fx=feval(func,x);
// eps=1.e-8; % could be made better
//		 xperturb=x;
// for i=1:n
//				xperturb(i)=xperturb(i)+eps;
// J(:,i)=(feval(func,xperturb)-fx)/eps;
// xperturb(i)=x(i);
// end;

void ProblemAdapter::NumericalEucGrad(Variable* x, Vector* egf) const
{
	double _eps = 1e-12;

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
arma::mat ProblemAdapter::NumericalHess(const arma::vec& X, double eps = 1e-8) const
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
