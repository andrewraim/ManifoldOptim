//#ifndef ARMA_PROBLEM_BROCKETT_H
//#define ARMA_PROBLEM_BROCKETT_H

#include <RcppArmadillo.h>
#include "Problems/Problem.h"
#include "Util.h"

using namespace Rcpp;
using namespace ROPTLIB;
using namespace arma;

class BrockettProblem : public Problem
{
public:
	BrockettProblem(const arma::mat& B, const arma::mat& D)
	: _B(B), _D(D), _n(_B.n_rows), _p(_D.n_rows)
	{ }

	virtual ~BrockettProblem() { }

	double f(Variable* x) const
	{
		const arma::mat& X = this->ToArmaMat(x);
		return objFun(X);
	}

	void EucGrad(Variable* x, Vector* egf) const
	{
		const arma::mat& X = this->ToArmaMat(x);
		const arma::mat& G = gradFun(X);
		CopyFrom(egf, G);
	}

	double objFun(const arma::mat& X) const
	{
		return arma::trace(X.t() * _B * X * _D);
	}

	arma::mat gradFun(const arma::mat& X) const
	{
		return 2 * _B * X * _D;
	}

	const arma::mat& GetB() const
	{
		return _B;
	}

	const arma::mat& GetD() const
	{
		return _D;
	}

private:
	arma::mat _B;
	arma::mat _D;
	integer _n;
	integer _p;

	// When using ManifoldOptim, x is an element from a product manifold.
	// For this problem, it only has a single element.
	arma::mat ToArmaMat(Variable* x) const
	{
		const arma::vec& v = ToArmaVec(x);
		arma::mat X(_n, _p);
		for (int i = 0; i < _n; i++) {
			for (int j = 0; j < _p; j++) {
				X(i,j) = v(i + j*_n);
			}
		}

		return X;
	}
};

RCPP_MODULE(Brockett_module) {
	class_<BrockettProblem>("BrockettProblem")
	.constructor<mat,mat>()
	//.field("B", &BrockettProblem::B )
	//.field("D", &BrockettProblem::D)
	.method("objFun", &BrockettProblem::objFun)
	.method("gradFun", &BrockettProblem::gradFun)
	.method("GetB", &BrockettProblem::GetB)
	.method("GetD", &BrockettProblem::GetD)
	//.method("EucHessianEta", &BrockettProblem::EucHessianEta)
	;
}

//#endif
