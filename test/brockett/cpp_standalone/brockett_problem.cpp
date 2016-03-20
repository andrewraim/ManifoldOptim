//[[Rcpp::depends(RcppArmadillo,roptlib)]]
#include <RcppArmadillo.h>
#include <roptlib.h>

using namespace Rcpp;
using namespace ROPTLIB;
using namespace arma;

class BrockettProblem : public Problem
{
public:
	BrockettProblem(const arma::mat& B, const arma::mat& D)
	: _B(B), _D(D), _n(_B.n_rows), _p(_D.n_rows)
	{
		arma::mat X(_n, _p);
		_X = X;
	}

	virtual ~BrockettProblem() { }

	double f(Variable* x) const
	{
		ToArmaMat(x);
		return objFun(_X);
	}

	void EucGrad(Variable* x, Vector* egf) const
	{
		ToArmaMat(x);
		const arma::mat& G = gradFun(_X);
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
	mutable arma::mat _X;
	arma::mat _B;
	arma::mat _D;
	integer _n;
	integer _p;

	void ToArmaMat(Variable* x) const
	{
		const double* xptr = x->ObtainReadData();
		for (int i = 0; i < _n; i++) {
			for (int j = 0; j < _p; j++) {
				_X(i,j) = xptr[i + j*_n];
			}
		}
	}
};

RCPP_MODULE(Brockett_module) {
	class_<BrockettProblem>("BrockettProblem")
	.constructor<mat,mat>()
	.method("objFun", &BrockettProblem::objFun)
	.method("gradFun", &BrockettProblem::gradFun)
	.method("GetB", &BrockettProblem::GetB)
	.method("GetD", &BrockettProblem::GetD)
	//.method("EucHessianEta", &BrockettProblem::EucHessianEta)
	;
}

