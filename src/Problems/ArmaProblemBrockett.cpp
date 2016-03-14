//#ifndef ARMA_PROBLEM_BROCKETT_H
//#define ARMA_PROBLEM_BROCKETT_H

#include <RcppArmadillo.h>
#include "ArmaProblem.h"
//#include "SharedSpace.h"
//#include "def.h"
//#include "MyMatrix.h"

using namespace Rcpp;
using namespace ROPTLIB;
using namespace arma;

namespace ROPTLIB
{
	class ArmaProblemBrockett : public ArmaProblem
	{
	public:
		ArmaProblemBrockett(const arma::mat& B, const arma::mat& D)
		: _B(B), _D(D)
		{ }

		virtual ~ArmaProblemBrockett() { }

		double f(const arma::mat& X) const
		{
			return arma::trace(X.t() * _B * X * _D);
		}

		arma::mat EucGrad(const arma::mat& X) const
		{
			return 2 * _B * X * _D;
		}

	private:
		arma::mat _B;
		arma::mat _D;
	};
};

RCPP_MODULE(Brockett_module) {
	class_<ArmaProblemBrockett>("ArmaProblemBrockett")
	.constructor<mat,mat>()
	//.field("B", &ArmaProblemBrockett::B )
	//.field("D", &ArmaProblemBrockett::D)
	.method("f", &ArmaProblemBrockett::f)
	.method("EucGrad", &ArmaProblemBrockett::EucGrad)
	//.method("EucHessianEta", &ArmaProblemBrockett::EucHessianEta)
	;
}

//#endif
