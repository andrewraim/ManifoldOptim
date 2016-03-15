#include <RcppArmadillo.h>
#include "RProblem.h"

RCPP_MODULE(roptlib_module) {
	class_<RProblem>("RProblem")
	.constructor<Function,Function>()
	.field_readonly("objRFun", &RProblem::_objRFun)
	.field_readonly("gradRFun", &RProblem::_gradRFun)
	;

    class_<ArmaProblemBrockett>("ArmaProblemBrockett")
    .constructor<mat,mat>()
    .method("f", &ArmaProblemBrockett::f)
    .method("EucGrad", &ArmaProblemBrockett::EucGrad)
    ;
}

