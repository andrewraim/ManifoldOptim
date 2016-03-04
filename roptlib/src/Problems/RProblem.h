/**
 * Date Created: 12/2/15
 * Description:
 * This is an interface to the roptlib software from R
 */
#ifndef RPROBLEM_H
#define RPROBLEM_H

// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
#include "Problem.h"
#include "StieVariable.h"
#include "GrassVariable.h"
#include "SPDVariable.h"
#include <cstring>
#include <def.h>
#include <assert.h>
#include <iostream>

// used for passing C++ functions from R as objective functions and 
// gradient functions
typedef arma::mat (*gradFuncPtr)(const arma::mat& x);
typedef double (*objFuncPtr)(const arma::mat& x);

/*Define the namespace*/
namespace ROPTLIB{

/**
 * RProblem
 */
class RProblem : public Problem {

 public:
//  RProblem(){}
  RProblem(objFuncPtr objfun, gradFuncPtr grad, int manifold_type);
  
//  virtual ~RProblem(){}
  
  virtual double f(Variable *x) const;
  //  virtual void Grad(Variable *x, Vector *gf) const;
  virtual void EucGrad(Variable *x, Vector *egf) const;

 private:
  objFuncPtr objfun;
  gradFuncPtr grad;
  int manifold_type;
};
}

#endif // end of RPROBLEM_H
