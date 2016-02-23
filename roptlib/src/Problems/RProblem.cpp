/**
 * Date Created: 12/2/15
 * Description:
 * This is an interface to the roptlib software from R
 */
#include "RProblem.h"

/*Define the namespace*/
namespace ROPTLIB{

// NOTE: Variable is a typedefed Element

RProblem::RProblem(objFuncPtr objfun, gradFuncPtr grad){
  this->objfun = objfun;
  this->grad = grad;
}

double RProblem::f(Variable *x) const
{

  // access memory where matrices are stored  
  const double *xx_d = x->ObtainReadData();

  // access the size of this matrix (n by p)
  //(x->Getls() != 2 ? exit(0) : cout << "2D" << endl);

  size_t n = x->Getsize()[0];
  size_t p = x->Getsize()[1];

  arma::mat X(n,p);

  for(integer i = 0; i < n; ++i)
    for(integer j = 0; j < p; ++j)
      X(i,j) = xx_d[COLM(i, j, n)];

  double obj_val = objfun(X);

  return obj_val;

}

void RProblem::EucGrad(Variable *x, Vector *egf) const
{

  // access memory where matrices are stored
  const double *xx_d = x->ObtainReadData();
  double *egf_d = egf->ObtainWriteEntireData();

  // access the size of this matrix (n by p)
  //(x->Getls() != 2 ? exit(0) : cout << "2D" << endl);

  size_t n = x->Getsize()[0];
  size_t p = x->Getsize()[1];

  arma::mat X(n,p);

  for(integer i = 0; i < n; ++i)
    for(integer j = 0; j < p; ++j)
      X(i,j) = xx_d[COLM(i, j, n)];

  arma::mat grad_arma = grad(X);

  // convert back to an roptlib variable
  StieVariable grad_ropt(grad_arma.n_rows, grad_arma.n_cols);
  double *grad_ropt_ptr = grad_ropt.ObtainWriteEntireData();

  for(integer i = 0; i < grad_arma.n_rows; ++i)
    for(integer j = 0; j < grad_arma.n_cols; ++j)
      grad_ropt_ptr[COLM(i, j, grad_arma.n_rows)] = grad_arma(i,j);

  grad_ropt.CopyTo(egf);

};

}
