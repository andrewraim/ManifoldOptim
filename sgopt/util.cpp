// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
#include <iostream>

/**
 * Date Created: 8/30/15
 * Description:
 * These are a set of routines making use of the Armadillo linear algebra package to
 * improve processing speed of optimization over the Grassman and Stiefel manifolds.
 */

using namespace arma;
using namespace Rcpp;

class Util {

public:

  /**
   * Orthogonalization of a matrix
   */
  static arma::mat forthonorm(arma::mat &u){
    //arma::mat v = orth(u);

    size_t n = u.n_rows;
    size_t p = u.n_cols;

    arma::mat v(n,p);
    v = u;

    for(size_t i = 1; i < p; ++i){

      arma::mat tmp = v.cols(0,i-1).t() * v.cols(0,i-1);

      arma::mat coef_proj = (u.col(i).t() * v.cols(0,i-1)) / tmp.diag().t();
 
      v.col(i) = u.col(i) - v.cols(0,i-1) * coef_proj.t();


    }

    // arma::mat id(v.n_rows,1);
    // id.ones();
    
    // arma::mat tmp = v.t() * v;
    // tmp = tmp.diag();
    
    // arma::mat coef_proj = id / sqrt(tmp);
    // return (v.t() * coef_proj).t();
    /*
    std::cout << v.t() * v;
    std::cout << v << endl << endl;
    std::cout << diagmat(v.diag()) << endl;
    */
    return v;
  }

  /**
   * Matrix trace
   */
  static double ftrace(arma::mat &X){
    return trace(X);
  }

  /**
   * Implementation of %^% routine from R
   */
  static arma::mat fpow(arma::mat &X, 
			double p){
    //return pow(X, p);
    
    arma::vec eigval;
    arma::mat eigvec;
    
    eig_sym(eigval, eigvec, X);

    return eigvec * pow(diagmat((eigval + abs(eigval)) / 2), p) * eigvec.t();
  }

  /**
   * Matrix exponential
   */
  static arma::mat fexpmat(arma::mat X){
    return expmat(X);
  }

  /**
   * GetA routine used during Grassman optimization
   */
  static arma::mat fgetA(arma::mat &alpha, 
			 double p, 
			 double d){

    arma::mat A(p,p);
    arma::mat Eij(p,p);
    A.zeros();

    for(size_t i = 0; i < d; ++i)
      for(size_t j = d; j < p; ++j){
	
	Eij.zeros();
	Eij(i,j) = 1;
	Eij(j,i) = -1;
	A = A + alpha(i,j) * Eij;

      }

    return A;
  }

  /**
   * getGradient routine used during Grassman optimization
   */
  static arma::mat fgetGrad(arma::mat &Qt, 
			    arma::mat &Sigma_s, 
			    arma::mat &Sigma_sres, 
			    double fvalue,
			    double eps_grad, 
			    double p, 
			    double d){
    
#if 1
    return fgradient(Qt, Sigma_s, Sigma_sres, d);
#else

    arma::mat alpha(d,p-d);
    alpha.zeros();

    for(size_t i = 0; i < d; ++i)
      for(size_t j = d; j < p; ++j){
	
	arma::mat Q_tilde = Qt;
	Q_tilde.col(i) = cos(eps_grad)*Qt.col(i) - sin(eps_grad)*Qt.col(j);
	double f_tilde = fobjfun(Q_tilde, Sigma_s, Sigma_sres, p, d);
	alpha(i,j-d) = (f_tilde - fvalue)/eps_grad;

      }

    return alpha;
#endif

  }

  /**
   * Gradient function to used during optimization
   * NOTE: This will need to be overloaded depending on the desired gradient function
   */
  static arma::mat fgradient(arma::mat &Qt, 
			     arma::mat &Sigma_s, 
			     arma::mat &Sigma_sres,
			     size_t d){
    
    size_t p = Qt.n_cols;
    
    arma::mat U = Qt.cols(0,d-1);
    arma::mat V = Qt.cols(d,p-1);

    arma::mat tmp1 = U.t() * Sigma_sres * U;
    arma::mat tmp2 = V.t() * Sigma_s * V;

    arma::mat terme1 = solve(tmp1, eye(tmp1.n_rows, tmp1.n_cols)) * U.t() * Sigma_sres * V;
    arma::mat terme2 = U.t() * Sigma_s * V * solve(tmp2, eye(tmp2.n_rows, tmp2.n_cols));
    
    
    return 2 * (terme1 - terme2);

  }

  /**
   * Objective function to be used during optimization
   * NOTE: This will need to be overloaded depending on the desired objective function
   */ 
  static double fobjfun(arma::mat &Qt, 
			arma::mat &Sigma_s, 
			arma::mat &Sigma_sres, 
			double p, 
			double d){

    arma::mat U = Qt.cols(0,d-1);
    arma::mat V = Qt.cols(d,p-1);

    return -log(det(V.t()*Sigma_s*V)) - log(det(U.t()*Sigma_sres*U));
  }


  /**
   * Round a number to a desired precision
   */
  static double round(double x, size_t prec)
  {
    
    double base = powf(10.0, prec);
    double num = floor(x * base + 0.5) / base;

    return num;
  }

};

    
RCPP_MODULE(util_module){

    //    class_<Util>("Util")
    //.method("forthonorm", &Util::forthonorm)
    //;

    function("forthonorm",  &Util::forthonorm);
    function("ftrace", &Util::ftrace);
    function("fpow", &Util::fpow);
    function("fexpmat", &Util::fexpmat);
    function("fgetA", &Util::fgetA);
    function("fgetGrad", &Util::fgetGrad);
    function("fgradient", &Util::fgradient);
}
    
