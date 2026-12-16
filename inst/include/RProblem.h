#ifndef MANIFOLD_OPTIM_R_PROBLEM_H
#define MANIFOLD_OPTIM_R_PROBLEM_H

#include <cstring>
#include <def.h>
#include <assert.h>
#include <iostream>
#include "ManifoldOptimProblem.h"
#include <RcppArmadillo.h>

using namespace Rcpp;

class RProblem : public ManifoldOptimProblem
{

public:
	RProblem(const Rcpp::Function& objFun);
	RProblem(const Rcpp::Function& objFun, const Rcpp::Function& gradFun);
	RProblem(const Rcpp::Function& objFun, const Rcpp::Function& gradFun,
		const Rcpp::Function& hessEtaFun);

	double objFun(const arma::vec& X) const;
	arma::vec gradFun(const arma::vec& X) const;
	arma::vec hessEtaFun(const arma::vec& X, const arma::vec& eta) const;

private:
	Rcpp::Function m_objFun;
	Rcpp::Function m_gradFun;
	Rcpp::Function m_hessEtaFun;
	Rcpp::Function m_defaultFun;
};

#endif

