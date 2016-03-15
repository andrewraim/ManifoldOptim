#ifndef MANIFOLD_OPTIM_H
#define MANIFOLD_OPTIM_H

#include <RcppArmadillo.h>
#include "ForDebug.h"
#include <iostream>
#include "randgen.h"
#include "Manifold.h"
#include "Problem.h"
#include "SolversLS.h"
#include <ctime>

#include "def.h"
#include "Util.h"
#include "ProductElement.h"
#include "ProductManifold.h"
#include "ManifoldFactory.h"
#include "VariableFactory.h"
#include "SolverFactory.h"

Rcpp::List ManifoldOptim(const arma::mat& initX, const arma::mat& initH,
    Problem& prob,
    const Rcpp::List& maniDefn,
    const Rcpp::List& maniParams,
    const Rcpp::List& solverParams,
    int method,
    bool hasHHR, bool verbose);

void ParseManiDefn(const Rcpp::List& maniParams, Manifold**& manifolds, Element**& elements,
    integer*& powsinterval, integer& numoftype, integer& numoftotal);

#endif
