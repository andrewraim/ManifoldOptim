# README #

### What is this repository for? ###

This is an R package containing the ROPTLIB C++ software by Wen Huang (http://www.math.fsu.edu/~whuang2/Indices/index_ROPTLIB.html).  It uses Rcpp-Armadillo for users to define objective, gradient and Hessian functions to interface with the library.

### How do I get set up? ###

From inside R, start by loading RcppArmadillo:

> library('RcppArmadillo')

Then from R install the software in this repository:

> install.packages('<path to ManifoldOptim>/ManifoldOptim_0.0.1.tar.gz', repos = NULL, type = "source")
> library(ManifoldOptim)

Test routines to evaluate functionality are located in this repository under:
ManifoldOptim/tests

### Who do I talk to? ###

Sean Martin (smarti1@umbc.edu)

Andrew Raim (andrew.raim@gmail.com)

Kofi Adragni (kofi@umbc.edu)
