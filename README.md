# README #

### What is this repository for? ###

This is an R package containing the roptlib C++ software by Wen Huang (http://www.math.fsu.edu/~whuang2/Indices/index_ROPTLIB.html).  It uses Rcpp-Armadillo for users to define objective, gradient and Hessian functions to interface with the library.

### How do I get set up? ###

From inside R, start by loading RcppArmadillo:

> library('RcppArmadillo')

Then from R install the software in this repository:

> install.packages('<path to roptlib>/roptlib_1.0.tar.gz', repos = NULL, type = "source")
> library('roptlib')

Test routines to evaluate functionality are located in this repository under:
roptlib/roptlib/testing

### Who do I talk to? ###

Sean Martin (smarti1@umbc.edu)

Andrew Raim (andrew.raim@gmail.com)

Kofi Adragni (kofi@umbc.edu)