# Date Created: 5/3/16
# Description:
# This is an implementation of an alternative algorithm based on product
# manifolds to algorithms 1 through 3 in:
# D. Cook, X. Zhang "Foundations for Envelope Models and Methods." 2014.
#
# Specifically this code uses the logistic regression example on the bottom 
# of page 23 on the Australia Institute of Sport (AIS) data set:
# http://www.statsci.org/data/oz/ais.html

require(MASS)
require(ldr)
library(Rcpp)
library(RcppArmadillo)
library(Roptlib)
library(mvtnorm)

set.seed(1234)

# start by loading in the data and building a data frame
ais_data = read.table("ais.txt",header=TRUE)

# fit a logistic regression
m1 <- glm(as.factor(Sex) ~ Ht + Wt, data = ais_data, family="binomial")
summary(m1)



# Take the problem above (defined in R) and make a Problem object for it.
# The Problem can be passed to the optimizer in C++
mod <- Module("Roptlib_module", PACKAGE = "Roptlib")
prob <- new(mod$RProblem, f)

# initialize randomly (SRM fix this...)
mu0 <- diag(1, p)[,1]
Sigma0 <- diag(1, p)
x0 <- c(mu0, as.numeric(Sigma0))

# Test the obj and grad fn
prob$objFun(x0)

mani.params <- get.manifold.params(IsCheckParams = TRUE)
solver.params <- get.solver.params(isconvex = TRUE, DEBUG = 0, Tolerance = 1e-4,
	Max_Iteration = 1000, IsCheckParams = TRUE, IsCheckGradHess = FALSE)
mani.defn <- get.product.defn(get.grassmann.defn(r,u), get.euclidean.defn(n,m,2), get.euclidean.defn(n2,m2,2))


res <- manifold.optim(prob, mani.defn, method = "LRBFGS", 
	mani.params = mani.params, solver.params = solver.params, x0 = x0)
print(res)
print(tx(res$xopt))
