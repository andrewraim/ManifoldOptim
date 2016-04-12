# This is based on the wheat protien example from: 
# 1.) Cook et. al. "Envelope Models for Parsimonious and Efficient 
# Multivariate Linear Regression" Statistica Sinica 2010.
# 2.) Cook et. al. "envlp: A MATLAB Toolbox for Computing Envelope Estimators
# in Multivariate Analysis
#
# website reference:
# https://www.jstatsoft.org/article/view/v062i08


# start by loading in the data and building a data frame
wheat_data = read.table("wheatprotein.txt")

# fit an OLS linear model
m1 <- lm(cbind(V3, V4) ~ as.factor(V8), data=wheat_data)
summary(m1)

# Notice the estimator for beta is:
# [7.522, -2.061]'
# with standard error of:
# [8.815, 9.681]'
# Conclude the standard error is too high to discern between the two groups.
# So, we need to use an envelope.

# assume envelope dimension is 1

# estimate model parameters and use grassman opt to get gamma_hat