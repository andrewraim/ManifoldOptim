#' @title
#' Average Causal Effect (ACE) Estimation with Covariate Measurement Error
#'
#' @description
#' Average causal effect (ACE) estimation allowing covariate measurement error
#' using newly developed latent propensity scoring approach in a finite mixture
#' modeling framework.
#'
#' @details
#' Although an analysis based on a carefully conducted, randomized and
#' controlled clinical trial is still the gold standard in obtaining valid
#' causal effects of medical products, such designs can be either impractical
#' or too burdensome to conduct in pre-market and post-market studies. For
#' example, very frequently a prospective, controlled cohort design is used
#' for the Post-approval Study (PAS) of medical devices at the post-market
#' phase. Average causal effect (ACE) estimation methods for these
#' non-randomized studies have typically relied on standard propensity
#' scoring techniques, which assumes all covariates are measured accurately,
#' no measurement and no unobserved factors influence the treatment and
#' outcome (Rosenbaum and Rubin, 1983,1984; Dehejia and Wahba, 1999).
#' However, covariates are often measured with unobservable error.
#' Ignoring measurement error in covariates (a fairly common issue in medical
#' and public health research) may lead to misleading inferences on average
#' treatment or exposure effects evaluation in non-randomized studies.
#' So, this R package is developed resulting from our causal methodology
#' research on extending the standard causal inference framework to allow
#' covariate measurement error and developing EM algorithm for ACE estimation
#' in a likelihood based approach, to enhance the evaluation of the safety
#' and efficacy of medical products (including devices, drugs, and biologics)
#' in both the pre-market and post-market phases.  Notice that the current
#' outcome setting for this package is continuous with Gaussian distribution.
#' For non-Gaussian continuous outcomes, they can be converted to Gaussian
#' before running it. This package will be extended to include categorical
#' outcomes soon in 2013.  More methodology details are discussed in the
#' technical report listed below.
#'
#' \bold{Acknowledgement:}  This research is sponsored by FDA Critical Path Grants.
#'
#' \bold{Note:}
#' This R package (software) is only for internal review for noq, not
#' for public circulation or use, since the manuscript supporting this newly
#' developed method is still under revision which is to be submitted to \emph{Journal
#' of the Royal Statistical Society, series B (Statistical Methodology)} in
#' spring 2013.  Once this manuscript is accepted and published in a suitable
#' journal after peer review, we will make this R-package available in public
#' for circulation and use as FDA regulation allowed.
#'
#' @references Yi Huang, Karen Bandeen-Roche, Xiaoyu Dong, Andrew Raim,
#' Constantine Frangakis, Cunlin Wang. Average Causal Effect Estimation
#' Allowing Covariate Measurement Error Using Latent Propensity Score.
#' Technical Report, 2012.
#'
#' @docType package
#' @name roptlib-package
#'
#' @examples
#' data(breastpump)
#' y <- breastpump$ty1all
#' z <- breastpump$bpregbin
#' 
#' w <- breastpump$pirlevel
#' sigma.e <- pi/sqrt(3)
#' ratio <- 1.5
#' sigma.w <- sigma.e * sqrt(1 + ratio^2) / ratio
#' sw.log <- (log(w) - mean(log(w))) / sigma.w
#' 
#' xa <- model.matrix(~ p9 + bwt + bfeddur + maritalc + white + parity + retwk +
#'     smokem3 + bmi + boy + gage + as.factor(educr) + as.factor(typedeliv),
#'     data = breastpump)
#' X <- cbind(xa[,-1], sw.log)
#' p <- ncol(X)
#' 
#' # Try J = 5 classes
#' par.init <- list(
#'     beta1 = c(0.2,0.1,0.1,0.2,0.1),
#'     beta2 = c(0,0,0,0,0),
#'     sigma = sqrt(var(y)),
#'     lambda = c(0.1,0.1,0.2,0.4,0.1),
#'     alpha0 = c(0,0.05,0.10,0.15),
#'     alpha = c(0.01,0.05,0.05,-0.1,0.01,0.05,-0.15,0.1,0.02,0.01,-0.01,0.02,0.03,0.04,-0.03,0.02,0.01))
#'
#' control <- ACEMeasError.control(maxiter = 3000, maxiter.nr = 1, tol = 1e-6)
#'
#' ACEMeasError(y, z, X, J = 5, par.init = par.init, control = control)
#' print(res)
#' 
NULL

#' @title
#' Study on Breast Pump usage
#' 
#' @description
#' A subsample of 1000 observations taken from a study on Breast Pump usage
#'
#' @format A data frame with 1000 rows and 17 variables
#' \describe{
#' \item{p9}{Maternal age}
#' \item{bwt}{Birth weight}
#' \item{pirlevel}{Poverty level, measured with error}
#' \item{ty1all}{A comorbidity score, on the log scale}
#' \item{bpregbin}{Indicator for regular breast pump usage}
#' \item{bfeddur}{Breast feeding duration, in weeks}
#' \item{maritalc}{Marital status}
#' \item{educr}{Eduction}
#' \item{white}{Indicator for race}
#' \item{parity}{Indicator for having one or more children}
#' \item{retwk}{Indicator for returning to work within the first year}
#' \item{smokem3}{Smoking status at third month postpartum}
#' \item{bmi}{BMI before pregnancy}
#' \item{bmiclass}{Categorical BMI before pregnancy}
#' \item{boy}{Gender of infant}
#' \item{gage}{Gestational age}
#' \item{typedeliv}{Type of delivery}
#' }
#' 
#' @docType data
#' @keywords datasets
#' @source TBD
#' @name breastpump
NULL

