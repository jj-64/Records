## Wrapper -------------------
#' Record Statistics for Multiple Models
#'
#' Compute the distribution, expected number of records or the variance of the number
#' of records under a variety of stochastic models.
#' @details For model-specific functions and formulas, look at
#' \code{\link{rec_count_mean_iid}}
#' \code{\link{rec_count_var_iid}}
#' \code{\link{rec_count_dist_iid}}
#' \code{\link{rec_count_mean_dtrw}}
#' \code{\link{rec_count_var_dtrw}}
#' \code{\link{rec_count_dist_dtrw}}
#' \code{\link{rec_count_mean_ldm}}
#' \code{\link{rec_count_var_ldm}}
#' \code{\link{rec_count_dist_ldm}}
#' \code{\link{rec_count_mean_ynm}}
#' \code{\link{rec_count_var_ynm}}
#' \code{\link{rec_count_dist_ynm}}
#' @param model Character string specifying the model. Available models:
#'   \code{"iid"}, \code{"dtrw"}, \code{"ldm"}, \code{"ynm"}.
#' @param stat Either \code{"mean"} or \code{"var"} or \code{"dist"}.
#' @param T Integer. Length of the time series.
#' @param m Integer. Number < T for which we compute the probability distribution
#' @param ... Additional arguments passed to model-specific functions.
#'
#' @return A numeric value, representing either the expected number
#'   of records or its variance or distribution.
#'
#' @export
#'
#' @examples
#' rec_count_stats("iid", stat = "mean", T = 100)
#' # [1] 5.187378
#' rec_count_stats("ynm", stat = c("mean"), T = 200, gamma = 1.1)
#' # [1] 20.99712
#' rec_count_stats("ynm", stat = "var", T = 200, gamma = 1.1)
#' # [1] 17.63478
#' rec_count_stats("ldm", stat="dist", T=100, m=7, theta=0.4, scale=1)
#' # [1] 0.00000000004169792
#' rec_count_stats("ldm", stat="dist", T=25, m=c(1:5), theta=0.4, scale=1)
#' # [1] 0.00002232982 0.00030729569 0.00201438186 0.00837570638 0.02481251456
#' rec_count_stats("iid", stat="dist", T=50, m=4)
#' rec_count_stats("dtrw", stat="dist", T=200, m=10, approximate=TRUE)
rec_count_stats <- function(model,
                         stat = c("mean", "var", "dist"),
                         T,
                         m = NULL,
                         ...){

  stat <- match.arg(stat)

  # check model exists
  if (is.null(record_registry[[model]]))
    stop("Unknown model: ", model)

  entry <- record_registry[[model]]

  # check required args for model
  passed <- list(...)
  missing <- setdiff(entry$required_args, names(passed))
  if (length(missing) > 0) {
    stop("Model '", model, "' requires argument(s): ",
         paste(missing, collapse=", "))
  }

  # dispatch based on stat
  if (stat == "mean") {
    return(entry$mean_fun(T = T, ...))
  }

  if (stat == "var") {
    return(entry$var_fun(T = T, ...))
  }

  if (stat == "dist") {
    if (is.null(m)) stop("Argument 'm' must be provided for stat='dist'.")
    return(entry$dist_fun(m = m, T = T, ...))
  }

  stop("Unknown stat: ", stat)
}

# iid -------------------
## rec_count_mean_iid ------
#'Exact Expected number of records in Classical Model
#'
#' The average expected number of records in an i.i.d process. It is distribution-free,
#' i.e. independent from the process underlying distribution. It only depends from the length of the series.
#' @param T numeric, the length of the series
#'
#' @returns a single value of the expected number of records
#' @export
#' @details It is \eqn{E(N_T) = \sum_{1}^{T}\frac{1}{t}} where \eqn{T} is the length of the series
#' If approximated, as the sum of \eqn{1/t} can be approximated by \eqn{log(T) + \omega} where \eqn{\omega = 0.577215} is euler mascheroni constant
#'
#' @examples
#' rec_count_mean_iid(T=25)
#' # 3.815958
rec_count_mean_iid = function(T){
  # if (approximate){
  #   return(log(T) + 0.57721566490153)
  # } else {
  return(sum( 1/(1:T) ))
  #}
}

## rec_count_var_iid -------
#Variance of number of records
#' Variance of number of records in Classical Model
#'
#'The variance of number of records in classical model.
#'@details It is computed as
#'\eqn{V(N_T) = \sum_{1}^{T} 1/t - \sum_{1}^{T} 1/t^2}
#'where T is the length of series
#' @param T integer. length of the time series.
#' @returns a value of the variance of number of records
#' @export
#'
#' @examples rec_count_var_iid(T=25)
#' # [1] 2.210235
#'
#' rec_count_mean_iid(T=25)
#' # [1] 3.815958
#'
#' # For a series of length 25 and following a classical model, we expect to
#' # observe around 3.81 records with a variance of 2.21
#' rec_count_dist_iid(m=1,T=25)
rec_count_var_iid = function(T){
  sum( 1/(1:T) ) -  sum( 1/(1:T)^2 )
}

## helper -----
# ## Fucntion needed to compute the distribution of number of records

#' Stirling function of the first kind in Classical
#'
#' Stirling function of the first kind in the case of classical process.
#' It is used later to compute the distribution of number of records
#'
#'@details
#'Each item is computed as
#'\deqn{\prod_{t=0}^{n-1} (s-t) = \sum_{k=0}^{n} s^k S(n,k)}
#'
#' @param n positive integer
#' @param k integer in 0:n.
#' @returns number of S(n,k)
#' @export
Stirling_first_kind = function(n, k){
  as.numeric ( abs(gmp::Stirling1(n=n, k=k)) )
}

## rec_count_dist_iid ------
#' Distribution of number of records in Classical Model
#'
#' Exact distribution of the number of records in classical model. The function
#' computes the probability of observing \eqn{m} records in a process of length
#' \eqn{T}.
#' @details
#' Computes the exact probability of observing \eqn{m} records in a process of
#' length \eqn{T},
#' given by:
#' \deqn{ P(N_T = m) = \frac{s(T, m)}{T!} }
#' where \eqn{s(T, m)} is the unsigned Stirling number of the first kind.
#'
#' @param m Integer. The number of records whose probability is to be computed.
#' @param T Integer. The length of the series.
#' @param s Optional. The Stirling number of the first kind, \eqn{s(T,m)}.
#' If not provided, it will be computed internally.
#'
#' @return A probability value (numeric) less than or equal to 1.
#'
#' @examples
#' rec_count_dist_iid(m = 1, T = 25)
#' # [1] 0.04
#'
#' rec_count_dist_iid(m = 2, T = 25)
#' # [1] 0.1510383
#'
#' rec_count_dist_iid(m = 2, T = 25, s = Stirling_first_kind(n = 25, k = 2))
#' # [1] 0.1510383
#'
#' @references
#' Nevzorov, V. B. (2001). *Records: Mathematical Theory*. American Mathematical
#'  Society.
#' \doi{10.1090/surv/172}
#'
#' @export
rec_count_dist_iid = function(m,T,s=NA){
  if(is.na(s)== TRUE) s= as.numeric ( abs(gmp::Stirling1(n=T, k=m)) )
      #Stirling_first_kind(n=T, k=m)
  s / factorial(T)
}

# DTRW ----------------------

## rec_count_mean_dtrw---
#' Exact Expected number of records in DTRW Model
#'
#' The average exact expected number of records in a DTRW process.
#' It is distribution-free, i.e. independent from the process underlying distribution.
#' It only depends from the length of the series.
#' @details It is computed as \eqn{E(N_T) = (2T +1) \times 2^{-2T}
#' \times C_{T}^{2T}} where \eqn{T} is the length of the process
#' If approximated, it is computed as \eqn{E(N_T) = \sqrt(4T/\pi)} where \eqn{T}
#'  is the length of the process
#'
#' @param T numeric, the length of the series
#' @param approximate logical, if approximated value. default = FALSE
#'
#' @returns a single value of the expected number of records
#' @export
#'
#' @examples
#' rec_count_mean_dtrw(T=25)
#' # [1] 5.726034
#'
#' rec_count_mean_dtrw(T=25, approximate = TRUE)
#' # [1] 5.641896
rec_count_mean_dtrw <- function(T, approximate = FALSE) {
  if(approximate) {
    return(sqrt(4*T/pi))
    } else {
  return((2*T+1)*choose(2*T,T)*2^(-2*T)) }
}

## rec_count_var_dtrw ----
## Variance of expected number of Records DTRW
#' Variance of number of records in DTRW Model
#'
#'The approximated variance of number of records in DTRW model.
#' @param T numeric, the length of the series
#' @param approximate logical, if approximated value. default = FALSE
#'
#'@details Exact variance is computed as
#'\eqn{V(N_T)= 2T+2-E(N_T)-E(N_T)^2}
#'where \eqn{T} is the length of series and \eqn{E(N_T)} is the expected number
#'of records in DTRW process
#'
#' Approximated variance is computed as
#'\eqn{V(N_T)_approx = 2T \times (1-\frac{2}{\pi})}
#'
#' @returns a value of the variance of number of records
#' @export
#'
#' @examples
#' rec_count_var_dtrw(T=25, approximate = TRUE)
#' # [1] 18.16901
#'
#' rec_count_mean_dtrw(T=25, approximate = TRUE)
#' # [1] 5.641896
#'
#' rec_count_var_dtrw(T=25, approximate = FALSE)
#' # [1] 13.4865
#'
#' rec_count_mean_dtrw(T=25, approximate = FALSE)
#' # [1] 5.726034
#'
#' # For a series of length 25 and following a DTRW model, we expect to observe
#' # around 5.62 records with an approximated variance of 18.169
rec_count_var_dtrw = function(T, approximate = FALSE){
  if (approximate){
  return(2*(1-2/pi)*T)
  } else {
    m = rec_count_mean_dtrw(T, approximate= FALSE)
    v=2*T+2-m-m^2
    return(v)
  }
}

## rec_count_dist_dtrw------
#' Approximated Distribution of number of records in DTRW Model
#'
#'Exact and approximate distribution of the number of records in DTRW model.
#' The function computes the probability of observing \eqn{m} records in a
#' process of length \eqn{T}.
#' #' @details
#' The Exact probability of observing \eqn{m} records in a process of length
#' \eqn{T} is given by:
#' \deqn{ P(N_T = m) = 2^{-2T+m-1} \times C_{T}^{2T-m+1} }
#' where  \eqn{T} is the length of the process
#'
#' The approximated probability of observing \eqn{m} records in a process of length \eqn{T} is given by:
#' \deqn{ P(N_T = m) = \frac{e^{\frac{-m^2}{4T}}}{\sqrt(\pi T)} }
#' where  \eqn{T} is the length of the process
#'
#' @param m the number of records we are computing its probabolity (integer)
#' @param T length of the series (integer)
#' @param approximate logical, if approximated value. Default = FALSE
#'
#' @returns a probability less than one
#' @export
#'
#' @examples
#' rec_count_dist_dtrw(m=1,T=25, approximate = TRUE)
#' # [1]  0.1117152
#'
#' rec_count_dist_dtrw(m=1,T=25, approximate = TRUE)
#' # [1] 0.1122752
#'
#' rec_count_dist_dtrw(m=1,T=25)
#' # [1] 0.1122752
#'
#' rec_count_dist_dtrw(m=5,T=25)
#' # [1] 0.09867345
rec_count_dist_dtrw=function(m,T, approximate = FALSE){
  if ( approximate){
  return (exp(-m^2/(4*T))/sqrt(pi*T))
  } else {
    choose(2*T-m+1,T)*2^(-2*T+m-1)
  }
}

## Survival --------
#' Survival Probability
#'
#'Probability of \eqn{{X_1, ..., X_n}} to stay below zero
#' @param n integer, time
#'
#' @returns a probability
#' @export
#'
#' @examples
#' Survival(10)
#' # [1] 0.1761971
Survival = function(n){ 2^(-2*n) * choose(2*n,n)}

## FirstPass-----
#' First Pass probability
#'
#'Probability of \eqn{{X_1, ..., X_n-1}} to stay below zero and \eqn{X_n} to pass zero for the first time
#' @param n integer, time
#'
#' @returns a probability
#' @export
#'
#' @examples
#' FirstPass(10)
#' # [1] 0.009273529
FirstPass=function(n){Survival(n-1)-Survival(n)}

# LDM --------------

## rec_count_mean_ldm -------
### Expected number of records LDM
#'  Expected number of records in Linear Drift Model (LDM)
#'
#' The average expected number of records in a LDM process with a Gumbel underlying distribution.
#' @details
#' An LDM process is defined as \eqn{X_t = Y_t + \theta t },
#' where \eqn{Y_t} are independent and identically distributed random variable.
#'
#' An explicit formula exists when \eqn{Y_t} follow a \eqn{Gumbel(\alpha, \beta)} distribution. It is computed as:
#'
#'  \deqn{E(N_T) = \sum_{t=1}^{T} \frac{1-e^{\theta / \beta}}{1-e^{\theta t / \beta}}}
#'
#' For other increment distributions, the variance is estimated by simulation.
#'
#' @param T Integer. The length of the series.
#' @param theta Numeric. The linear drift coefficient \eqn{\theta > 0}.
#' @param dist Character, distribution name. One of:
#'   "beta", "gumbel", "weibull", "frechet", "exp", "pareto", "norm", "exp", "pareto", "uniform".
#' @param ... Additional parameters specific to the chosen distribution:
#'   \describe{
#'     \item{beta}{`shape1`, `shape2`}
#'     \item{gumbel}{`location`, `scale`}
#'     \item{weibull}{`shape`, `scale`}
#'     \item{frechet}{`shape`, `scale`}
#'     \item{norm}{`location`, `sd`}
#'     \item{exp}{`rate`}
#'     \item{pareto}{`scale`, `shape`}
#'     \item{unifom}{`min`, `max`}
#'   }
#' @param n_sim Numeric. Number of Monte Carlo simulations (default 1000)
#' @returns a single value of the expected number of records
#' @export
#'
#' @examples
#' rec_count_mean_ldm(T=25, theta=0.5, dist="gumbel", n_sim=100,location=0, scale=1)
#' # [1] 10.93343
#'
#' rec_count_mean_ldm(T=25, theta=0.5, dist="gumbel", n_sim=100,location=0, scale=2)
#' # [1] 7.320699
#'
#' rec_count_mean_ldm(T=25, theta=0.5, dist="norm", n_sim=100,mean=0, sd=1)
#' # [1] 13.18
rec_count_mean_ldm <- function(T, theta, dist = c("beta", "gumbel", "weibull", "frechet", "norm", "exp", "pareto", "uniform"), n_sim = 1000, ...) {
  dist <- match.arg(dist)   # enforce valid choice
  args <- list(...)

  if (dist == "gumbel") {
    ## Explicit formula: sum of record probabilities
    s <- rec_rate_ldm(t = 1:T, theta=theta, location = 0, scale = args$scale)
    return(sum(s))

  } else {
    ## Simulation-based estimate
    recs <- numeric(n_sim)
    for (i in 1:n_sim) {
      X <- ldm_series(T = T, theta = theta, dist = dist, ...)
      recs[i] <- rec_count(X)
    }
    return(mean(recs))
  }
}


## rec_count_var_ldm -----
### Variance of the number of Records LDM
#'  Variance of the number of records in Linear Drift Model (LDM)
#'
#' The variance of the number of records in a LDM process with a Gumbel underlying distribution
#' or estimated by Monte Carlo simulation otherwise.
#'
#' @details
#' An LDM process is defined as \eqn{X_t = Y_t + \theta t },
#' where \eqn{Y_t} are independent and identically distributed random variable.
#'
#' the variance is computed as:
#' \deqn{Var(N_T) = \sum_{t=1}^T P_t(1 - P_t),}
#' where \eqn{P_t} is the probability of a record at time \eqn{t}.
#'
#' An explicit formula exists in the case of Gumbel \eqn{G(\alpha, \beta)} distribution It is computed as:
#'
#'  \deqn{V(N_T) = \sum_{t=1}^{T} \frac{1-e^{\theta / \beta}}{1-e^{\theta t / \beta}} - \sum_{t=1}^{T} (\frac{1-e^{\theta / \beta}}{1-e^{\theta t / \beta}})^2}

#' For other increment distributions, the variance is estimated by simulation.
#'
#' @inheritParams rec_count_mean_ldm
#' @returns a single value: the variance of the number of records
#' @export
#'
#' @examples
#' rec_count_var_ldm(T=25, theta=0.5, dist="gumbel", n_sim=100, location=0, scale=1)
#' # [1] 5.761166
#'
#' rec_count_var_ldm(T=25, theta=0.5, dist="gumbel", n_sim=100, location=0, scale=2)
#' # [1] 4.509757
#'
#' rec_count_var_ldm(T=25, theta=0.5, dist="norm", n_sim=100, mean=0, sd=1)
#' # [1] 4.492424
rec_count_var_ldm <- function(T,
                    theta,
                    dist = c("beta", "gumbel", "weibull", "frechet", "norm", "exp", "pareto", "uniform"),
                    n_sim = 1000,
                    ...) {
  dist <- match.arg(dist)
  args <- list(...)

  if (dist == "gumbel") {
    ## Explicit formula
    s <- rec_rate_ldm(t = 1:T, theta = theta, location = args$location, scale = args$scale)
    return(sum(s * (1 - s)))

  } else {
    ## Simulation-based estimate
    recs <- numeric(n_sim)
    for (i in 1:n_sim) {
      X <- ldm_series(T = T, theta = theta, dist = dist, ...)
      recs[i] <- rec_count(X)
    }
    return(var(recs))
  }
}


## Apply Liapanuv conditions
# CLT_LDM = function(X){
#   theta = theta_estm2B(X)
#   t=length(X)
#   N = 1  ## first trivial record
#   for(i in 2:t) {N[i] = rec_count(X[1:i])}  ## observed number of records series
#   E=1
#   for(i in 2:t) {E[i] = rec_count_mean_ldm(T=i, theta=theta)}  ## expected number of records
#   sigm=rec_count_var_ldm(T=1,theta=theta)
#   for(i in 2:t) {sigm[i] =rec_count_var_ldm(T=i,theta=theta)} ## sum of variance
#   s=sqrt(cumsum(sigm))
#
#   Z = (N-E)/s
#   return(Z)
# }
#
# ## Fucntion needed to compute the distribution of number of records

## Helper ------
#' Stirling function of the second kind in LDM
#'
#' Stirling function of the second kind in the case of LDM process. It is used later to compute the distribution of number of records
#'
#'@details
#'Each item of the matrix is computed as
#'\deqn{\prod_{t=1}^{T} u_t}
#'where \eqn{u_t = e^{-\theta/\beta} \times \frac{(1-e^{-\theta t/\beta})}{(1-e^{-\theta/\beta})}}

#' \eqn{T} is the length of the process, \eqn{\theta} is the LDM slope, \eqn{\beta} is the scale parameter of the \eqn{Gumbel} distribution
#' @param T the length of the series
#' @param theta the LDM parameter, slope \eqn{\theta > 0}
#' @param scale (optional, 1 by default) the scale or \eqn{\beta} parameter of the \eqn{Gumbel} distribution

#'
#' @returns a lower triangular \eqn{T \times T} matrix of all combinations of Stirling number.
#' @export
#'
#' @examples
#' stirling_second_kind_ldm(T=5, theta=0.5)
#' #       [,1]     [,2]     [,3]     [,4] [,5]
#' # [1,] 1.0000000 0.000000 0.000000 0.000000    0
#' # [2,] 0.6065307 1.000000 0.000000 0.000000    0
#' # [3,] 0.5910096 1.580941 1.000000 0.000000    0
#' # [4,] 0.7077578 2.484250 2.778481 1.000000    0
#' # [5,] 0.9433531 4.018954 6.187619 4.111357    1
stirling_second_kind_ldm = function(T,theta,scale=1){  ## compute stirling number of second kind

   u_t_LDM=function(t,theta,scale=1){
     exp(-theta/scale) * (1-exp(-theta*t/scale)) / (1-exp(-theta/scale)) }

  u = u_t_LDM(t=1:T,theta=theta,scale=scale)

  s=matrix(0,nrow=T,ncol=T)  ##S(T,m)= 0 for m>T upper diagonal
  s[1,1]=1 ## first one is always 1

  for(j in 2:T){			## rows are T, columns are m
    s[j,1]=u[j-1]*s[j-1,1] ## since s(j,0)=0
    s[j,j]=1  ## diagonal is 1

    if(j>2){
      for(k in 2 : (j-1) ){
        s[j,k]= s[j-1,k-1] + u[j-1] * s[j-1,k]
      }
    }
  }
  return(s)
}

## rec_count_dist_ldm ----------
#' Distribution of the Number of Records in an LDM Process
#'
#' @description
#' Computes the probability of observing exactly \eqn{m} upper records
#' in a Linear Drift Model (LDM) process of length \eqn{T}.
#'
#' The function supports several underlying innovation distributions,
#' including Gumbel, Weibull, Frechet, Normal, Student-t, and
#' reverse-Weibull distributions.
#'
#' For Gumbel innovations, an analytical expression based on
#' generalized Stirling numbers is available. For other distributions,
#' record-count probabilities are estimated using Monte Carlo simulation.
#'
#' @details
#' A Linear Drift Model is defined as
#'
#' \deqn{X_t = Y_t + \theta t, \quad t = 1, \ldots, T,}
#'
#' where:
#' \itemize{
#'   \item \eqn{Y_t} are independent and identically distributed
#'   continuous random variables.
#'   \item \eqn{\theta} is the linear drift parameter.
#'   \item \eqn{T} is the total number of observations.
#' }
#'
#' An upper record occurs at time \eqn{t} when
#'
#' \deqn{X_t > \max(X_1, \ldots, X_{t-1}).}
#'
#' The first observation is always considered a record.
#'
#' The total number of records is
#'
#' \deqn{N_T = \sum_{t=1}^{T} I_t,}
#'
#' where \eqn{I_t} denotes the record indicator.
#'
#' \strong{Analytical method: Gumbel innovations}
#'
#' When the innovations follow a Gumbel distribution with
#' location parameter \eqn{\alpha} and scale parameter \eqn{\beta},
#' the record-count distribution can be computed analytically.
#'
#' The implemented expression is
#'
#' \deqn{
#' P(N_T=m) =
#' \frac{\exp(-\theta T/\beta)\,s[T,m]}
#' {\prod_{t=1}^{T}u_t},
#' }
#'
#' where
#'
#' \deqn{
#' u_t =
#' \exp(-\theta/\beta)
#' \frac{1-\exp(-\theta t/\beta)}
#' {1-\exp(-\theta/\beta)}.
#' }
#'
#' Here, \eqn{s[T,m]} denotes the corresponding generalized
#' Stirling coefficient computed by \code{stirling_second_kind_ldm()}.
#'
#' The Gumbel location parameter does not affect record occurrence
#' probabilities.
#'
#' The analytical implementation assumes \eqn{\theta > 0}.
#'
#' \strong{Monte Carlo method: General innovations}
#'
#' For other innovation distributions, the probability
#' \eqn{P(N_T=m)} is estimated by generating \eqn{n_sim}
#' independent LDM trajectories.
#'
#' For each simulated trajectory, the total number of upper records
#' is calculated.
#'
#' The estimated probability is
#'
#' \deqn{
#' \widehat{P}(N_T=m) =
#' \frac{1}{n_sim}
#' \sum_{b=1}^{n_sim}
#' \mathbf{1}(N_T^{(b)}=m).
#' }
#'
#' Monte Carlo estimation preserves the dependence structure
#' between record indicators and does not assume their independence.
#'
#' The supported innovation distributions are:
#'
#' \itemize{
#'   \item \code{"gumbel"}: Gumbel innovations.
#'   \item \code{"weibull"}: Standard Weibull innovations.
#'   \item \code{"frechet"}: Frechet innovations.
#'   \item \code{"normal"}: Gaussian innovations.
#'   \item \code{"student"}: Student-t innovations.
#'   \item \code{"reverse_weibull"}: Negative Weibull innovations,
#'   representing a bounded upper-tail distribution.
#' }
#'
#' The standard Weibull and reverse-Weibull distributions are
#' distinct. The latter has a finite upper endpoint and is
#' associated with the reverse-Weibull extreme-value domain.
#'
#' \strong{Method selection}
#'
#' \itemize{
#'   \item \code{"auto"}: Uses the analytical expression for
#'   Gumbel innovations and Monte Carlo simulation otherwise.
#'   \item \code{"analytical"}: Uses the Gumbel analytical expression.
#'   \item \code{"simulation"}: Uses Monte Carlo simulation for
#'   any supported innovation distribution.
#' }
#'
#' @param m Integer or integer vector specifying the number of
#' upper records. Values must lie between \eqn{1} and \eqn{T}.
#'
#' @param T Positive integer specifying the length of the LDM process.
#'
#' @param theta Numeric scalar specifying the linear drift parameter
#' \eqn{\theta}. Positive values correspond to increasing drift,
#' negative values to decreasing drift, and zero to no drift.
#' The analytical Gumbel implementation requires \eqn{\theta > 0}.
#'
#' @param scale Positive numeric scalar specifying the innovation
#' scale parameter. Default is \code{1}.
#' For Normal innovations, this corresponds to the standard deviation.
#'
#' @param distribution Character string specifying the innovation
#' distribution. One of \code{"gumbel"}, \code{"weibull"},
#' \code{"frechet"}, \code{"normal"}, \code{"student"},
#' or \code{"reverse_weibull"}.
#' Default is \code{"gumbel"}.
#'
#' @param shape Positive numeric scalar specifying the shape parameter
#' for Weibull, Frechet, and reverse-Weibull innovations.
#' Default is \code{2}.
#'
#' @param df Positive numeric scalar specifying the degrees of freedom
#' of the Student-t distribution. Default is \code{5}.
#'
#' @param n_sim Positive integer specifying the number of Monte Carlo
#' simulations used to estimate the record-count distribution.
#' Default is \code{1000}.
#' Ignored when the analytical method is selected.
#'
#' @param seed Optional integer specifying the random seed for
#' reproducible Monte Carlo simulations. Default is \code{NULL}.
#'
#' @param s Optional precomputed generalized Stirling matrix,
#' as returned by \code{stirling_second_kind_ldm()}.
#' Default is \code{NULL}, in which case the matrix is computed
#' internally when using the analytical method.
#' Ignored for Monte Carlo estimation.
#'
#' @param method Character string specifying the computational method:
#' \code{"auto"}, \code{"analytical"}, or \code{"simulation"}.
#' Default is \code{"auto"}.
#'
#' @return
#' A numeric vector containing the probability of observing exactly
#' \eqn{m} upper records in an LDM process of length \eqn{T}.
#'
#' The returned vector has the same length and ordering as \code{m}.
#' Each probability lies between \eqn{0} and \eqn{1}.
#'
#' For Monte Carlo estimation, the probabilities are empirical
#' estimates and are subject to simulation uncertainty.
#'
#' @note
#' The record-count distribution depends on the innovation
#' distribution, its parameters, the drift magnitude, and the
#' observation horizon.
#'
#' The same numerical drift parameter may produce different
#' record-count distributions under different innovation families.
#' Standardizing the drift relative to the innovation scale or
#' interquartile range may facilitate comparisons.
#'
#' For zero drift and continuous iid innovations, the record-count
#' distribution is distribution-free.
#'
#' @export
#'
#' @examples
#' \dontrun{
#'
#' # Analytical Gumbel record-count probability
#' rec_count_dist_ldm(
#'   m = 5,
#'   T = 50,
#'   theta = 0.1,
#'   distribution = "gumbel"
#' )
#'
#' # Weibull underlying distribution using Monte Carlo simulation
#' rec_count_dist_ldm(
#'   m = 5,
#'   T = 50,
#'   theta = 0.1,
#'   distribution = "weibull",
#'   shape = 2,
#'   n_sim = 1000,
#'   seed = 123
#' )
#'
#' # Frechet underlying distribution
#' rec_count_dist_ldm(
#'   m = 1:10,
#'   T = 50,
#'   theta = 0.1,
#'   distribution = "frechet",
#'   shape = 3,
#'   n_sim = 1000,
#'   seed = 123
#' )
#'
#' # Normal underlying distribution
#' rec_count_dist_ldm(
#'   m = 1:10,
#'   T = 50,
#'   theta = 0.1,
#'   distribution = "normal",
#'   method = "simulation",
#'   n_sim = 1000,
#'   seed = 123
#' )
#'
#' # Compare Distributions
#' T <- 50
#' theta <- 0.1
#'
#' models <- c(
#'   "gumbel",
#'   "weibull",
#'   "frechet",
#'   "normal",
#'   "student",
#'   "reverse_weibull"
#' )
#'
#' probabilities <- lapply(models, function(dist) {
#'
#'   rec_count_dist_ldm(
#'     m = 1:T,
#'     T = T,
#'     theta = theta,
#'     distribution = dist,
#'     shape = 2,
#'     df = 5,
#'     n_sim = 1000,
#'     seed = 123
#'   )
#' })
#'
#' names(probabilities) <- models
#'
#' matplot(
#'   1:T,
#'   do.call(cbind, probabilities),
#'   type = "l",
#'   lty = 1,
#'   xlab = "Number of records",
#'   ylab = "Probability"
#' )
#'
#' legend(
#'   "topright",
#'   legend = models,
#'   col = seq_along(models),
#'   lty = 1
#' )
#' }
rec_count_dist_ldm <- function(
    m,
    T,
    theta,
    scale = 1,
    distribution = c(
      "gumbel",
      "weibull",
      "frechet",
      "normal",
      "student",
      "reverse_weibull"
    ),
    shape = 2,
    df = 5,
    n_sim = 1000,
    seed = NULL,
    s = NULL,
    method = c("auto", "analytical", "simulation")
) {

  distribution <- match.arg(distribution)
  method <- match.arg(method)

  # ____________________________________________________________
  # 1. Input validation
  # ____________________________________________________________

  if (!is.numeric(T) || length(T) != 1 ||
      T < 1 || T != floor(T)) {
    stop("T must be a positive integer.")
  }

  if (!is.numeric(m) || any(m < 1 | m > T) ||
      any(m != floor(m))) {
    stop("m must contain integers between 1 and T.")
  }

  if (!is.numeric(theta) || length(theta) != 1 ||
      !is.finite(theta)) {
    stop("theta must be finite.")
  }

  if (!is.numeric(scale) || length(scale) != 1 ||
      !is.finite(scale) || scale <= 0) {
    stop("scale must be positive.")
  }

  if (distribution %in%
      c("weibull", "frechet", "reverse_weibull") &&
      (!is.finite(shape) || shape <= 0)) {
    stop("shape must be positive.")
  }

  if (distribution == "student" &&
      (!is.finite(df) || df <= 0)) {
    stop("df must be positive.")
  }

  # ____________________________________________________________
  # 2. Select method
  # ____________________________________________________________

  if (method == "auto") {
    method <- if (distribution == "gumbel") {
      "analytical"
    } else {
      "simulation"
    }
  }

  # ____________________________________________________________
  # 3. Analytical Gumbel case
  # ____________________________________________________________

  if (method == "analytical") {

    if (distribution != "gumbel") {
      stop(
        "Analytical Stirling-based formula is ",
        "implemented only for Gumbel innovations."
      )
    }

    if (theta <= 0) {
      stop(
        "The current analytical expression requires theta > 0. ",
        "Use simulation for theta <= 0."
      )
    }

    if (is.null(s)) {
      s <- stirling_second_kind_ldm(
        T = T,
        theta = theta,
        scale = scale
      )
    }

    u_t_LDM <- function(t) {

      z <- exp(-theta / scale)

      z * (1 - z^t) / (1 - z)
    }

    p <- prod(
      u_t_LDM(seq_len(T))
    )

    probabilities <- vapply(
      m,
      function(mm) {
        exp(-theta * T / scale) *
          s[T, mm] / p
      },
      numeric(1)
    )

    return(probabilities)
  }

  # ____________________________________________________________
  # 4. Innovation generator
  # ____________________________________________________________

  generate_innovations <- function(n) {

    switch(
      distribution,

      gumbel = {
        -scale * log(-log(runif(n)))
      },

      weibull = {
        stats::rweibull(
          n,
          shape = shape,
          scale = scale
        )
      },

      frechet = {
        scale * (-log(runif(n)))^(-1 / shape)
      },

      normal = {
        stats::rnorm(
          n,
          mean = 0,
          sd = scale
        )
      },

      student = {
        scale * stats::rt(
          n,
          df = df
        )
      },

      reverse_weibull = {
        -stats::rweibull(
          n,
          shape = shape,
          scale = scale
        )
      }
    )
  }

  # ____________________________________________________________
  # 5. Monte Carlo simulation
  # ____________________________________________________________

  if (!is.null(seed)) {
    set.seed(seed)
  }

  if (!is.numeric(n_sim) || length(n_sim) != 1 ||
      !is.finite(n_sim) || n_sim < 1 ||
      n_sim != floor(n_sim)) {
    stop("n_sim must be a positive integer.")
  }

  n_sim <- as.integer(n_sim)

  counts <- integer(n_sim)

  drift <- theta * seq_len(T)

  for (i in seq_len(n_sim)) {

    Y <- generate_innovations(T)

    X <- Y + drift

    # Upper record count
    running_max <- cummax(X)

    counts[i] <- 1L + sum(
      X[-1] > running_max[-T]
    )
  }

  # ____________________________________________________________
  # 6. Estimate record-count probabilities
  # ____________________________________________________________

  frequencies <- tabulate(
    counts,
    nbins = T
  )

  probabilities <- frequencies / n_sim

  probabilities[m]
}
# rec_count_dist_ldm = function(m,T,theta,scale=1,s=NA){  ## number of m, T, theta and Stirling matrix
#
#   u_t_LDM=function(t,theta,scale=1){
#     exp(-theta/scale) * (1-exp(-theta*t/scale)) / (1-exp(-theta/scale)) }
#
#   ## compute stirling matrix
#   if(is.na(s)[1] == TRUE) {
#     s=stirling_second_kind_ldm(T=T,theta=theta,scale=scale)}
#
#   p=(prod(u_t_LDM(t=1:T,theta=theta,scale=scale)))
#
#   return(exp(-theta*T/scale) * s[T,m]/ p)
# }

# YNM-Nevzorov -----------------

## rec_count_mean_ynm --------
### Expected number of records in YANG-Nevzorov process
#' Expected number of records in YANG-Nevzorov process
#'
#'The expected number of records in a YNM-Nevzorov process. It is distribution free, i.e. does not depend on the underlying distribution of the process.
#'@details
#' A YNM-Nevzorov process can be expressed as
#' \deqn{X_t = max\{Y_1, \cdots, Y_{\gamma^t}\}}
#' where \eqn{t} is the time, \eqn{Y_t} are idenpendent and identically distributed random vector.
#'
#'In fact, \eqn{F_{X_t}(x) = \{F_{Y_t}(x)\}^{\gamma^t}}, where \eqn{F(.)} is the cumulative distribution function
#'
#'The expected number is computed as
#'\deqn{E(N_T) = \sum_{t=1}^{T} \frac{\gamma^t (\gamma -1)}{\gamma  (\gamma^t -1)}}
#' @param T the length of the series
#' @param gamma The power of the process, \eqn{\gamma >= 1}
#'
#' @returns a value for the expected number of records
#' @export
#'
#' @examples
#' rec_count_mean_ynm (T=25, gamma=1.1)
#' # [1] 5.000207
rec_count_mean_ynm = function(T,gamma){
  s=0
  for(k in 1:T){
    #s[k] = (gamma^k * (gamma-1)) / (gamma* (gamma^k -1))
    s[k] = rec_rate_ynm(gamma,k) }

  return(sum(s))
}

## rec_count_var_ynm ------
#'  Variance of number of records in YANG-Nevzorov process
#'
#' The variance of number of records in a YANG-Nevzorov process.
#'@details
#' A YNM-Nevzorov process can be expressed as
#' \deqn{X_t = max\{Y_1, \cdots, Y_{\gamma^t}\}}
#' where \eqn{t} is the time, \eqn{Y_t} are idenpendent and identically distributed random vector.
#'
#'In fact, \eqn{F_{X_t}(x) = \{F_{Y_t}(x)\}^{\gamma^t}}, where \eqn{F(.)} is the cumulative distribution function
#'
#'The variance of number of records is computed as
#'\deqn{V(N_T) = \sum_{t=1}^{T} P_t - \sum_{t=1}^{T} (P_t)^2}
#'
#'where \eqn{P_t =  \frac{\gamma^t (\gamma -1)}{\gamma  (\gamma^t -1)}}

#' @param T the length of the series
#' @param gamma The power of the process, \eqn{\gamma >= 1}
#'
#' @returns a single value of the variance of number of records
#' @export
#'
#' @examples
#' rec_count_var_ynm(T=25, gamma=1.1)
#' # [1] 3.10049
rec_count_var_ynm = function(T, gamma){
  s=0; s2=0
  for(k in 1:T){
    s[k] = rec_rate_ynm(gamma,k)
    s2[k] =s[k]^2
  }
   return(sum(s)-sum(s2))
}

## heper ----
## helper function for computing
u_t_YNM = function(t, gamma) {(1-gamma^t)/(gamma^t * (1- gamma))}

# 'Weighted Stirling Numbers of the Second Kind (YANG-Nevzorov version)
#'
#' Stirling function of the second kind in the case of YANG-Nevzorov (YN) process.
#'
#' It is used later to compute the distribution of number of records
#'
#' Computes a triangular table of weighted Stirling numbers of the second kind
#' adapted for YNM's model with parameter \eqn{\gamma}.
#'
#'
#'@details
#'Each item of the matrix is computed as
#'\deqn{\prod_{t=1}^{T} u_t}
#'where \eqn{u_t = \frac{1-\gamma^t}{\gamma^t \times (1-\gamma)}}

#' \eqn{T} is the length of the process, \eqn{\gamma} is the YN power
#'
#' The recursion is:
#' \deqn{S(j,k) = S(j-1, k-1) + u_{j-1} S(j-1,k),}
#' with boundary conditions:
#' - \eqn{S(1,1) = 1}
#' - \eqn{S(j,1) = u_{j-1} S(j-1,1)}
#' - \eqn{S(j,j) = 1}
#'
#'
#' @param T the length of the series
#' @param gamma The power of the process, \eqn{\gamma >= 1}
#'
#' @returns  A \eqn{T \times T} lower triangular matrix of all combinations of Stirling number.
#' @export
#'
#' @examples
#' stirling_second_kind_ynm(T=5, gamma=1.1)
#' #          [,1]      [,2]     [,3]     [,4]   [,5]
#' # [1,]  1.0000000  0.000000  0.00000 0.000000    0
#' # [2,]  0.9090909  1.000000  0.00000 0.000000    0
#' # [3,]  1.5777611  2.644628  1.00000 0.000000    0
#' # [4,]  3.9236583  8.154560  5.13148 1.000000    0
#' # [5,] 12.4374688 29.772515 24.42066 8.301346    1
stirling_second_kind_ynm = function(T,gamma){  ## compute stirling number of second kind

  # Precompute u_t for efficiency
  t = 1:T
  u <- (1-gamma^t)/(gamma^t * (1- gamma))  #u_t_YNM

  # Initialize triangular matrix
  s <- matrix(0, nrow = T, ncol = T) ##S(T,m)= 0 for m>T upper diagonal
  s[1, 1] <- 1  ## first one is always 1

  # Fill table
  for (j in 2:T) {  ## rows are T, columns are m
    s[j, 1] <- u[j - 1] * s[j - 1, 1] ## since s(j,0)=0
    s[j, j] <- 1  ## diagonal is 1

    if (j > 2) {
      for (k in 2:(j - 1)) {
        s[j, k] <- s[j - 1, k - 1] + u[j - 1] * s[j - 1, k]
      }
    }
  }
  return(s)
}

## rec_count_dist_ynm ------
#' Distribution of number of records in YANG-Nevzorov (YN) process
#'
#'Distribution of the number of records YANG-Nevzorov (YN) process. The function computes the probability of observing \eqn{m} records in a process of length \eqn{T}.
#' @details
#' A YNM-Nevzorov process can be expressed as
#' \deqn{X_t = max\{Y_1, \cdots, Y_{\gamma^t}\}}
#' where \eqn{t} is the time, \eqn{Y_t} are idenpendent and identically distributed random vector.
#'
#'In fact, \eqn{F_{X_t}(x) = \{F_{Y_t}(x)\}^{\gamma^t}}, where \eqn{F(.)} is the cumulative distribution function
#'
#' It is computed as \eqn{P[N_T=m] = \gamma^{-T} * s[T,m] / \prod_{t=1}^{T} u_t }
#'
#'where \eqn{u_t = \frac{1-\gamma^t}{\gamma^t (1-\gamma)}}
#'
#' \eqn{T} is the length of the process, \eqn{\theta} is the LDM slope, \eqn{\beta} is the scale parameter of the \eqn{Gumbel} distribution
#' @param m the observed number of record
#' @param T the length of the series
#' @param gamma The power of the process, \eqn{\gamma >= 1}
#' @param s Optional. Precomputed Stirling matrix from
#'   \code{\link{stirling_second_kind_ynm}} (default = NA so it is recomputed internally).
#'
#' @returns Probability value \eqn{P(N_T = m)} less than one
#' @export
#'
#' @examples
#' rec_count_dist_ynm(m=5,T=25, gamma=1.1)
#'  # 0.2223667
#' rec_count_dist_ynm(m=5,T=25, gamma=1.1, s = stirling_second_kind_ynm(T=25,gamma=1.1))
#'  # 0.2223667
rec_count_dist_ynm <- function(m, T, gamma, s = NULL) {
  if (is.null(s)) {
    s <- stirling_second_kind_ynm(T = T, gamma = gamma)
  }

  # Precompute product of u_t
  t = 1:T
  u <- (1-gamma^t)/(gamma^t * (1- gamma))  #u_t_YNM
  p <- prod(u)

  return(s[T, m] / ((gamma^T) * p))
}


# Record count acceptance bounds --------------
#' Compute Record-Count Acceptance Bounds
#'
#' Computes lower and upper critical bounds for the number of records
#' expected under a ceratin record-generating model of length
#' \eqn{T}. The bounds define a two-sided acceptance region at
#' significance level \eqn{\alpha} and may be used in record-based
#' hypothesis tests.
#'
#' @details
#' Let \eqn{N_T} denote the total number of upper records observed in a
#' process of length \eqn{T}. The exact (or approximate) distribution of
#' \eqn{N_T} is obtained from \code{rec_count_stats()}.
#'
#' For each possible record count \eqn{m = 1,\ldots,T}, the function
#' computes:
#'
#' \deqn{P(N_T = m)}
#'
#' and constructs the cumulative distribution function:
#'
#' \deqn{ F(m)=P(N_T\le m) =\sum_{i=1}^{m} P(N_T=i).}
#'
#' The returned bounds correspond to the smallest record count whose
#' cumulative probability exceeds the lower and upper tail probabilities:
#'
#' \deqn{L = \min \{m : F(m)\ge \alpha\} }
#'
#' \deqn{U = \min \{m : F(m)\ge 1-\alpha\}.}
#'
#' Values of \eqn{N_T} falling outside the interval
#' \eqn{[L,U]} are considered unusually small or unusually large
#' under the DTRW model at significance level \eqn{\alpha}.
#'
#' \strong{for the Linear Drift Model (LDM)}
#'
#' The function computes the distribution of the number of records under the LDM,
#' using the Stirling numbers of the second kind (\code{stirling_second_kind_ldm}) and
#' the probability mass function \code{rec_count_dist_ldm}.
#' The cumulative distribution function (CDF) is then compared to the
#' desired quantile levels.
#'
#'
#' @param T Integer. Length of the random walk.
#'
#' @param model character of one of the record-generating processes "ldm", "iid", "ynm" or "dtrw".
#'
#' @param alpha Numeric significance level in \eqn{(0,0.5)}.
#' Default is \code{0.05}.
#' @param approximate logical. Optional for "dtrw"
#'
#' @param ... Additional model-specific parameters:
#'
#' \describe{
#'   \item{gamma}{Shape parameter for the Yule–Nielsen model ("ynm").}
#'
#'   \item{theta}{ Dependence parameter for the Linear Drift Model ("ldm").}
#'
#'   \item{scale}{Scale parameter for the Linear Drift Model ("ldm").Default is 1.}
#'
#'   \item{approximate}{Logical for the DTRW ("dtrw") If \code{TRUE}, uses the asymptotic approximation of the record-count distribution. If \code{FALSE}, uses the exact distribution whenever available.}
#'
#' }
#'
#' @return A named list containing:
#' \describe{
#'   \item{lower_bound}{
#'   Lower critical record count.
#'   }
#'
#'   \item{upper_bound}{
#'   Upper critical record count.
#'   }
#'
#'   \item{alpha}{
#'   Significance level used.
#'   }
#'
#'   \item{T}{
#'   Series length.
#'   }
#' }
#'
#' @seealso
#' \code{\link{test_dtrw_rec_count}},
#' \code{\link{rec_count_stats}}
#' \code{\link{test_ldm_rec_count}} for hypothesis testing of the number of records.
#' \code{\link{test_ynm_rec_count}} for hypothesis testing of the number of records.
#'
#' @examples
#' rec_count_bounds(
#'   T = 10,
#'   model = "dtrw",
#'   alpha = 0.05
#' )
#' # $lower_bound
#' # [1] 1
#' #
#' # $upper_bound
#' # [1] 8
#' #
#' # $alpha
#' # [1] 0.05
#' #
#' # $T
#' # [1] 10
#'
#' # DTRW
#' rec_count_bounds(
#'  T = 100,
#'    model = "dtrw"
#' )
#'
#' # IID
#' rec_count_bounds(
#'  T = 100,
#'  model = "iid"
#' )
#'
#' # YNM
#' rec_count_bounds(
#'  T = 100,
#'  model = "ynm",
#'  gamma = 0.5
#')
#'
#' # LDM
#' rec_count_bounds(
#'  T = 100,
#'  model = "ldm",
#'  theta = 2,
#'  scale = 1
#')
#' @export
rec_count_bounds <- function(
    T,
    model = c("dtrw", "ldm", "ynm", "iid"),
    alpha = 0.05,
    approximate = FALSE,
    ...
) {

  model <- match.arg(model)

  if (!is.numeric(T) || length(T) != 1 || T < 1)
    stop("'T' must be a positive integer.")

  if (!is.numeric(alpha) || alpha <= 0 || alpha >= 0.5)
    stop("'alpha' must lie in (0,0.5).")

  args <- list(...)

  prob <- switch(

    model,

    ## dtrw
    dtrw = sapply(
      1:T,
      function(m) {
        rec_count_stats(
          model = "dtrw",
          stat = "dist",
          T = T,
          m = m,
          approximate = approximate
        )
      }
    ),

    ## iid
    iid = sapply(
      1:T,
      function(m) {
        rec_count_stats(
          model = "iid",
          stat = "dist",
          T = T,
          m = m
        )
      }
    ),

    ## ynm
    ynm = {

      if (is.null(args$gamma))
        stop("'gamma' must be provided for model = \"ynm\".")

      sapply(
        1:T,
        function(m) {
          rec_count_dist_ynm(
            m = m,
            T = T,
            gamma = args$gamma
          )
        }
      )
    },

    ## ldm
    ldm = {

      if (is.null(args$theta))
        stop("'theta' must be provided for model = \"ldm\".")

      scale <- ifelse(
        is.null(args$scale),
        1,
        args$scale
      )

      S <- stirling_second_kind_ldm(
        T = T,
        theta = args$theta,
        scale = args$scale
      )

      sapply(
        1:T,
        function(m) {
          rec_count_dist_ldm(
            m = m,
            T = T,
            theta = args$theta,
            scale = args$scale,
            s = S,
            distribution = args$distribution,
            shape = args$shape,
            df = args$df,
            method = args$method
          )
        }
      )
    }
  )

  ## safeguard
  prob <- prob / sum(prob)   # safeguard

  cdf <- cumsum(prob)

  lower_bound <- which(cdf >= alpha / 2)[1]

  upper_bound <- which(cdf >= 1 - alpha / 2)[1]

  list(
    model = model,
    lower_bound = lower_bound,
    upper_bound = upper_bound,
    alpha = alpha,
    T = T
  )
}

# rec_count_bounds <- function(
#     T,
#     model = c("dtrw", "ldm", "ynm", "iid"),
#     alpha = 0.05,
#     approximate = FALSE
# ) {
#
#   model <- match.arg(model)
#
#   if (!is.numeric(T) || length(T) != 1 || T < 1)
#     stop("'T' must be a positive integer.")
#
#   if (!is.numeric(alpha) || alpha <= 0 || alpha >= 0.5)
#     stop("'alpha' must lie in (0, 0.5).")
#
#   prob <- sapply(
#     1:T,
#     function(m) {
#       rec_count_stats(
#         model = model,
#         stat = "dist",
#         T = T,
#         m = m,
#         approximate = approximate
#       )
#     }
#   )
#
#   cdf <- cumsum(prob)
#
#   lower_bound <- which(cdf >= alpha)[1]
#   upper_bound <- which(cdf >= (1 - alpha))[1]
#
#   list(
#     lower_bound = lower_bound,
#     upper_bound = upper_bound,
#     alpha = alpha,
#     T = T
#   )
# }

