
## Based on moments, number of records ---------------------
#' Estimation of \eqn{\theta} in LDM Process Based on Number of Records (with optional variance)
#'
#' Estimates the parameter \eqn{\theta} in the Linear Drift Model (LDM) process using
#' the number of records, if requested, it also computes the variance of the estimator.
#'
#' @details
#' An LDM process is defined as:
#' \deqn{ X_t = Y_t + \theta t, }
#' where \eqn{Y_t} are independent and identically distributed (i.i.d.) random variables.
#' The properties are studied when \eqn{Y_t} follows a \eqn{Gumbel(\alpha, \beta)} distribution.
#'
#' The estimation formula is given by:
#' \deqn{ \hat{\theta} = -\log\left(1 - \frac{N_T}{T} \right) }
#' where \eqn{N_T} is the number of records observed in the process \eqn{X_t}, and \eqn{T} is the length of the process.
#'
#'
#' The variance formula is given by:
#' \deqn{ V(\hat{\theta}) = \frac{1 - e^{-\theta / \text{scale}}}{e^{-\theta / \text{scale}}} }
#'
#' This estimator is known to be biased, and a bias-corrected version is provided in
#' \code{\link{estimate_ldm_moments_unbias}}.
#' @param X numeric vector representing the time series data.
#' @param variance Logical if to compute variance (default = TRUE)
#' @param scale positive Numeric. Default is 1. The scale parameter of the \eqn{Gumbel} underlying distribution used for variance computation.
#' @return A list with elements:
#'   \item{theta}{Estimate of \eqn{\theta}.}
#'   \item{variance}{Asymptotic variance (or NA if variance = FALSE or could not be computed).}
#' @export
#' @examples
#' Yt <- rnorm(25)
#' Xt <- Yt + 0.2 * (1:25)
#' rec_count(Xt)  # Number of records
#' estimate_ldm_moments(X = Xt)
#' estimate_ldm_moments(X = c(0.428,1.311,2.023,2.882,2.096,-0.197,1.339,
#' 1.748,1.418, 0.711, 1.999,3.598, 3.308, 3.942,2.025,3.282,4.043, 0.492,
#' 4.639, 1.408, 3.525, 5.398,  3.719, 3.741, 4.729))
#' # $theta
#' # [1] 0.4462871
#'
#' # $variance
#' # [1] 0.5625
estimate_ldm_moments <- function(X, variance = TRUE, scale=1) {
  if (!is.numeric(X) || length(X) < 4) stop("X must be a numeric vector of length >= 4.")
  # stopifnot(is.numeric(X), length(X) >= 4)
  # stopifnot(scale > 0)
  if (scale <= 0)
    stop("scale must be positive.")

	# estimator
    theta = -log(1 - rec_count(X) / length(X))
    var_theta = NA
	 # variance formula
  if(variance) {var_theta =  (1-exp(-theta/scale))/exp(-theta/scale) }
  return(list("param"= theta, "variance"=var_theta))
}


## Unbiased Moments -----------------------------

#' Bias-corrected estimator for theta in LDM (with optional variance)
#'
#' Compute a bias-corrected estimate of \eqn{\theta} for the Linear Drift Model (LDM)
#' based on the number of records (NT) estimator in \code{\link{estimate_ldm_moments}},
#' and optionally compute the
#' asymptotic variance of the bias-corrected estimator.
#' If requested (variance = TRUE), it computes the variance \eqn{\vartheta(\theta)}
#' for the unbiased estimator of \eqn{\theta} in the LDM process.
#'
#' The function calls the (unbiased) NT estimator routine "estimate_ldm_moments"
#' (which must return a list with \eqn{\theta} and optionally "variance"), applies the
#' analytical bias correction and — if requested — computes the variance using the
#' first order derivative formula and the variance of the original estimator.
#'
#' @details
#' The correction is computed based on the expected bias of the estimator.
#'
#' The variance formula is given by:
#'
#' \deqn{\vartheta(\theta) = \lambda(\theta) \left( \frac{d H_T(\theta)}{d \theta} \right)^2}
#'
#' where:
#'
#' \deqn{\frac{d H_T(\theta)}{d \theta} = 1 - \frac{d G_T(\theta)}{d \theta}}
#'
#' \deqn{= 1 - \frac{\frac{d P(\theta)}{d \theta}}{(1 - P(\theta))^2} \left[ \frac{1}{T} \sum_{t=1}^{T} P_t(\theta) - P(\theta) \right]}
#'
#' \deqn{+ \frac{1}{(1 - P(\theta))} \left[ \frac{1}{T} \sum_{t=1}^{T} \frac{d P_t(\theta)}{d \theta} - \frac{d P(\theta)}{d \theta} \right]}
#'
#' \deqn{+ \frac{\frac{d P(\theta)}{d \theta}}{(1 - P(\theta))^3} \left[ \frac{1}{T^2} \sum_{t=1}^{T} P_t(\theta) (1 - P_t(\theta)) + \left( \frac{1}{T} \sum_{t=1}^{T} P_t(\theta) - P(\theta) \right)^2 \right]}
#'
#' \deqn{+ \frac{1}{2 (1 - P(\theta))^2} \left[ \frac{1}{T^2} \sum_{t=1}^{T} \frac{d P_t(\theta)}{d \theta} - \frac{1}{T^2} \sum_{t=1}^{T} \frac{d^2 P_t(\theta)}{d \theta^2} \right]}
#'
#' \deqn{+ 2 \left( \frac{1}{T} \sum_{t=1}^{T} P_t(\theta) - P(\theta) \right) \left( \frac{1}{T} \sum_{t=1}^{T} \frac{d P_t(\theta)}{d \theta} - \frac{d P(\theta)}{d \theta} \right)}
#'
#'where \eqn{P(\theta) = 1-e^{-\theta}}, \eqn{P_t(\theta) = \frac{1-e^{-\theta}}{1-e^{-\theta t}}}, and \eqn{\lambda(\theta)} is the variance of the estimated paramter with bias in \code{\link{estimate_ldm_moments}}
#'
#' @param X Numeric vector. Observed series.
#' @param variance Logical. If TRUE (default) compute and return variance;
#' otherwise skip heavy computation.
#' @param scale Numeric. Scale parameter for the LDM (defualt = 1. theta is assumed to be in units such that
#'              the user may pass scaled theta; internally we treat theta/scale).
#' @return A list with elements:
#'   \item{theta}{Bias-corrected estimate of \eqn{\theta}.}
#'   \item{variance}{Asymptotic variance (or NA if variance = FALSE or could not be computed).}
#' @export
#' @examples
#' \dontrun{
#' Yt <- rnorm(25)
#' Xt <- Yt + 0.2 * (1:25)
#' rec_count(Xt)  # Number of records
#' res <- estimate_ldm_moments_unbias(Xt, variance = TRUE, scale = 1)
#' res$theta; res$variance
#' }
#' estimate_ldm_moments_unbias(X = c(0.428,1.311,2.023,2.882,2.096,-0.197,1.339,
#' 1.748,1.418, 0.711, 1.999,3.598, 3.308, 3.942,2.025,3.282,4.043, 0.492, 4.639,
#'  1.408, 3.525, 5.398,  3.719, 3.741, 4.729))
#'
#' # $theta
#' # [1] 0.3601306
#'
#' # $variance
#' # [1] 0.3116952
estimate_ldm_moments_unbias <- function(X, variance = TRUE, scale = 1) {

  if (!is.numeric(X) || length(X) < 4) stop("X must be a numeric vector of length >= 4.")
  if (scale <= 0)
    stop("scale must be positive.")

  T <- length(X)

  # --- 0. Obtain baseline NT estimate (assumes this function exists and returns list(theta, variance)) ---
  # Use variance = FALSE to avoid unnecessary computation inside that function if we will compute variance here
  if (!exists("estimate_ldm_moments", mode = "function")) {
    stop("Required helper function 'estimate_ldm_moments' not found in the environment.")
  }

  	## Obtain biased estimator
  Estimated <- estimate_ldm_moments(X = X, variance = TRUE, scale = scale)
  if (!is.list(Estimated) || is.null(Estimated$param)) {
    stop("estimate_ldm_moments must return a list with at least element $param.")
  }

  theta_biased <- Estimated$param
  # theta in this function is treated as theta_scaled = theta / scale (user said theta is theta/scale)
  # but to be explicit: treat input/returned theta on same scale as estimate_ldm_moments
  theta_scaled_biased <- theta_biased / scale

  # --- 1. Bias correction (vectorized) ---
  # Precompute P_t vector using your existing rec_rate_ldm implementation
  t_seq <- seq_len(T)
  P_t_vec <- rec_rate_ldm(t = t_seq, theta = theta_biased, scale = scale) # vector length T
  mean_P_t <- mean(P_t_vec)  # 1/T * sum P_t

  P_theta <- 1 - exp(-theta_scaled_biased)    # scalar
  # a and b as in your bias formula
  term1 <- (mean_P_t - P_theta) / (1 - P_theta)
  term2 <- 1 / (2 * (1 - P_theta)^2)

  # cc vector: rec_rate_ldm(theta,t)^2 + (mean_P_t - P_theta)^2
  term3 <- P_t_vec^2 + (mean_P_t - P_theta)^2
  term4<- mean_P_t / T - sum(term3) / (T^2)

  bias_est <- term1 + term2 * term4

  # bias corrected theta (on original scale returned by estimate_ldm_moments)
  theta_unbiased <- theta_biased - bias_est

  # If these theta values are supposed to be returned scaled or unscaled depends on estimate_ldm_moments contract
  # We return on the same scale as estimate_ldm_moments returned theta (consistent).

  # --- 2. Optional: compute variance of the unbiased estimator ---
  var_out <- NA_real_
  if (isTRUE(variance)) {
    # Use theta_scaled (theta / scale) for analytical derivatives
    theta_scaled <- theta_unbiased / scale

    # Basic scalars
    P_theta <- 1 - exp(-theta_scaled)
    dP_dtheta <- exp(-theta_scaled)     # d/dtheta P(theta)

    # Precompute commonly used arrays
    t_seq <- seq_len(T)
    exp_t_theta <- exp(t_seq * theta_scaled)
    denom <- exp_t_theta - 1
    # Avoid division by zero issues for very small denom
    if (any(denom == 0)) denom[denom == 0] <- .Machine$double.xmin

    # First derivative dP_t/dtheta (vectorized)
    # expression simplified from algebraic expression you provided
    dP_t <- ((exp_t_theta - t_seq * exp(theta_scaled) + t_seq - 1) *
               exp_t_theta * exp(-theta_scaled)) / (denom^2)

    # Second derivative d^2 P_t / dtheta^2 (vectorized)
    d2P_t <- -((exp(2 * t_seq * theta_scaled) +
                  (-t_seq^2 * exp(theta_scaled) + t_seq^2 + 2 * t_seq - 2) * exp_t_theta -
                  t_seq^2 * exp(theta_scaled) + t_seq^2 - 2 * t_seq + 1) *
                 exp_t_theta * exp(-theta_scaled)) / (denom^3)

    # Means: note these are 1/T * sum(...)
    mean_P_t <- mean(P_t_vec)           # 1/T * sum P_t
    mean_dP_t <- mean(dP_t)             # 1/T * sum dP_t
    mean_d2P_t <- mean(d2P_t)           # 1/T * sum d2P_t

    # dH/dθ (vectorized)
    # Compute derivative dH_T/dtheta using the formula (vectorized pieces)
    dH_T_dtheta <- 1 -
      (dP_dtheta / (1 - P_theta)^2) * (mean_P_t - P_theta) +
      (1 / (1 - P_theta)) * (mean_dP_t - dP_dtheta) +
      (dP_dtheta / (1 - P_theta)^3) * ((mean(P_t_vec * (1 - P_t_vec)) / T) + (mean_P_t - P_theta)^2) +
      (1 / (2 * (1 - P_theta)^2)) * (mean_dP_t / T - mean_d2P_t / T) +
      2 * (mean_P_t - P_theta) * (mean_dP_t - dP_dtheta)

	 # lambda = variance of biased NT estimator
    # lambda_theta: variance of the biased NT-estimator (obtained from estimate_ldm_moments if available)
    # If estimate_ldm_moments returned variance use it; otherwise fallback to analytical function if available.
    lambda_theta <- NA_real_
    if (!is.null(Estimated$variance) && is.numeric(Estimated$variance)) {
      lambda_theta <- Estimated$variance
    }  else {
      warning("Could not locate variance for the base NT estimator. Returning NA for final variance.")
      lambda_theta <- NA_real_
    }

    if (!is.na(lambda_theta)) {
      var_out <- as.numeric(lambda_theta * (dH_T_dtheta)^2)
    } else {
      var_out <- NA_real_
    }
  }

  return(list(param = theta_unbiased, variance = var_out))
}

## MLE -------------------------------------


#' Maximum Likelihood Estimation of θ Based on record indicator Series (with optional variance)
#'
#' Computes the Maximum Likelihood Estimate (MLE) of the parameter θ
#' for the Linear Drift Model (LDM), based on the record indicator series \eqn{\delta_t}.
#'
#' Optionally computes its analytical variance.
#'
#' @param X Numeric vector — the observed time series.
#' @param variance Logical. If TRUE, compute variance of θ. Default = TRUE.
#' @param scale Numeric. Scale parameter (default = 1).
#' @param min Lower bound for θ grid search space. Default = 0.0001.
#' @param max Upper bound for θ grid search space. Default = 5.
#' @param step Search grid step size (default = 0.01).
#' @param obs_type String. "all" if data provided is the whole series \eqn{X_t} or
#' "records" if the underlying series is \eqn{R_n}. In this case, the parameter
#'  record_times must be provided.
#' @param record_times Numeric vector of the occurence times of records. (Default is NULL).
#' Forced in case "obs_type" = "records"
#' @param T_value numerical, default is NULL. Original series length. must be supplied when
#' "obs_type" = "records"
#' @param assumption String. "gumbel" if using the MLE expression under Gumbel Assumption or "semiparametric"
#' to use robust Theil–Sen slope estimation from the complete series, with bootstrap variance.
#' @param n_boot Numerical. Default is 500. number of boot-strap in the case of semiparametric assumption.
#' @param seed Optional integer specifying the random seed for
#' reproducible Monte Carlo simulations. Default is \code{NULL}.
#'
#' @details
#' The log-likelihood is:
#' \deqn{
#' \log L(\theta) = N \log(1 - z) + (T - N) \log z - \log(1 - z^T)
#' - \sum_{t=2}^{T} \delta_t \log(1 - z^{t-1})
#' }
#' where \eqn{z = e^{-\theta}}, \eqn{N} is the number of records, \eqn{T} the series length,
#' and \eqn{\delta_t} are the record indicator values.
#'
#'
#'
#'
#' @return A list with:
#' \item{theta}{The MLE of θ.}
#' \item{variance}{Analytical variance (or NA if variance = FALSE).}
#'
#' @export
#' @examples
#' \dontrun{
#' Yt <- rnorm(25)
#' Xt <- Yt + 0.2 * (1:25)
#'
#' Xt = c(0.428,1.311,2.023,2.882,2.096,-0.197,
#' 1.339,  1.748,1.418, 0.711, 1.999,3.598, 3.308, 3.942,2.025,3.282,4.043,
#' 0.492, 4.639, 1.408, 3.525, 5.398,  3.719, 3.741, 4.729)
#'
#' estimate_ldm_mle_indicator (Xt, obs_type = "all", assumption = "gumbel")
#'
#' # equivalent to
#' estimate_ldm_mle_indicator (X = rec_values(Xt), record_times = rec_times(Xt),
#'     obs_type = "records", T_value =25,  assumption = "gumbel")
#'
#' # $param
#' # [1] 0.3278254
#' #
#' # $variance
#' # [1] 0.02127071
#' #
#' # $method
#' # [1] "gumbel_indicator_mle"
#' #
#' # $boundary
#' # [1] "interior"
#' #
#' # $logLik
#' # [1] -14.19133
#' #
#' # $T
#' # [1] 25
#' #
#' # $N
#' # [1] 9
#' #
#' # $record_times
#' # [1]  1  2  3  4 12 14 17 19 22
#'
#' # Semi-Paramteric
#' estimate_ldm_mle_indicator (X = Xt, obs_type = "all", T_value =25,  assumption = "semiparametric")
#'
#' # $param
#' # [1] 0.1436884
#' #
#' # $variance
#' # [1] 0.0006714251
#' #
#' # $method
#' # [1] "theil_sen_residual_bootstrap"
#' #
#' # $boundary
#' # [1] NA
#' #
#' # $logLik
#' # [1] NA
#' #
#' # $T
#' # [1] 25
#' #
#' # $N
#' # [1] 9
#' #
#' # $record_times
#' # [1]  1  2  3  4 12 14 17 19 22
#' }
estimate_ldm_mle_indicator <- function(
    X,
    variance = TRUE,
    scale = 1,
    min = 0.0001,
    max = 5,
    step = 0.01,
    obs_type = c("all", "records"),
    record_times = NULL,
    T_value = NULL,
    assumption = c("gumbel", "semiparametric"),
    n_boot = 500,
    seed = NULL
) {

  obs_type <- match.arg(obs_type)
  assumption <- match.arg(assumption)

  if (!is.numeric(X) || length(X) < 2 ||
      any(!is.finite(X))) {
    stop("X must contain at least two finite numeric observations.")
  }

  if (!is.numeric(scale) || length(scale) != 1L ||
      !is.finite(scale) || scale <= 0) {
    stop("scale must be positive.")
  }

  if (!is.numeric(min) || !is.numeric(max) ||
      length(min) != 1L || length(max) != 1L ||
      !is.finite(min) || !is.finite(max) ||
      min < 0 || max <= min) {
    stop("Require 0 <= min < max.")
  }

  if (!is.numeric(step) || length(step) != 1L ||
      !is.finite(step) || step <= 0) {
    stop("step must be positive.")
  }

  # ___________________________________________________________
  # 1. Construct record indicators
  # ___________________________________________________________

  if (obs_type == "all") {

    T <- length(X)

    delta <- as.integer(is_rec(X))

    if (length(delta) != T ||
        anyNA(delta) ||
        any(!delta %in% 0:1)) {
      stop("is_rec(X) must return a binary vector of length T.")
    }

    record_times <- which(delta == 1L)

  } else {

    if (is.null(record_times) || is.null(T_value)) {
      stop(
        "record_times and T_value are required ",
        "when obs_type = 'records'."
      )
    }

    T <- T_value

    if (!is.numeric(T) || length(T) != 1L ||
        !is.finite(T) || T != floor(T) ||
        T < 2) {
      stop("T_value must be an integer >= 2.")
    }

    if (!is.numeric(record_times) ||
        length(record_times) != length(X) ||
        any(!is.finite(record_times)) ||
        any(record_times != floor(record_times)) ||
        any(record_times < 1) ||
        any(record_times > T) ||
        is.unsorted(record_times, strictly = TRUE) ||
        record_times[1] != 1) {
      stop(
        "record_times must be strictly increasing integers ",
        "starting at 1 and not exceeding T_value."
      )
    }

    delta <- integer(T)
    delta[record_times] <- 1L
  }

  N <- sum(delta)

  if (T < 4) {
    stop("The original series must contain at least 4 observations.")
  }

  # ___________________________________________________________
  # 2. Gumbel record-indicator MLE
  # ___________________________________________________________

  if (assumption == "gumbel") {

    # theta is in the original observation scale.
    # eta = theta / scale is the standardized drift.

    logLik <- function(theta) {

      eta <- theta / scale

      if (!is.finite(eta) || eta < 0)
        return(-Inf)

      k_rec <- record_times[record_times >= 2]

      # Continuous limit at theta = 0
      if (eta == 0) {
        return(-sum(log(k_rec)))
      }

      logz <- -eta

      log_one_minus_power <- function(k) {
        log(-expm1(k * logz))
      }

      N * log(-expm1(logz)) +
        (T - N) * logz -
        log_one_minus_power(T) -
        sum(log_one_minus_power(k_rec - 1))
    }

    opt <- optimize(
      f = logLik,
      interval = c(min, max),
      maximum = TRUE,
      tol = step
    )

    candidates <- c(min, opt$maximum, max)

    ll <- vapply(
      candidates,
      logLik,
      numeric(1)
    )

    theta_hat <- candidates[which.max(ll)]

    boundary <- if (theta_hat == min) {
      "lower"
    } else if (theta_hat == max) {
      "upper"
    } else {
      "interior"
    }

    var_out <- NA_real_

    if (isTRUE(variance) && boundary == "interior") {

      # Expected Fisher information in standardized theta.
      eta <- theta_hat / scale

      a <- exp(-2 * eta) /
        (-expm1(-eta))^2

      b <- sum(
        rec_rate_ldm(
          theta = eta,
          t = seq_len(T),
          scale = 1
        )
      )

      zT <- exp(-T * eta)

      cc <- T * zT * (T + zT - 1) /
        (-expm1(-T * eta))^2

      k <- seq.int(2L, T)

      zk <- exp(-eta * (k - 1))

      d_t <- (k - 1) * zk *
        ((k - 2) + zk) *
        rec_rate_ldm(
          theta = eta,
          t = k,
          scale = 1
        ) /
        (-expm1(-eta * (k - 1)))^2

      information <- a * b + T - b - cc - sum(d_t)

      if (is.finite(information) && information > 0) {
        # Transform variance back to the original theta scale
        var_out <- scale^2 / information
      }
    }

    return(list(
      param = theta_hat,
      variance = var_out,
      method = "gumbel_indicator_mle",
      boundary = boundary,
      logLik = max(ll),
      T = T,
      N = N,
      record_times = record_times
    ))
  }

  # ___________________________________________________________
  # 3. Semiparametric estimator
  # ___________________________________________________________

  # This method uses the complete observations.
  # Record values alone do not generally identify
  # the physical drift without additional assumptions.

  if (obs_type == "records") {
    stop(
      "The semiparametric drift estimator requires the complete ",
      "series (obs_type = 'all'). With record-only data, ",
      "use assumption = 'gumbel' or a record-time trend test."
    )
  }

  if (!is.numeric(n_boot) || length(n_boot) != 1L ||
      !is.finite(n_boot) || n_boot < 2 ||
      n_boot != floor(n_boot)) {
    stop("n_boot must be an integer >= 2.")
  }

  # Model: X_t = intercept + theta*t + epsilon_t
  # Theil-Sen slope estimator

  time <- seq_len(T)

  slope_fun <- function(y) {

    pair <- utils::combn(seq_along(y), 2)

    slopes <- (
      y[pair[2, ]] - y[pair[1, ]]
    ) / (
      pair[2, ] - pair[1, ]
    )

    median(slopes)
  }

  theta_hat <- slope_fun(X)

  var_out <- NA_real_

  if (isTRUE(variance)) {

    if (!is.null(seed))
      set.seed(seed)

    intercept_hat <- median(X - theta_hat * time)

    residuals <- X - intercept_hat - theta_hat * time

    boot_theta <- replicate(n_boot, {

      # Residual bootstrap under iid innovations
      e_boot <- sample(
        residuals,
        size = T,
        replace = TRUE
      )

      X_boot <- intercept_hat + theta_hat * time + e_boot

      slope_fun(X_boot)
    })

    var_out <- stats::var(boot_theta)
  }

  list(
    param = theta_hat,
    variance = var_out,
    method = "theil_sen_residual_bootstrap",
    boundary = NA_character_,
    logLik = NA_real_,
    T = T,
    N = N,
    record_times = record_times
  )
}
# estimate_ldm_mle_indicator <- function(X, variance = TRUE, scale = 1, min = 0.0001,
#                                        max = 5, step = 0.01) {
#   if (!is.numeric(X) || length(X) < 4)
#     stop("X must be a numeric vector with length > 4.")
#   if (scale <= 0)
#     stop("scale must be positive.")
#
#   # --- Basic quantities ---
#   T <- length(X)
#   delta <- is_rec(X)        # Record indicator sequence
#   N <- rec_count(X)        # Total number of records
#
#   # --- Grid search for θ (vectorized, fast) ---
#   theta_grid <- seq(min, max, by = step)
#   z_grid <- exp(-theta_grid)
#
#   # Vectorized log-likelihood computation for each z
#   logL_values <- sapply(z_grid, function(z) {
#     term1 <- N * log(1 - z)
#     term2 <- (T - N) * log(z)
#     term3 <- -log(1 - z^T)
#     term4 <- -sum(delta[-1] * log(1 - z^(1:(T - 1))))
#     return(term1 + term2 + term3 + term4)
#   })
#
#   # Find MLE
#   theta_hat <- theta_grid[which.max(logL_values)]
#
#   # --- Compute variance if requested ---
#   var_out <- NA_real_
#   if (isTRUE(variance)) {
#     # Work in scaled parameterization
#     theta_scaled <- theta_hat / scale
#
#     # --- Terms for variance formula ---
#     a <- exp(-2 * theta_scaled) / (1 - exp(-theta_scaled))^2
#     b <- sum(rec_rate_ldm(theta = theta_scaled, t = 1:T, scale = 1))
#
#     cc <- T * exp(-T * theta_scaled) * (T + exp(-T * theta_scaled) - 1) /
#       (1 - exp(-T * theta_scaled))^2
#
#     # Function d(t, θ)
#     d_t <- (2:T - 1) * exp(-theta_scaled * (2:T - 1)) *
#       ((2:T - 2) + exp(-theta_scaled * (2:T - 1))) *
#       rec_rate_ldm(theta = theta_scaled, t = 2:T, scale = 1) /
#       (1 - exp(-theta_scaled * (2:T - 1)))^2
#
#     dd <- sum(d_t)
#
#     var_out <- (a * b + T - b - cc - dd)^(-1)
#   }
#
#   return(list(param = theta_hat, variance = var_out))
# }

