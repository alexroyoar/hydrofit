#' Simulate Daily Rainfall Series
#'
#' @description
#' Generates a synthetic rainfall series using a first-order Markov Chain for
#' occurrence and a Gamma distribution for magnitude.
#'
#' @param n Integer. Number of days to simulate.
#' @param p01 Numeric. Probability of a wet day following a dry day.
#' @param p11 Numeric. Probability of a wet day following a wet day.
#' @param alpha Numeric. Shape parameter of the Gamma distribution.
#' @param beta Numeric. Scale parameter of the Gamma distribution.
#' @param init Integer (0 or 1). Initial state (0 for dry, 1 for wet).
#'   Default is 0.
#'
#' @return A numeric vector of length \code{n} with simulated rainfall values.
#' @export
simulateRain <- function(n, p01, p11, alpha, beta, init = 0) {
  # Initialize the states vector
  states <- numeric(n)
  states[1] <- init
  
  # Simulation of the ocurrence using a Markov Chain
  for (i in 2:n) {
    U <- runif(1)
    if (states[i - 1] == 0) {
      # if today is dry, the decision of tomorrow's raining is subjected to p01
      states[i] <- if (U < p01)
        1
      else
        0
    } else {
      # If today rains, then the decision is made using p11
      states[i] <- if (U < p11)
        1
      else
        0
    }
  }
  
  # Simulation of the magnitude (only for days with states == 1)
  res <- numeric(n)
  n_wet_days <- sum(states)
  
  if (n_wet_days > 0) {
    res[states == 1] <- rgamma(n_wet_days, shape = alpha, scale = beta)
  }
  
  return(res)
}




#' Predict Quantiles with Uncertainty using the Delta Method
#'
#' @description
#' Estimates rainfall quantiles (return levels) for a given cumulative probability
#' and propagates parameter uncertainty using the Delta Method. This function
#' automatically detects if the input is a single Gamma or a Mixture Gamma model.
#'
#' @param fit A \code{HydroFit} object containing the estimated parameters,
#'   covariance matrix, etc.
#' @param p Numeric. The cumulative probability (0 < p < 1). For example,
#'   \code{p = 0.99} corresponds to a 100-event return period. To obtain annual
#'   or monthly return periods, use \code{\link{cumprob}} to calculate the
#'   appropriate \code{p}.
#'
#' @details
#' The function calculates the return level (quantile) \eqn{x_p}. By default,
#' the calculation is based on the daily event scale. If the user wishes to
#' obtain return levels for annual or monthly scales, the \code{p} argument
#' must be adjusted using the \code{\link{cumprob}} function, which accounts
#' for the average rainfall frequency (\eqn{\lambda}).
#'
#' For single Gamma models, it uses the analytical quantile function. For
#' Mixture Gamma models, it numerically solves:
#' \deqn{w \cdot F_1(x|\alpha_1, \beta_1) + (1-w) \cdot F_2(x|\alpha_2, \beta_2) - p = 0}
#'
#' Uncertainty is propagated via the Delta Method, which approximates the
#' variance of the quantile estimate by projecting the parameter covariance
#' matrix \eqn{\Sigma} through the gradient of the quantile function \eqn{g(\theta)}:
#' \deqn{Var(x_p) \approx \nabla g^T \cdot \Sigma \cdot \nabla g}
#'
#' @return An S4 object of class \code{\link{HydroQuantile}} containing the
#'   estimate, standard error, 95\% confidence interval, and model metadata.
#'
#' @seealso \code{\link{HydroFit}}, \code{\link{HydroQuantile}}
#'
#' @examples
#' \dontrun{
#' # Assuming 'fit_obj' is a HydroFit object from complexFit()
#' q_100 <- Quantile(fit_obj, p = 0.99)
#' show(q_100)
#' }
#'
#' @export
Quantile <- function(fit, p = 0.95) {
  # Input validation
  if (!inherits(fit, "HydroFit")) {
    stop("The 'fit' argument must be a 'HydroFit' object.")
  }
  if (!is.numeric(p) || p <= 0 || p >= 1) {
    stop("The 'p' argument must be a numeric value between 0 and 1.")
  }
  
  # Quantile function for the Gamma distribution given the fitted parameters
  theta_hat <- fit@magnitude_params
  v.cov <- fit@vcov
  qq <- getQuantile(theta_hat, p = p)
  npars <- length(theta_hat)
  
  # Jacobian of the quantile function
  grad_q <- numDeriv::grad(func = getQuantile, x = theta_hat, p = p)
  
  # Variance propagation using Delta Method
  varq <- t(grad_q) %*% v.cov %*% grad_q
  se_q <- sqrt(as.numeric(varq))
  
  # Return the results
  res <- new(
    "HydroQuantile",
    probability = p,
    return_period = 1 / (1 - p),
    estimate = qq,
    std_error = se_q,
    ci_95 = c(low = qq - 1.96 * se_q, high = qq + 1.96 * se_q),
    model_type = ifelse(npars == 5, "Mixture Gamma", "Single Gamma")
  )
  
  return(res)
}


#' Calculate Cumulative Probability for Return Periods
#'
#' @description
#' Facilitates the calculation of the cumulative probability argument (\code{p})
#' required by the \code{\link{Quantile}} function. It allows users to easily
#' translate annual or monthly return periods into the daily event scale used
#' by the rainfall models.
#'
#' @param rain_prob Numeric. The probability of a day being wet (0-1),
#'   typically extracted from a \code{HydroFit} object (\code{fit@rain_prob}).
#' @param rp Numeric. The return period value (e.g., 100).
#' @param scale Character. The time scale of the return period:
#'   \code{"annual"} (default) or \code{"monthly"}.
#'
#' @details
#' Since the magnitude models (Single or Mixture Gamma) are fitted on a daily
#' event basis, the \code{\link{Quantile}} function expects a probability \code{p}
#' relative to those events. This function uses the Poisson approximation for
#' extreme value processes to calculate that \code{p} based on the average
#' number of wet days in the specified \code{scale}:
#' \deqn{p = \exp(-1 / (rp \cdot \lambda))}
#' where \eqn{\lambda} is the average number of rain events per year or month.
#'
#' @return A numeric value representing the cumulative probability \eqn{p},
#'   ready to be used as an input for \code{\link{Quantile}}.
#'
#' @examples
#' \dontrun{
#' # Calculate the probability for a 100-year return period
#' p100 <- cumprob(fit@rain_prob, rp = 100, scale = "annual")
#'
#' # Use it to get the rainfall magnitude (Return Level)
#' Quantile(fit, p = p100)
#' }
#'
#' @export
cumprob <- function(rain_prob,
                    rp = 100,
                    scale = c("annual", "monthly")) {
  # Match the scale argument to allow short versions (e.g., "ann")
  scale <- match.arg(scale)
  
  # Input checks
  if (rain_prob <= 0 || rain_prob > 1) {
    stop("rain_prob must be between 0 and 1 (exclusive of 0).")
  }
  if (rp <= 0) {
    stop("rp must be a positive number.")
  }
  
  # Define the multiplier based on the temporal scale
  # 365.25 days/year or approx 30.44 days/month
  sc <- switch(scale, "annual"  = 365.25, "monthly" = 365.25 / 12)
  
  # Lambda calculation (average rain events per scale period)
  lambda <- rain_prob * sc
  
  # p critic calculation based on the Poisson aproximation for puntual processes
  # of extreme events
  p <- exp(-1 / (rp * lambda))
  
  return(p)
}



#' Compare Simple vs. Complex Gamma Mixture Models
#'
#' @description
#' Fits both a single Gamma (simpleFit) and a Double Gamma mixture (complexFit)
#' to the same dataset and compares them using the Pseudo-AIC based on the ECF
#' objective function value.
#'
#' @param x A numeric vector of rainfall observations.
#' @param ... Additional arguments passed to the fitting functions (e.g., thr).
#'
#' @return A data frame summarizing the Log-MSE, number of parameters,
#'   and the Pseudo-AIC for both models.
#'
#' @export
checkModels <- function(x, ...) {
  # Extract the threshold from the additional arguments, defaulting to 0.1 if not provided
  args <- list(...)
  thr <- if ("thr" %in% names(args))
    args$thr
  else
    0.1
  
  # Fit both models
  fit_s <- simpleFit(x, ...)
  fit_c <- complexFit(x, ...)
  
  # Define number of parameters (k)
  # Simple: alpha, beta (k=2) | Complex: w, a1, b1, a2, b2 (k=5)
  ks <- 2
  kc <- 5
  
  # Calculate Pseudo-AIC
  # AIC = 2k + n * log(MSE)
  n <- length(x[x > thr])
  aics <- 2 * ks + n * fit_s$fitted_error
  aicc <- 2 * kc + n * fit_c$fitted_error
  
  # Creates a dataframe to store the results
  results <- data.frame(
    Model = c("Simple Gamma", "Double Gamma Mixture"),
    Parameters = c(ks, kc),
    Log_MSE = c(fit_s$fitted_error, fit_c$fitted_error),
    Pseudo_AIC = c(aics, aicc),
    Converged = c(fit_s$convergence, fit_c$convergence)
  )
  
  # return the comparison
  return(results)
}



#' Probability Density Function of a Gamma Distribution
#'
#' @description
#' A wrapper around \code{\link[stats]{dgamma}} that accepts parameters
#' as a named vector.
#'
#' @param x Numeric vector of values at which to evaluate the density.
#' @param par A named numeric vector containing \code{"shape"} and \code{"scale"}.
#'
#' @return A numeric vector of the same length as \code{x}.
gammaDensity <- function(x, par) {
  dgamma(x, shape = par["shape"], scale = par["scale"])
}

#' Probability Density Function of a Bi-modal Gamma Mixture
#'
#' @description
#' Calculates the density of a mixture of two Gamma distributions at
#' specified points.
#'
#' @param x Numeric vector of values at which to evaluate the density.
#' @param par A named numeric vector containing \code{"w"} (weight of the
#'   first component), \code{"alpha1"}, \code{"beta1"} (parameters for
#'   the first Gamma), and \code{"alpha2"}, \code{"beta2"} (parameters for
#'   the second Gamma).
#'
#' @return A numeric vector representing the weighted sum of the two
#'   Gamma densities.
biModalGamma <- function(x, par) {
  w <- par["w"]
  w * dgamma(x, shape = par["alpha1"], scale = par["beta1"]) +
    (1 - w) * dgamma(x, shape = par["alpha2"], scale = par["beta2"])
}