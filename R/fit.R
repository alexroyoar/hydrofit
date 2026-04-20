#' Fit a Gamma-Bernoulli Mixture Model for Rainfall Data
#'
#' @description
#' This function fits a mixture model to rainfall data by separating the
#' occurrence of events (binary) from their magnitude (continuous). The
#' magnitude is modeled using a Gamma distribution, with parameters estimated
#' by minimizing the distance between the empirical and theoretical
#' characteristic functions.
#'
#' @param x A numeric vector representing daily rainfall observations.
#' @param thr A non-negative numeric value representing the threshold below
#'   which observations are considered "no rain" (dry days). Default is 0.1.
#' @param conf.method Character. Method for estimating the uncertainty of the 
#' parameters. Options are "bootstrap" for a non-parametric bootstrap approach or 
#' "sandwich" for a sandwich estimator based on the Hessian. Default is "bootstrap".
#' @param na.rm Logical. If missing values should be ignored. Default is TRUE.
#'
#' @details
#' The estimation process follows two steps:
#' 1. **Occurrence:** The probability of rain (\code{p_rain}) is estimated as the
#'    proportion of values in \code{x} strictly greater than \code{thr}.
#' 2. **Magnitude:** For values above the threshold, a Gamma distribution is
#'    fitted. Initial parameters (\eqn{\alpha_0, \beta_0}) are calculated
#'    using the Method of Moments. The final parameters are optimized using
#'    the Nelder-Mead algorithm by minimizing the squared difference between
#'    the empirical characteristic function (ECF) and the theoretical Gamma
#'    characteristic function.
#'
#' @return A list containing:
#' \itemize{
#'   \item \code{rain_prob}: Estimated probability of an event occurring.
#'   \item \code{magnitude_params}: A named vector with the fitted \code{shape}
#'     (\eqn{\alpha}) and \code{scale} (\eqn{\beta}) parameters.
#'   \item \code{vcov}: The variance-covariance matrix of the estimated parameters.
#'   \item \code{fitted_error}: The value of the objective function at the optimum.
#'   \item \code{convergence}: Logical; \code{TRUE} if the optimization converged.
#' }
#'
#' @note
#' This function requires an external helper function \code{ecf()} to compute
#' the empirical characteristic function and \code{objectiveFun.simple()}
#' for the optimization step.
#'
#' @export
#'
#' @examples
#' \dontrun{
#' rain_data <- rgamma(100, shape = 2, scale = 5)
#' rain_data[sample(1:100, 30)] <- 0 # Add some dry days
#' fit <- simpleFit(rain_data, thr = 0.05)
#' print(fit$magnitude_params)
#' }
simpleFit <- function(x, thr = 0.1, conf.method = c("bootstrap", "sandwich"),  na.rm = TRUE) {
  # Input checks
  if (!is.numeric(x)) {
    stop("x must be a numeric vector.")
  }
  if (thr < 0) {
    stop("Threshold must be non-negative.")
  }
  
  # Select the method for confidence interval estimation
  conf.method <- match.arg(conf.method)
  
  # Remove missing values
  if (na.rm) {
    x <- x[!is.na(x)]
  }
  
  # Mixture: Separation of occurrence (Bernoulli) and magnitude (Gamma)
  magnitude <- x[x > thr]
  n <- length(x)
  n.magnitude <- length(magnitude)
  
  # Probability of rainfall occurrence (p) is estimated as the proportion
  # of non-zero (or above threshold) entries
  p_rain <- n.magnitude / n
  
  # Selection of t values: smaller t values are more stable for estimation
  # t.grid <- seq(0.1, 1.5, length.out = 15)
  t.grid <- seq(0.05, 5.0, length.out = 30)
  
  # Extract moments for initialization
  mu <- mean(magnitude)
  sig2 <- var(magnitude)
  magnitudescal <- magnitude / mu
  
  # Computation of ECF for multiple t values at once
  phi_emp <- ecf(magnitudescal, t.grid)
  
  # Initial parameters for Gamma by Momentum Method
  # E[X] = alpha * beta, Var[X] = alpha * beta^2
  alpha_0 <- mu^2 / sig2
  beta_0 <- sig2 / mu
  
  # Initial parameters for Gamma by Momentum Method (on scaled data)
  # For scaled data, mu is 1, so: alpha = 1/var, beta = var
  var.scaled <- var(magnitudescal)
  alpha_0 <- 1 / var.scaled
  beta_0 <- var.scaled
  
  # Nelder-Mead optimization in the frequency domain using the squared distance
  # between the empirical and theoretical characteristic functions
  fit <- stats::optim(
    par = c(alpha_0, beta_0),
    t.grid = t.grid,
    phi_emp = phi_emp,
    fn = objectiveFun.simple,
    method = "Nelder-Mead",
    # method = "L-BFGS-B",
    # lower = c(1e-3, 1e-3),    
    hessian = TRUE
  )
  
  # alpha (shape) is scale-invariant
  # beta (scale) must be multiplied back by the original mean
  final.shape <- fit$par[1]
  final.scale <- fit$par[2] * mu
  
  # Compute the uncertainty of the parameters using the selected method
  if (conf.method == "bootstrap") {
    serror <- bootstrapError(magnitude, t.grid = t.grid, model = fit)
    se <- serror$se
    vcov <- serror$vcov
  } else {
    # Compute the standard error of the parameters
    serror <- standardError(
      model = fit,
      target.fun = objectiveFun.simple,
      t.grid = t.grid,
      phi_emp = phi_emp,
      dat = magnitudescal
    )
    se <- NULL
    vcov <- NULL
    
    # Re-scale the standard error for the scale parameter and adjust the covariance matrix accordingly
    if (!is.null(serror)) {
      se <- c(serror[["se"]][1], serror[["se"]][2] * mu)
      
      # Variance-covariance matrix of the parameters
      vcov <- serror[["vcov"]]
      vcov[1, 2] <- vcov[1, 2] * mu   # Cov(alpha, beta)
      vcov[2, 1] <- vcov[2, 1] * mu   # Cov(beta, alpha)
      vcov[2, 2] <- vcov[2, 2] * mu^2 # Var(beta)
      colnames(vcov) <- rownames(vcov) <- c("shape", "scale")
    }
  }
  
  # Create the final object
  res <- new(
    "HydroFit",
    rain_prob = p_rain,
    magnitude_params = c(shape = final.shape, scale = final.scale),
    se_params = se,
    vcov = vcov,
    fitted_error = fit$value,
    convergence = fit$convergence == 0
  )
  
  # return the results
  return(res)
  
}


#' Fit a Gamma-Bernoulli Mixture Model with a Bi-Modal Gamma Magnitude
#'
#' @description
#' This function fits a complex mixture model to rainfall data. It separates
#' dry days from wet days (Bernoulli) and models the wet days' magnitude using
#' a weighted sum of two Gamma distributions (a Double Gamma mixture).
#'
#' @param x A numeric vector of daily rainfall observations.
#' @param thr A non-negative numeric value representing the threshold for
#'   "no rain" (dry days). Default is 0.1.
#' @param conf.method Character. Method for estimating the uncertainty of the 
#' parameters. Options are "bootstrap" for a non-parametric bootstrap approach or 
#' "sandwich" for a sandwich estimator based on the Hessian. Default is "bootstrap".
#' @param na.rm Logical. If missing values should be ignored. Default is TRUE.
#'
#' @details
#' The function follows a two-stage estimation:
#' 1. **Occurrence:** Calculates the probability of rain (\code{p_rain}) as the
#'    fraction of values above \code{thr}.
#' 2. **Magnitude (Mixture):** Models the magnitude as:
#'    \eqn{f(x) = w \cdot Gamma(\alpha_1, \beta_1) + (1-w) \cdot Gamma(\alpha_2, \beta_2)}
#'
#' Optimization is performed in the frequency domain using the Empirical
#' Characteristic Function (ECF). The initial parameters for the two Gamma
#' components are derived from the Method of Moments, with the second
#' component initialized to represent the tail (lower shape, higher scale).
#'
#' @return A list containing:
#' \itemize{
#'   \item \code{rain_prob}: Estimated probability of an event occurring.
#'   \item \code{magnitude_params}: A named vector containing the five fitted
#'     parameters: \code{w} (weight), \code{alpha1}/\code{beta1} (primary component),
#'     and \code{alpha2}/\code{beta2} (tail component).
#'   \item \code{vcov}: The variance-covariance matrix of the estimated parameters.
#'   \item \code{fitted_error}: The value of the objective function at the optimum.
#'   \item \code{convergence}: Logical; \code{TRUE} if the \code{optim} algorithm
#'     converged successfully.
#' }
#'
#' @note
#' This function requires \code{ecf()}, \code{objectiveFun.complex()},
#' \code{t.grid}, and \code{phi_emp} to be accessible in the environment.
#'
#' @seealso \code{\link{simpleFit}}, \code{\link{ecf}}
#'
#' @export
complexFit <- function(x, thr = 0.1, conf.method = c("bootstrap", "sandwich"), na.rm = TRUE) {
  # Input checks
  if (!is.numeric(x)) {
    stop("x must be a numeric vector.")
  }
  if (thr < 0) {
    stop("Threshold must be non-negative.")
  }
  
  # Select the method for confidence interval estimation
  conf.method <- match.arg(conf.method)
  
  # Remove missing values
  if (na.rm) {
    x <- x[!is.na(x)]
  }
  
  # First Mixture: Separation of occurrence (Bernoulli) and magnitude (double Gamma)
  magnitude <- x[x > thr]
  n  <- length(x)
  n.magnitude <- length(magnitude)
  
  # Extract moments for initialization
  mu  <- mean(magnitude)
  sig2 <- var(magnitude)
  magnitude.scal <- magnitude / mu
  
  # Probability of rainfall occurrence (p) is estimated as the proportion
  # of non-zero (or above threshold) entries
  p_rain <- n.magnitude / n
  
  # Selection of t values: smaller t values are more stable for estimation
  # t.grid <- seq(0.1, 1.5, length.out = 15)
  t.grid <- seq(0.05, 5.0, length.out = 30)
  
  # Computation of ECF for multiple t values at once
  phi_emp <- ecf(magnitude.scal, t.grid)
  
  # Initial parameters for Gamma by Momentum Method for scaled params
  # E[X] = alpha * beta, Var[X] = alpha * beta^2
  # alpha_0 <- mu^2 / sig2
  # beta_0  <- sig2 / mu
  sig2.scal <- var(magnitude.scal)
  alpha_0 <- 1 / sig2.scal
  beta_0  <- sig2.scal
  
  # Optimization
  fit <- stats::optim(
    par = c(
      0.7,
      # Initial weight
      alpha_0,
      beta_0,
      # Principal Gamma
      alpha_0 / 2,
      beta_0 * 2  # Distribution tail (second Gamma)
    ),
    t.grid = t.grid,
    phi_emp = phi_emp,
    fn = objectiveFun.complex,
    method = "Nelder-Mead",
    # method = "L-BFGS-B",     
    # lower = c(1e-3, 1e-3),    
    hessian = TRUE
  )
  
  # Transform back the scale parameter into the original scale
  pars <- fit$par
  params <- c(
    w = pars[1],
    alpha1 = pars[2],
    beta1 = pars[3] * mu,
    alpha2 = pars[4],
    beta2  = pars[5] * mu
  )
  
  # Compute the uncertainty of the parameters using the selected method
  if (conf.method == "bootstrap") {
    serror <- bootstrapError(magnitude, t.grid = t.grid, model = fit)
    se <- serror$se
    vcov <- serror$vcov
  } else {
    # Compute the uncertainty of the parameters
    serror <- standardError(
      model = fit,
      target.fun = objectiveFun.complex,
      t.grid = t.grid,
      phi_emp = phi_emp,
      dat = magnitudescal
    )
    
    se <- NULL
    vcov <- NULL
    
    if (!is.null(serror)) {
      # Standard Errors re-scaling
      se <- serror[["se"]]
      se[3] <- se[3] * mu
      se[5] <- se[5] * mu
      names(se) <- c("se_w", "se_alpha1", "se_beta1", "se_alpha2", "se_beta2")
      
      # Variance-Covariance Matrix re-scaling
      v <- serror[["vcov"]]
      
      # Scale-related rows and columns
      idx <- c(3, 5)
      
      # Cross-covariances (Scale vs non-scale) -linear relationship-
      v[idx, -idx] <- v[idx, -idx] * mu
      v[-idx, idx] <- v[-idx, idx] * mu
      
      # Variances and Covariance between scales (beta1 vs beta2)
      v[idx, idx] <- v[idx, idx] * mu^2
      
      vcov <- v
      colnames(vcov) <- rownames(vcov) <- c("w", "alpha1", "beta1", "alpha2", "beta2")
    }
  }
  
  # Create the final object
  res <- new(
    "HydroFit",
    rain_prob = p_rain,
    magnitude_params = params,
    se_params = se,
    vcov = vcov,
    fitted_error = fit$value,
    convergence = fit$convergence == 0
  )
  
  # return the results
  return(res)
}
