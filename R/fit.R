#' Fit a Gamma-Bernoulli Mixture Model for Rainfall Data
#'
#' @description
#' Fits a mixture model to rainfall data by separating event occurrence (Bernoulli)
#' from event magnitude (Gamma). To handle arbitrary threshold levels without bias,
#' magnitudes are modeled as excesses over the threshold: \eqn{Y = X - \text{thr}
#' \sim \text{Gamma}(\alpha, \beta)}.
#' Parameters are estimated in the frequency domain using the Empirical Characteristic
#' Function (ECF).
#'
#' @param x A numeric vector representing daily rainfall observations.
#' @param thr A non-negative numeric value representing the threshold for dry days.
#' Default is 0.1.
#' @param conf.method Character. Options: "bootstrap" or "sandwich". Default is
#' "bootstrap".
#' @param na.rm Logical. If missing values should be ignored. Default is TRUE.
#' @param use.decluster Logical. If TRUE, keeps only the cluster maximum of
#' consecutive wet days. Default is FALSE.
#'
#' @details
#' The estimation process follows two steps:
#' 1. *Occurrence:* The probability of rain (\code{p_rain}) is estimated as the
#'    proportion of values in \code{x} strictly greater than \code{thr}.
#' 2. *Magnitude:* For values above the threshold, a Gamma distribution is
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
simpleFit <- function(x,
                      thr = 0.1,
                      conf.method = c("bootstrap", "sandwich"),
                      na.rm = TRUE,
                      use.decluster = FALSE) {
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
  wet.days <- x[x > thr]
  n <- length(x)
  n.magnitude <- length(wet.days)

  # Probability of rainfall occurrence (p) is estimated as the proportion
  # of non-zero (or above threshold) entries
  p_rain <- n.magnitude / n

  # De-clustering (optional): If decluster is provided, apply a simple de-clustering
  if (use.decluster) {
    # if TRUE, we apply a simple de-clustering by keeping only the maximum value
    # in each cluster of consecutive wet days
    x.dec <- decluster(x, thr = thr)
    # Extract the magnitudes of the de-clustered wet days
    magnitude <- x.dec[x.dec > thr] - thr
  } else {
    # if FALSE, we use all the wet days without de-clustering
    magnitude <- wet.days - thr
  }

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
    thr = thr,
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
#' To handle arbitrary threshold levels without bias, magnitudes are modeled as
#' excesses over the threshold: \eqn{Y = X - \text{thr} \sim \text{Gamma}(\alpha, \beta)}.
#'
#' @param x A numeric vector of daily rainfall observations.
#' @param thr A non-negative numeric value representing the threshold for
#'   "no rain" (dry days). Default is 0.1.
#' @param conf.method Character. Method for estimating the uncertainty of the
#' parameters. Options are "bootstrap" for a non-parametric bootstrap approach or
#' "sandwich" for a sandwich estimator based on the Hessian. Default is "bootstrap".
#' @param na.rm Logical. If missing values should be ignored. Default is TRUE.
#' @param use.decluster Logical. If TRUE, applies a simple de-clustering by keeping
#' only the maximum value in each cluster of consecutive wet days. Default is FALSE.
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
#' @export
complexFit <- function(x,
                       thr = 0.1,
                       conf.method = c("bootstrap", "sandwich"),
                       na.rm = TRUE,
                       use.decluster = FALSE) {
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
  wet.days <- x[x > thr]
  n <- length(x)
  n.magnitude <- length(wet.days)

  # Probability of rainfall occurrence (p) is estimated as the proportion
  # of non-zero (or above threshold) entries
  p_rain <- n.magnitude / n

  # De-clustering (optional): If decluster is provided, apply a simple de-clustering
  if (use.decluster) {
    # if TRUE, we apply a simple de-clustering by keeping only the maximum value
    # in each cluster of consecutive wet days
    x.dec <- decluster(x, thr = thr)
    # Extract the magnitudes of the de-clustered wet days
    magnitude <- x.dec[x.dec > thr] - thr
  } else {
    # if FALSE, we use all the wet days without de-clustering
    magnitude <- wet.days - thr
  }

  # Extract moments for initialization
  mu  <- mean(magnitude)
  sig2 <- var(magnitude)
  magnitude.scal <- magnitude / mu

  # Selection of t values: smaller t values are more stable for estimation
  # t.grid <- seq(0.1, 1.5, length.out = 15)
  t.grid <- seq(0.05, 5.0, length.out = 30)

  # Computation of ECF for multiple t values at once
  phi_emp <- ecf(magnitude.scal, t.grid)

  # Initial parameters for Gamma by Momentum Method for scaled parameters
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
      dat = magnitude.scal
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
    thr = thr,
    magnitude_params = params,
    se_params = se,
    vcov = vcov,
    fitted_error = fit$value,
    convergence = fit$convergence == 0
  )

  # return the results
  return(res)
}



#' Maximum Likelihood Estimation for a Bernoulli–Gamma Rainfall Model
#'
#' @description
#' Estimates a simple rainfall model combining a Bernoulli process for
#' occurrence and a single Gamma distribution for rainfall magnitude using
#' maximum likelihood estimation (MLE).
#' To handle arbitrary threshold levels without bias,
#' magnitudes are modeled as excesses over the threshold: \eqn{Y = X - \text{thr}
#' \sim \text{Gamma}(\alpha, \beta)}.
#'
#' @details
#' The model assumes two components:
#' \itemize{
#'   \item A Bernoulli process governing rainfall occurrence with probability \eqn{p}.
#'   \item A Gamma distribution for positive rainfall amounts:
#'     \deqn{X \sim \text{Gamma}(\alpha, \beta)}
#' }
#'
#' Parameter estimation is performed via numerical optimization of the
#' negative log-likelihood using the BFGS algorithm.
#'
#' Standard errors are obtained from the inverse Hessian matrix and
#' transformed to the original parameter scale using the delta method.
#'
#' @param x Numeric vector of rainfall observations.
#' @param thr Numeric threshold below which observations are treated as dry days.
#' @param na.rm Logical. If \code{TRUE}, missing values are removed.
#' @param use.decluster Logical. If TRUE, applies a simple de-clustering by keeping
#' only the maximum value in each cluster of consecutive wet days. Default is FALSE.
#'
#' @return An object of class \code{HydroFit} containing:
#' \itemize{
#'   \item \code{rain_prob}: Estimated probability of rainfall occurrence.
#'   \item \code{magnitude_params}: Named vector of Gamma parameters (shape, scale).
#'   \item \code{se_params}: Standard errors of parameters (if available).
#'   \item \code{vcov}: Variance-covariance matrix of parameters (if available).
#'   \item \code{fitted_error}: Final value of the objective function.
#'   \item \code{convergence}: Logical indicating successful convergence.
#' }
#'
#' @details
#' Parameter vector structure in transformed space:
#' \itemize{
#'   \item \code{theta[1]}: logit of rainfall probability \eqn{p}
#'   \item \code{theta[2]}: log(shape)
#'   \item \code{theta[3]}: log(scale)
#' }
#'
#' Numerical stability is ensured by:
#' \itemize{
#'   \item Bounding probabilities away from 0 and 1
#'   \item Avoiding zero variance in initialization
#'   \item Using log-transforms for positive parameters
#' }
#'
#' @note
#' The delta method is used to propagate uncertainty from the transformed
#' parameter space to the natural parameter scale.
#'
#' @examples
#' \dontrun{
#' x <- rgamma(100, shape = 2, scale = 3)
#' x[sample(1:100, 20)] <- 0
#' fit <- simpleFitMLE(x, thr = 0.1)
#' print(fit$magnitude_params)
#' }
#'
#' @export
simpleFitMLE <- function(x, thr = 0.1, na.rm = TRUE, use.decluster = FALSE) {

  # Input checks
  if (!is.numeric(x)) {
    stop("x must be a numeric vector.")
  }
  if (thr < 0) {
    stop("Threshold must be non-negative.")
  }

  # Remove missing values if requested
  if (na.rm) {
    x <- x[!is.na(x)]
  }

  # Occurrence: Extract original positive observations above threshold
  wet.days <- x[x > thr]

  # Initial estimate for rain probability (Bernoulli part) using full series
  p0 <- mean(x > thr)

  # Avoid boundary values (0 or 1) for numerical stability
  p0 <- min(max(p0, 1e-6), 1 - 1e-6)

  # De-clustering (optional): If decluster is provided, apply a simple de-clustering
  if (use.decluster) {
    # if TRUE, we apply a simple de-clustering by keeping only the maximum value
    # in each cluster of consecutive wet days
    x.dec <- decluster(x, thr = thr)
    # Extract the magnitudes of the de-clustered wet days
    magnitude <- x.dec[x.dec > thr] - thr
  } else {
    # if FALSE, we use all the wet days without de-clustering
    x.dec <- x
    magnitude <- wet.days - thr
  }

  # Initial parameter estimation using method of moments
  mu <- mean(magnitude)
  sig2 <- var(magnitude)

  # Avoid zero variance (numerical stability)
  if (sig2 == 0)
    sig2 <- 1e-6

  # Method of moments for Gamma(shape, scale)
  alpha0 <- mu^2 / sig2
  beta0  <- sig2 / mu

  # Initial estimate for rain probability (Bernoulli part)
  p0 <- mean(x > thr)

  # Avoid boundary values (0 or 1) for numerical stability
  p0 <- min(max(p0, 1e-6), 1 - 1e-6)

  # Initial parameter vector in transformed space
  # (logit for probability, log for positive parameters)
  theta.init <- c(qlogis(p0), log(alpha0), log(beta0))

  # Maximum Likelihood Estimation via numerical optimization
  fit <- optim(
    theta.init,
    loglik,
    x = x.dec,
    thr = thr,
    complex = FALSE,
    method = "BFGS",
    hessian = TRUE
  )

  # Extract optimized parameters
  th <- fit$par

  # Back-transform parameters to original scale
  p <- plogis(th[1]) # Rain probability
  alpha <- exp(th[2]) # Gamma shape
  beta <- exp(th[3]) # Gamma scale

  # Store magnitude parameters
  params <- c(shape = alpha, scale = beta)

  # Standard Errors and Variance-Covariance Matrix
  se <- NULL
  v.cov <- NULL

  if (!is.null(fit$hessian)) {
    # Invert Hessian to obtain covariance matrix in transformed space
    vcov.theta <- try(solve(fit$hessian), silent = TRUE)

    if (!inherits(vcov.theta, "try-error")) {
      # Jacobian of the transformation (delta method)
      J <- matrix(0, 3, 3)
      J[1, 1] <- p * (1 - p) # derivative of logistic
      J[2, 2] <- alpha # derivative of exp
      J[3, 3] <- beta # derivative of exp

      # Transform covariance matrix to original parameter scale
      v.cov <- J %*% vcov.theta %*% t(J)

      # Standard errors
      se <- sqrt(diag(v.cov))
      names(se) <- c("p", "shape", "scale")

      # Label covariance matrix
      colnames(v.cov) <- rownames(v.cov) <- c("p", "shape", "scale")
    }
  }

  # Create the final object
  res <- new(
    "HydroFit",
    rain_prob = p,
    thr = thr,
    magnitude_params = params,
    se_params = se,
    vcov = v.cov,
    fitted_error = fit$value,
    convergence = fit$convergence == 0
  )

  # Return the results
  return(res)
}


#' Maximum Likelihood Estimation for a Bernoulli–Gamma Mixture Model
#'
#' @description
#' Estimates a rainfall model combining a Bernoulli process for occurrence
#' and a two-component Gamma mixture for rainfall magnitude using
#' maximum likelihood estimation (MLE).
#' To handle arbitrary threshold levels without bias,
#' magnitudes are modeled as excesses over the threshold: \eqn{Y = X - \text{thr}
#' \sim \text{Gamma}(\alpha, \beta)}.
#'
#' @details
#' The model assumes a two-stage structure:
#' \itemize{
#'   \item A Bernoulli process governing rainfall occurrence with probability \eqn{p}.
#'   \item A mixture of two Gamma distributions for positive rainfall amounts:
#'     \deqn{f(x) = w \cdot \Gamma_1(x) + (1 - w) \cdot \Gamma_2(x)}
#' }
#'
#' Parameter estimation is performed via numerical optimization of the
#' negative log-likelihood using the BFGS algorithm.
#'
#' Standard errors are obtained from the inverse Hessian matrix and
#' transformed to the original parameter scale using the delta method.
#'
#' @param x Numeric vector of rainfall observations.
#' @param thr Numeric threshold below which observations are treated as dry days.
#' @param na.rm Logical. If \code{TRUE}, missing values are removed.
#' @param use.decluster Logical. If TRUE, applies a simple de-clustering by keeping
#' only the maximum value in each cluster of consecutive wet days. Default is FALSE.
#'
#' @return An object of class \code{HydroFit} containing:
#' \itemize{
#'   \item \code{rain_prob}: Estimated probability of rainfall occurrence.
#'   \item \code{magnitude_params}: Named vector of fitted mixture parameters.
#'   \item \code{se_params}: Standard errors of parameters (if available).
#'   \item \code{vcov}: Variance-covariance matrix of parameters (if available).
#'   \item \code{fitted_error}: Final value of the objective function.
#'   \item \code{convergence}: Logical indicating successful convergence.
#' }
#'
#' @details
#' Parameter vector structure in transformed space:
#' \itemize{
#'   \item \code{theta[1]}: logit of rainfall probability \eqn{p}
#'   \item \code{theta[2]}: logit of mixture weight \eqn{w}
#'   \item \code{theta[3:6]}: log(shape) and log(scale) for each Gamma component
#' }
#'
#' Numerical stability is ensured by:
#' \itemize{
#'   \item Bounding probabilities away from 0 and 1
#'   \item Avoiding zero variance in initialization
#'   \item Using log-scale transformations for positive parameters
#' }
#'
#' @note
#' The Hessian matrix may be ill-conditioned in mixture models, which can
#' lead to unstable standard error estimates or failure of inversion.
#'
#' @examples
#' \dontrun{
#' x <- rgamma(200, shape = 2, scale = 5)
#' x[sample(1:200, 50)] <- 0
#' fit <- complexFitMLE(x, thr = 0.1)
#' print(fit$magnitude_params)
#' }
#'
#' @export
complexFitMLE <- function(x, thr = 0.1, na.rm = TRUE, use.decluster = FALSE) {

  # Input checks
  if (!is.numeric(x)) {
    stop("x must be a numeric vector.")
  }
  if (thr < 0) {
    stop("Threshold must be non-negative.")
  }

  # Remove missing values if requested
  if (na.rm) {
    x <- x[!is.na(x)]
  }

  # Occurrence: Extract original positive observations above threshold
  wet.days <- x[x > thr]

  # Initial estimate for rain probability (Bernoulli part) using full series
  p0 <- mean(x > thr)

  # Avoid boundary values (0 or 1) for numerical stability
  p0 <- min(max(p0, 1e-6), 1 - 1e-6)

  # De-clustering (optional): If decluster is provided, apply a simple de-clustering
  if (use.decluster) {
    # if TRUE, we apply a simple de-clustering by keeping only the maximum value
    # in each cluster of consecutive wet days
    x.dec <- decluster(x, thr = thr)
    # Extract the magnitudes of the de-clustered wet days
    magnitude <- x.dec[x.dec > thr] - thr
  } else {
    # if FALSE, we use all the wet days without de-clustering
    x.dec <- x
    magnitude <- wet.days - thr
  }

  # Initial parameter estimation using method of moments
  mu <- mean(magnitude)
  sig2 <- var(magnitude)

  # Avoid zero variance (numerical stability)
  if (sig2 == 0)
    sig2 <- 1e-6

  # Method of moments for Gamma(shape, scale)
  alpha0 <- mu^2 / sig2
  beta0 <- sig2 / mu

  # Initial estimate for rain probability (Bernoulli part)
  p0 <- mean(x > thr)
  p0 <- min(max(p0, 1e-6), 1 - 1e-6) # Avoid boundary values

  # Initial parameter vector in transformed space
  # (logit for probability, log for positive parameters)
  theta.init <- c(
    qlogis(p0),
    # p
    qlogis(0.5),
    # v
    log(alpha0),
    log(beta0),
    log(alpha0 / 2),
    log(beta0 * 2)
  )

  # Maximum Likelihood Estimation via numerical optimization
  fit <- optim(
    theta.init,
    loglik,
    x = x.dec,
    thr = thr,
    complex = TRUE,
    method = "BFGS",
    hessian = TRUE
  )

  # Extract optimized parameters
  th <- fit$par

  # Back-transform parameters to original scale
  p <- plogis(th[1]) # Rain probability
  v <- plogis(th[2]) # Mixture weight
  alpha1 <- exp(th[3]) # Gamma 1 shape
  beta1 <- exp(th[4]) # Gamma 1 scale
  alpha2 <- exp(th[5]) # Gamma 2 shape
  beta2 <- exp(th[6]) # Gamma 2 scale

  # Store magnitude parameters
  params <- c(
    w = v,
    alpha1 = alpha1,
    beta1 = beta1,
    alpha2 = alpha2,
    beta2 = beta2
  )

  # Standard Errors and Variance-Covariance Matrix
  se <- NULL
  v.cov <- NULL

  # Compute standard errors using the Hessian if available
  if (!is.null(fit$hessian)) {
    vcov.theta <- try(solve(fit$hessian), silent = TRUE)

    if (!inherits(vcov.theta, "try-error")) {
      # Jacobian 6x6
      J <- matrix(0, 6, 6)

      J[1, 1] <- p * (1 - p) # dp/deta_p
      J[2, 2] <- v * (1 - v) # dv/deta_v
      J[3, 3] <- alpha1
      J[4, 4] <- beta1
      J[5, 5] <- alpha2
      J[6, 6] <- beta2

      # Delta method
      v.cov <- J %*% vcov.theta %*% t(J)

      # Standard errors
      se <- sqrt(diag(v.cov))
      names(se) <- c("p", "w", "alpha1", "beta1", "alpha2", "beta2")

      colnames(v.cov) <- rownames(v.cov) <- c("p", "w", "alpha1", "beta1", "alpha2", "beta2")
    }
  }

  # Create the final object
  res <- new(
    "HydroFit",
    rain_prob = p,
    thr = thr,
    magnitude_params = params,
    se_params = se,
    vcov = v.cov,
    fitted_error = fit$value,
    convergence = fit$convergence == 0
  )

  # Return the results
  return(res)
}
