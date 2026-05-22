#' Compute the Empirical Characteristic Function (ECF)
#'
#' @description
#' Calculates the empirical characteristic function (ECF) for a given dataset
#' over a grid of frequency values. This is the sample counterpart to the
#' theoretical characteristic function \eqn{\phi_X(t) = E[e^{itX}]}.
#'
#' @param data A numeric vector containing the observed sample data.
#' @param t A numeric vector of frequency values (real numbers) at which
#'   the ECF will be evaluated.
#'
#' @details
#' The ECF is defined as:
#' \eqn{\hat{\phi}_n(t) = \frac{1}{n} \sum_{j=1}^n \exp(itX_j)}
#' Using Euler's formula (\eqn{e^{ix} = \cos(x) + i\sin(x)}), the function
#' decomposes the calculation into real (cosine) and imaginary (sine) components
#' for numerical stability and efficiency.
#'
#' The function utilizes \code{\link[base]{outer}} to generate a matrix of
#' all products between \code{t} and \code{data}, allowing for vectorized
#' computation of the means.
#'
#' @return A complex vector of the same length as \code{t}, where each
#'   element represents the ECF evaluated at the corresponding frequency.
#'
#' @references
#' Parzen, E. (1962). On estimation of a probability density function and mode.
#' \emph{The Annals of Mathematical Statistics}.
#'
#' @examples
#' set.seed(123)
#' sample_data <- rnorm(50)
#' frequencies <- seq(0, 2, length.out = 10)
#' ecf_results <- ecf(sample_data, frequencies)
#'
#' # The ECF at t=0 is always 1 + 0i
#' ecf_results[1]
ecf <- function(data, t) {
  # t * x matrix
  args <- outer(t, data)

  # Mean of cosins + i * mean of sins
  phi_re <- rowMeans(cos(args))
  phi_im <- rowMeans(sin(args))

  # Return the complex ECF values
  return(phi_re + 1i * phi_im)
}

#' Log-MSE Objective Function for Gamma Fitting via ECF
#'
#' @description
#' Calculates the log-transformed Mean Squared Error (MSE) between the empirical
#' characteristic function (ECF) and the theoretical Gamma characteristic function.
#' This transformation is specifically designed to enhance the numerical stability
#' of the Hessian matrix during optimization.
#'
#' @param params A numeric vector of length 2: \code{c(alpha, beta)}, representing
#'   the shape (\eqn{\alpha}) and scale (\eqn{\beta}) parameters of the Gamma distribution.
#' @param t.grid A numeric vector of frequency values (\eqn{t}) at which the ECF is evaluated.
#' @param phi_emp A complex vector containing the pre-computed empirical characteristic function values.
#'
#' @details
#' The function evaluates the theoretical Gamma characteristic function:
#' \eqn{\phi_X(t) = (1 - it\beta)^{-\alpha}}.
#'
#' To improve optimization convergence and provide reliable standard errors, the objective
#' value is computed as:
#' \deqn{\mathcal{L}(\alpha, \beta) = \ln \left( \frac{1}{K} \sum_{k=1}^K | \hat{\varphi}(t_k) - \phi(t_k) |^2 + \epsilon \right)}
#' where \eqn{\epsilon = 10^{-10}} prevents logarithmic singularities. This log-transformation
#' "stretches" the surface of the loss function near the minimum, addressing the
#' "flatness" issue common in ECF methods.
#'
#' A heavy penalty (1e10) is returned if parameters are non-positive to enforce
#' the natural constraints of the Gamma distribution.
#'
#' @return A single numeric value representing the log of the mean squared distance
#'   in the complex plane.
#'
#' @note
#' For optimal results, this function should be used with scaled data (mean = 1)
#' to ensure the \code{t.grid} covers the most informative region of the
#' characteristic function.
#'
#' @seealso \code{\link{simpleFit}}, \code{\link{ecf}}
#'
objectiveFun.simple <- function(params, t.grid, phi_emp) {
  # Extract parameters
  alpha <- params[1]
  beta <- params[2]

  # Enforce positivity
  if (alpha <= 0 || beta <= 0)
    return(1e10)

  # Theoretical CF
  phi_teo <- (1 - 1i * t.grid * beta)^(-alpha)

  # Mean Squared Error (MSE)
  mse <- mean(Mod(phi_emp - phi_teo)^2)

  # Log-transformation to stabilize the Hessian (curvature)
  # Adding a tiny constant to avoid log(0)
  return(log(mse + 1e-10))
}


#' Objective Function for a Double Gamma Mixture Model
#'
#' @description
#' Calculates the log-transformed squared distance between the Empirical
#' Characteristic Function (ECF) and the theoretical mixture of two Gamma distributions.
#' This transformation stabilizes the Hessian matrix for reliable Standard Error
#' estimation.
#'
#' @param params A numeric vector of length 5: c(w, alpha1, beta1, alpha2, beta2).
#' @param t.grid A numeric vector of frequency values.
#' @param phi_emp A complex vector containing the empirical characteristic function values.
#'
#' @details
#' The function enforces strict boundary constraints for the mixture weight (0 < w < 1)
#' and the Gamma shape/scale parameters (alpha, beta > 0).
#'
#' @return A single numeric value representing the log of the Mean Squared Error (MSE).
#'
objectiveFun.complex <- function(params, t.grid, phi_emp) {
  # Extract parameters
  w <- params[1]
  alpha1 <- params[2]
  beta1 <- params[3]
  alpha2 <- params[4]
  beta2 <- params[5]

  # Constraints: weight must be (0,1) and parameters must be strictly positive
  if (w <= 0 || w >= 1 ||
      alpha1 <= 0 || beta1 <= 0 ||
      alpha2 <= 0 || beta2 <= 0) {
    return(1e10)
  }

  # Theoretical CF: Weighted mixture of two Gamma distributions
  phi_teo <- w * (1 - 1i * t.grid * beta1)^(-alpha1) +
    (1 - w) * (1 - 1i * t.grid * beta2)^(-alpha2)

  # Mean Squared Error (MSE) calculation in the complex plane.
  # Using mean() instead of sum() ensures the objective value is independent
  # of the number of points in t.grid.
  mse <- mean(Mod(phi_emp - phi_teo)^2)

  # The log transformation "stretches" the objective surface near the minimum.
  # This prevents a "flat" surface, providing a non-zero curvature (Hessian),
  # which is essential for calculating realistic Standard Errors.
  # A tiny constant (1e-10) is added to ensure numerical stability if MSE is near
  # zero.
  return(log(mse + 1e-10))
}


#' Cumulative Distribution Function of a Gamma Distribution
#'
#' @description
#' A wrapper around \code{\link[stats]{pgamma}} that accepts parameters
#' as a named numeric vector. This is used internally for consistency
#' across the fitting and plotting functions.
#'
#' @param x A numeric vector of values (e.g., rainfall magnitudes)
#'   at which to evaluate the CDF.
#' @param par A named numeric vector containing \code{"shape"} and \code{"scale"}.
#'
#' @return A numeric vector representing the cumulative probabilities.
#'
#' @seealso \code{\link[stats]{pgamma}}
gammaCDF <- function(x, par) {
  pgamma(x, shape = par["shape"], scale = par["scale"])
}

#' Cumulative Distribution Function of a Bi-modal Gamma Mixture
#'
#' @description
#' Calculates the cumulative probability of a mixture of two Gamma distributions
#' at specified points. This is particularly useful for assessing the fit
#' of models that capture both the "body" and the "tail" of rainfall distributions.
#'
#' @param x A numeric vector of values at which to evaluate the CDF.
#' @param par A named numeric vector containing:
#'   \itemize{
#'     \item \code{"w"}: Weight of the first Gamma component (0 to 1).
#'     \item \code{"alpha1"}, \code{"beta1"}: Shape and scale of the first component.
#'     \item \code{"alpha2"}, \code{"beta2"}: Shape and scale of the second component.
#'   }
#'
#' @return A numeric vector representing the weighted sum of the two
#'   Gamma cumulative probabilities: \eqn{w \cdot F_1(x) + (1-w) \cdot F_2(x)}.
biModalCDF <- function(x, par) {
  w <- par["w"]
  w * pgamma(x, shape = par["alpha1"], scale = par["beta1"]) +
    (1 - w) * pgamma(x, shape = par["alpha2"], scale = par["beta2"])
}



#' Compute Standard Errors and Variance-Covariance Matrix
#'
#' @description
#' Calculates the standard errors and the variance-covariance matrix for
#' parameters estimated via \code{stats::optim}. It employs a failover strategy
#' between the optimizer's Hessian and a high-precision numerical Hessian.
#'
#' @param model An object of class \code{optim} containing at least \code{par}
#' and optionally \code{hessian}.
#' @param target.fun The objective function that was minimized. The first
#' argument must be the parameter vector.
#' @param dat The magnitude scaled data used in the fitting process.
#' @param t.grid The grid of frequency values used in the ECF calculation.
#' @param ... Additional arguments passed to \code{target.fun} (e.g., \code{t.grid},
#' \code{phi_emp}).
#'
#' @details
#' The function first attempts to use the Hessian matrix returned by \code{optim}.
#' If missing, it computes a numerical Hessian using \code{numDeriv::hessian}
#' (Richardson extrapolation). The variance-covariance matrix is obtained by
#' inverting the Hessian (\eqn{H^{-1}}), which represents the Observed Fisher
#' Information in a likelihood context.
#'
#' @import numDeriv
#'
#' @return A list with two components:
#' \itemize{
#'   \item \code{se}: Numeric vector of standard errors (square root of the
#'   diagonal of the vcov matrix).
#'   \item \code{vcov}: The variance-covariance matrix.
#' }
#' Returns \code{NULL} if the Hessian is singular or non-invertible.
standardError <- function(model, target.fun, dat, t.grid = t.grid, ...) {
  # Obtain the Hessian matrix with stats::optim()
  H <- model$hessian

  # If it fails, try again with numDeriv (more precise)
  if (is.null(H)) {
    H <- tryCatch(
      numDeriv::hessian(target.fun, model$par, ...),
      error = function(e)
        NULL
    )
  }

  # # If we have a valid Hessian, calculate the variance-covariance matrix and SE
  # res <- tryCatch({
  #   v.cov <- solve(H)
  #   se <- sqrt(diag(v.cov))
  #   list(se = se, vcov = v.cov)
  # }, error = function(e)
  #   NULL) # If the Hessian is singular or cannot be inverted, return NULL
  # If we have a valid Hessian, calculate SE using the sandwich estimator for robustness
  res <- tryCatch({
    # Hessian inverted (curvature)
    H.inv <- solve(H)

    # Calculate the J matrix (variability of individual gradients)
    J <- Jmatrix(params = model$par,
                 magnitudescal = dat,
                 t.grid = t.grid)

    # Sandwich Estimator: Var = H^-1 %*% J %*% H^-1
    v.cov <- H.inv %*% J %*% H.inv

    # Standard errors are the square root of the diagonal of the variance-covariance matrix
    se <- sqrt(diag(v.cov))
    list(se = se, vcov = v.cov)
  }, error = function(e)
    NULL)

  # Return the results
  return(res)
}


#' Compute the Variability of the Score (J Matrix)
#'
#' @description
#' Calculates the J matrix (Outer Product of Gradients) for the ECF-based
#' pseudo-likelihood. This matrix represents the variability of the individual
#' gradients across observations.
#'
#' @param opt_params Numeric vector of length 2 (alpha, beta) from the optimization.
#' @param magnitudescal Numeric vector of scaled rainfall magnitudes.
#' @param t.grid Numeric vector of frequencies used for the ECF.
#'
#' @import numDeriv
#'
#' @details
#' This function uses a functional programming approach (\code{sapply}) and
#' numerical differentiation (\code{numDeriv}) to build the Jacobian matrix
#' of the log-loss function.
#'
#' @return A 2x2 variance-covariance matrix of the gradients (J).
#' @keywords internal
Jmatrix <- function(params, magnitudescal, t.grid) {
  # params: optimal parameters (alpha, beta) from optim()
  # magnitudescal: the vector of scaled rainfall magnitudes
  # t.grid: the frequencies used in the ECF

  n <- length(magnitudescal)

  # Use sapply to iterate over each observation.
  # For each x_i, we compute the individual ECF and then its gradient.
  # The result 'grads_list' will be a 2 x N_mag matrix.
  gradsl <- sapply(magnitudescal, function(xi) {
    # Compute the Empirical Characteristic Function for a single observation
    phi_i <- ecf(xi, t.grid)

    # Choose the appropriate objective function based on the type of fit
    if (length(params) == 2)
      func <- objectiveFun.simple
    else
      func <- objectiveFun.complex

    # Calculate the gradient of the log-objective function for this specific observation
    # evaluated at the optimal parameter values.
    numDeriv::grad(
      func = func,
      x = params,
      t.grid = t.grid,
      phi_emp = phi_i
    )
  })

  # Transpose to get an N_mag x 2 matrix (rows = observations, cols = parameters)
  grads <- t(gradsl)

  # Compute J as the average of the outer products of the individual gradients:
  # J = (1/n) * sum( grad_i %*% grad_i^T ) which is equivalent to (G^T %*% G) / n
  J <- (t(grads) %*% grads) / n

  return(J)
}



#' Quantile Function for Single and Mixture Gamma Distributions
#'
#' @description
#' Calculates the quantile (inverse CDF) for either a standard Gamma
#' distribution or a two-component Gamma mixture. This is a helper function
#' designed to be used within the Delta Method for uncertainty propagation.
#'
#' @param params A numeric vector of distribution parameters.
#'   If \code{length(params) == 2}, it is treated as a single Gamma (\code{shape, scale}).
#'   If \code{length(params) == 5}, it is treated as a mixture Gamma
#'   (\code{w, alpha1, beta1, alpha2, beta2}).
#' @param p Numeric. The cumulative probability (e.g., 0.98 for a 50-year return period).
#'
#' @details
#' For the single Gamma case, it wraps \code{stats::qgamma}. For the mixture
#' case, since no analytical inverse exists, it finds the root of the
#' cumulative distribution function (CDF) numerically using \code{stats::uniroot}.
#' The objective function for the root search is:
#' \deqn{f(x) = [w \cdot F_1(x|\alpha_1, \beta_1) + (1-w) \cdot F_2(x|\alpha_2, \beta_2)] - p}
#' where \eqn{p} is the target probability defined in the parent environment.
#'
#' @return A numeric value representing the rainfall magnitude (quantile)
#'   for the given parameters and probability.
#'
#' @note
#' This function relies on \code{p} being defined in the calling environment
#' (usually \code{Quantile}), which is standard for internal functions called
#' by \code{numDeriv::grad}.
#'
getQuantile <- function(params, p) {
  if (length(params) == 2) {
    # Case: Single Gamma (shape, scale)
    return(stats::qgamma(p, shape = params[1], scale = params[2]))
  } else {
    # Case: Mixture Gamma (w, alpha1, beta1, alpha2, beta2)
    w <- params[1]
    a1 <- params[2]
    b1 <- params[3]
    a2 <- params[4]
    b2 <- params[5]

    # Objective function for root finding: Mixed CDF - p
    target <- function(x) {
      (
        w * stats::pgamma(x, shape = a1, scale = b1) +
          (1 - w) * stats::pgamma(x, shape = a2, scale = b2)
      ) - p
    }

    # Search range: from 0 to a very high percentile of the dominant component
    upper.bound <- max(stats::qgamma(0.9999, a1, b1),
                       stats::qgamma(0.9999, a2, b2))

    res <- stats::uniroot(target,
                          lower = 0,
                          upper = upper.bound,
                          extendInt = "yes")
    return(res$root)
  }
}



#' Compute Standard Errors via Non-Parametric Bootstrap
#'
#' @description
#' Estimates the uncertainty of Gamma distribution parameters by repeatedly
#' resampling the input data with replacement. This method provides a robust
#' alternative to Hessian-based standard errors, especially when the objective
#' function surface is non-quadratic or numerically unstable.
#'
#' @param magnitude A numeric vector of observed values above the threshold.
#' @param n.iter Integer. The number of bootstrap resamples to perform. Default
#' is 100.
#' @param t.grid A numeric vector of frequency values for the Empirical Characteristic
#' Function.
#' @param alpha_0 Numeric. Initial guess for the shape parameter (alpha).
#' @param beta_0 Numeric. Initial guess for the scale parameter (beta).
#' @param model The fitted model object (from optim) to determine the case (simple
#' or complex).
#' @details
#' For each iteration, the function:
#' 1. Generates a bootstrap sample of the same size as the original data.
#' 2. Re-scales the sample by its mean for stability during ECF optimization.
#' 3. Re-estimates the shape and scale parameters.
#' 4. Back-transforms the scale parameter to the original units.
#'
#' @return A list containing:
#' \itemize{
#'   \item \code{se}: A numeric vector of standard errors for shape and scale.
#'   \item \code{vcov}: The variance-covariance matrix derived from the bootstrap
#'   distribution.
#' }
bootstrapError <- function(magnitude, n.iter = 100, t.grid, model) {
  # Determine if we are in the Simple (2 params) or Complex (5 params) case
  n.par <- length(model$par)

  if (n.par == 2) {
    c.names <- c("shape", "scale")
    fn <- objectiveFun.simple
  } else if (n.par == 5) {
    c.names <- c("w", "alpha1", "beta1", "alpha2", "beta2")
    fn <- objectiveFun.complex
  } else {
    stop("Model must have 2 or 5 parameters.")
  }

  # Initialize storage matrix
  bpars <- matrix(NA, nrow = n.iter, ncol = n.par)
  colnames(bpars) <- c.names

  for (i in 1:n.iter) {
    # Resample with replacement
    sample_i <- sample(magnitude,
                       size = length(magnitude),
                       replace = TRUE)
    mu_i <- mean(sample_i)
    scaled_i <- sample_i / mu_i

    # Re-compute ECF for this sample
    phi_emp_i <- ecf(scaled_i, t.grid)

    # Optimize using the global optimal parameters as starting points
    fit_i <- tryCatch({
      stats::optim(
        par = model$par,
        # We use the already fitted parameters as start
        fn = fn,
        t.grid = t.grid,
        phi_emp = phi_emp_i
      )
    }, error = function(e)
      list(par = rep(NA, n.par)))

    # Save and Back-transform parameters
    # Note: Only 'beta' parameters need to be multiplied by mu_i
    if (n.par == 2) {
      bpars[i, 1] <- fit_i$par[1]          # alpha (shape)
      bpars[i, 2] <- fit_i$par[2] * mu_i   # beta (scale)
    } else {
      bpars[i, 1] <- fit_i$par[1]          # w (weight)
      bpars[i, 2] <- fit_i$par[2]          # alpha1
      bpars[i, 3] <- fit_i$par[3] * mu_i   # beta1
      bpars[i, 4] <- fit_i$par[4]          # alpha2
      bpars[i, 5] <- fit_i$par[5] * mu_i   # beta2
    }
  }

  # Clean failed iterations
  bpars <- bpars[complete.cases(bpars), ]

  # Check if we have enough successful iterations
  if (nrow(bpars) < n.iter * 0.5) {
    warning("High failure rate in bootstrap iterations. Standard errors might be unreliable.")
  }

  # Calculate SE (Standard Deviation) and VCOV (Covariance matrix)
  se <- apply(bpars, 2, sd)
  vcov_mat <- cov(bpars)

  return(list(se = se, vcov = vcov_mat))
}


#' Negative Log-Likelihood for Rainfall Mixture Models
#'
#' @description
#' Computes the negative log-likelihood of a rainfall model that separates
#' occurrence (Bernoulli process) from magnitude (Gamma distribution or
#' mixture of two Gamma distributions).
#'
#' @details
#' The model assumes a two-part structure:
#' \itemize{
#'   \item A Bernoulli process governing rainfall occurrence with probability \eqn{p}.
#'   \item A continuous distribution for positive rainfall amounts:
#'     \itemize{
#'       \item A single Gamma distribution (simple model), or
#'       \item A mixture of two Gamma distributions (complex model).
#'     }
#' }
#'
#' The parameter vector \code{theta} is defined on an unconstrained scale:
#' \itemize{
#'   \item \code{theta[1]}: logit of rainfall probability \eqn{p}
#'   \item Simple model:
#'     \itemize{
#'       \item \code{theta[2]}: log(shape)
#'       \item \code{theta[3]}: log(scale)
#'     }
#'   \item Complex model:
#'     \itemize{
#'       \item \code{theta[2]}: logit of mixture weight \eqn{v}
#'       \item \code{theta[3:6]}: log(shape) and log(scale) for each Gamma component
#'     }
#' }
#'
#' Numerical stability is ensured by bounding probabilities away from 0 and 1
#' and by preventing log(0) evaluations.
#'
#' @param theta Numeric vector of model parameters in transformed (unconstrained) space.
#' @param x Numeric vector of rainfall observations.
#' @param thr Numeric threshold below which observations are treated as no-rain events.
#' @param complex Logical. If \code{TRUE}, a two-component Gamma mixture is used
#'   for rainfall magnitude; otherwise a single Gamma distribution is used.
#'
#' @return A single numeric value: the negative log-likelihood of the model.
#'
#' @details
#' This function is designed for numerical optimization (e.g., \code{optim}),
#' hence it returns the negative log-likelihood.
#'
#' @examples
#' \dontrun{
#' theta_init <- c(-1, 0, 0)
#' loglik(theta_init, x = rgamma(100, 2, 1), thr = 0.1, complex = FALSE)
#' }
#'
loglik <- function(theta,
                   x,
                   thr = 0.1,
                   complex = FALSE) {
  # Data separation into dry and wet observations
  x0 <- x <= thr # indicator for dry days (no rain)
  x1 <- x > thr # indicator for wet days (rain)
  x.idx <- x[x1] # positive rainfall amounts

  # Bernoulli parameter (rain occurrence probability)
  p <- plogis(theta[1])   # transform from logit scale to (0,1)

  # Numerical stability: avoid probabilities at exact boundaries
  p <- min(max(p, 1e-12), 1 - 1e-12)

  # Likelihood contribution from dry days
  # log P(X = 0) = log(1 - p), summed over all dry observations
  ll0 <- sum(x0) * log(1 - p)

  # Likelihood contribution from wet days
  if (length(x.idx) == 0) {
    ll1 <- 0  # no contribution if no positive observations
  } else {
    if (!complex) {
      # SIMPLE MODEL: single Gamma distribution
      alpha <- exp(theta[2]) # shape parameter (positive constraint)
      beta  <- exp(theta[3]) # scale parameter (positive constraint)

      # Gamma density for positive observations
      dens <- dgamma(x.idx, shape = alpha, scale = beta)

    } else {
      # COMPLEX MODEL: mixture of two Gamma distributions
      v <- plogis(theta[2]) # mixture weight in (0,1)
      alpha1 <- exp(theta[3])
      beta1  <- exp(theta[4])
      alpha2 <- exp(theta[5])
      beta2  <- exp(theta[6])

      # Component densities
      dens1 <- dgamma(x.idx, shape = alpha1, scale = beta1)
      dens2 <- dgamma(x.idx, shape = alpha2, scale = beta2)

      # Mixture density
      dens <- v * dens1 + (1 - v) * dens2
    }

    # Numerical stability: avoid log(0)
    dens <- pmax(dens, 1e-12)

    # Log-likelihood contribution from positive values
    ll1 <- sum(log(p) + log(dens))
  }

  # Return negative log-likelihood
  return(-(ll0 + ll1))
}


#' Probability Function for Single and Mixture Gamma Distributions
#' @description Helper for returnPeriod to calculate CDF and its gradient.
getProbability <- function(params, x) {
  if (length(params) == 2) {
    # Single Gamma: shape, scale
    return(stats::pgamma(x, shape = params[1], scale = params[2]))
  } else {
    # Mixture Gamma: w, alpha1, beta1, alpha2, beta2
    w <- params[1]
    return(w * stats::pgamma(x, shape = params[2], scale = params[3]) +
             (1 - w) * stats::pgamma(x, shape = params[4], scale = params[5]))
  }
}



#' Map Distribution Parameters to Return Period
#'
#' @description
#' An internal helper function that converts rainfall magnitude distribution
#' parameters into a chronological return period. This function is primarily
#' designed to be used as the objective function for numerical differentiation
#' (Delta Method) to estimate the uncertainty of a return period.
#'
#' @param params Numeric vector. The fitted parameters of the magnitude model.
#'    Can be length 2 (Single Gamma: \code{shape, scale}) or
#'    length 5 (Mixture Gamma: \code{w, alpha1, beta1, alpha2, beta2}).
#' @param thr Numeric. The rainfall magnitude (depth) for which the
#'    return period is being calculated.
#' @param lam Numeric. The adjusted rainfall frequency (\eqn{\lambda}) for the
#'    chosen time scale (e.g., \code{fit@rain_prob * 365.25} for annual scale).
#'
#' @details
#' The function first calculates the cumulative probability \eqn{p = F(x|\theta)}
#' using \code{\link{getProbability}}. It then applies the inverse of the
#' Poisson-process extreme value formula:
#' \deqn{RP = -\frac{1}{\lambda \cdot \log(p)}}
#'
#' To ensure numerical stability during optimization or differentiation,
#' probabilities are clamped to the interval \eqn{[10^{-12}, 1 - 10^{-12}]}
#' to avoid infinite values resulting from \eqn{\log(0)} or \eqn{\log(1)}.
#'
#' @return A numeric value representing the estimated return period.
#'
#' @seealso \code{\link{getProbability}}, \code{\link{InferenceRP}}
rp.mapping <- function(params, thr, lam) {
  p <- getProbability(params, thr)
  # Numerical stability: clamp p to avoid log(0) or log(1)
  p <- pmin(pmax(p, 1e-12), 1 - 1e-12)
  rp <- -1 / (lam * log(p))
  return(rp)
}


#' Root Mean Squared Error for Extreme Upper-Tail Quantiles
#'
#' @description
#' Computes the Root Mean Squared Error (RMSE) between the upper-tail quantiles
#' (from the 90th to the 100th percentile) of observed and predicted/simulated 
#' datasets. This metric isolates and evaluates model performance specifically 
#' for extreme events.
#'
#' @details
#' The function extracts sample quantiles for both the \code{obs} and \code{pre} 
#' vectors across a dense grid of probabilities from 0.90 to 0.99 with an increment 
#' of 0.005. The RMSE is then calculated over these paired quantile values.
#'
#' This approach is highly valuable in hydrology, as a model might exhibit a good
#' overall fit (e.g., low Kolmogorov-Smirnov statistic) but fail catastrophically
#' when simulating heavy or torrential rainfall events.
#'
#' @param obs A numeric vector of observed rainfall data (wet days only).
#' @param pre A numeric vector of predicted or simulated rainfall data. Must have
#'   the exact same length as \code{obs}.
#'
#' @return A single numeric value representing the upper-tail quantile RMSE,
#'   rounded to three decimal places.
#'
#' @seealso \code{\link{compareModels}}
#'
#' @examples
#' # Generate dummy observed and predicted data
#' set.seed(123)
#' observed <- rgamma(100, shape = 2, scale = 5)
#' predicted <- rgamma(100, shape = 1.8, scale = 5.2)
#'
#' # Calculate the extreme RMSE
#' rmse <- extremes.rmse(obs = observed, pre = predicted)
#' print(rmse)
extremes.rmse <- function(obs, pre) {
  # input checks
  if (length(obs) != length(pre)) {
    stop("Observed and predicted vectors must have the same length.")
  }
  
  # Percentiles to evaluate the RMSE at (e.g., 90th to 100th percentile)
  perc <- seq(0.9, 1, by = 0.005)
  
  # Initialize vectors to store quantiles for observed and predicted data
  obsq <- c()
  preq <- c()
  for (i in perc) {
    # Calculate the quantiles for observed and predicted data at the current percentile
    q.obs <- quantile(obs, probs = i, na.rm = TRUE)
    q.pre <- quantile(pre, probs = i, na.rm = TRUE)
    
    # Append the quantiles to the respective vectors
    obsq <- c(obsq, q.obs)
    preq <- c(preq, q.pre)
  }
  
  # Calculate the quantiles for observed and predicted data
  rmse <- sqrt(mean((obsq - preq)^2, na.rm = TRUE))
  
  return(round(rmse, 3))
}
