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
#' \dontrun{
#' ecf_results <- ecf(rgamma(100, shape = 2, scale = 1), t = c(0, 0.5, 1))
#' # The ECF at t = 0 is always 1 + 0i
#' ecf_results[1]
#' }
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
#' @param thr  The threshold value for the CDF calculation.
#'
#' @return A numeric vector representing the cumulative probabilities.
#'
#' @seealso \code{\link[stats]{pgamma}}
gammaCDF <- function(x, par, thr) {
  # Transform the input to ensure it is above the threshold
  x <- pmax(0, x - thr)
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
#' @param thr  The threshold value for the CDF calculation.
#'
#' @return A numeric vector representing the weighted sum of the two
#'   Gamma cumulative probabilities: \eqn{w \cdot F_1(x) + (1-w) \cdot F_2(x)}.
biModalCDF <- function(x, par, thr) {
  x <- pmax(0, x - thr)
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
#' @importFrom numDeriv hessian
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
#' @param params Numeric vector of length 2 (alpha, beta) from the optimization.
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



#' Calculate Rainfall Quantiles (Return Levels) Including Threshold
#'
#' @description
#' Calculates the estimated total rainfall quantile for a given cumulative
#' probability. It supports both Single Gamma and Mixture Gamma magnitude models,
#' adding back the threshold to report absolute rainfall values rather than excesses.
#'
#' @details
#' Magnitude parameters are estimated on excesses over a threshold:
#' \eqn{Y = X - \text{thr} \sim \text{Gamma}(\alpha, \beta)}. This function computes
#' the quantile of the excess distribution \eqn{y_p} and restores the total magnitude
#' scale by adding back the threshold: \eqn{x_p = y_p + \text{thr}}.
#'
#' For Mixture Gamma models, the excess quantile \eqn{y_p} is solved numerically via:
#' \deqn{w \cdot F_1(y|\alpha_1, \beta_1) + (1-w) \cdot F_2(y|\alpha_2, \beta_2) - p = 0}
#'
#' @param params A named numeric vector containing the fitted parameters of the
#'   magnitude model (2 parameters for Single Gamma, 5 for Mixture Gamma).
#' @param p Numeric. Cumulative probability value between 0 and 1.
#' @param thr Numeric. Non-negative threshold value used during model fitting.
#'   Default is 0.
#'
#' @return A numeric value representing the total rainfall magnitude (quantile) \eqn{x_p}.
#'
#' @export
getQuantile <- function(params, p, thr = 0) {
  # Input checks
  if (p <= 0 || p >= 1) {
    stop("'p' must be a numeric probability strictly between 0 and 1.")
  }

  if (length(params) == 2) {
    # --- Single Gamma Distribution ---
    shape <- if (!is.na(params["shape"])) params["shape"] else params[1]
    scale <- if (!is.na(params["scale"])) params["scale"] else params[2]

    # Calculate excess quantile and restore original scale by adding threshold
    q_excess <- stats::qgamma(p, shape = shape, scale = scale)
    return(q_excess + thr)

  } else if (length(params) == 5) {
    # --- Mixture Gamma Distribution ---
    w  <- if (!is.na(params["w"])) params["w"] else params[1]
    a1 <- if (!is.na(params["alpha1"])) params["alpha1"] else params[2]
    b1 <- if (!is.na(params["beta1"])) params["beta1"] else params[3]
    a2 <- if (!is.na(params["alpha2"])) params["alpha2"] else params[4]
    b2 <- if (!is.na(params["beta2"])) params["beta2"] else params[5]

    # Objective function to find the root of the mixture CDF
    target <- function(y) {
      (w * stats::pgamma(y, shape = a1, scale = b1) +
         (1 - w) * stats::pgamma(y, shape = a2, scale = b2)) - p
    }

    # Dynamic upper bound determination for numerical root finding
    upper.bound <- max(stats::qgamma(0.9999, shape = a1, scale = b1),
                       stats::qgamma(0.9999, shape = a2, scale = b2))

    # Numerical root finding for the excess quantile y_p
    res <- stats::uniroot(target, lower = 0, upper = upper.bound, extendInt = "upX")

    # Restore original scale by adding threshold
    return(res$root + thr)

  } else {
    stop("Invalid length for 'params'. Expected 2 (Single Gamma) or 5 (Mixture Gamma).")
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
#' The log-likelihood is separable into an occurrence term and a magnitude term:
#' \deqn{\ell(\theta) = n_1 \log p + n_0 \log(1 - p) + \sum_i \log f(y_i)}
#' where \eqn{n_1} and \eqn{n_0} are the number of wet and dry days in the
#' \emph{original} series \code{x}, and \eqn{y_i} are the magnitude excesses.
#' When the magnitudes come from a declustered series, the occurrence term is
#' still computed on the full series, so the estimate of \eqn{p} (and its
#' standard error) always refers to the daily probability of rain. Because the
#' two terms share no parameters, the Hessian is block-diagonal and both blocks
#' can be interpreted separately.
#'
#' Numerical stability is ensured by bounding probabilities away from 0 and 1
#' and by preventing log(0) evaluations.
#'
#' @param theta Numeric vector of model parameters in transformed (unconstrained) space.
#' @param x Numeric vector of rainfall observations (the original, non-declustered
#'   series). Used to count wet and dry days for the occurrence term.
#' @param thr Numeric threshold below which observations are treated as no-rain events.
#' @param complex Logical. If \code{TRUE}, a two-component Gamma mixture is used
#'   for rainfall magnitude; otherwise a single Gamma distribution is used.
#' @param magnitude Optional numeric vector of magnitude excesses over \code{thr}
#'   (e.g., the peaks of a declustered series). If \code{NULL} (default), all
#'   wet-day excesses of \code{x} are used.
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
                   complex = FALSE,
                   magnitude = NULL) {
  # Occurrence: wet and dry day counts always from the original series
  n1 <- sum(x > thr, na.rm = TRUE)  # wet days
  n0 <- sum(x <= thr, na.rm = TRUE) # dry days

  # Magnitude: declustered excesses if provided, otherwise all wet-day excesses
  if (is.null(magnitude)) {
    magnitude <- x[!is.na(x) & x > thr] - thr
  }

  # Bernoulli parameter (rain occurrence probability)
  p <- plogis(theta[1])   # transform from logit scale to (0,1)

  # Numerical stability: avoid probabilities at exact boundaries
  p <- min(max(p, 1e-12), 1 - 1e-12)

  # Occurrence log-likelihood (Bernoulli): n1 * log(p) + n0 * log(1 - p)
  ll.occ <- n1 * log(p) + n0 * log(1 - p)

  # Magnitude log-likelihood
  x.idx <- magnitude
  if (length(x.idx) == 0) {
    ll.mag <- 0  # no contribution if no positive observations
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

    # Log-likelihood contribution from the magnitudes
    ll.mag <- sum(log(dens))
  }

  # Return negative log-likelihood
  return(-(ll.occ + ll.mag))
}


#' Cumulative Distribution Function for Single and Mixture Gamma Distributions
#'
#' Internal helper function for \code{returnPeriod} to calculate the cumulative
#' distribution function (CDF) for either a standard 2-parameter Gamma distribution
#' or a 5-parameter Mixture Gamma distribution.
#'
#' @param params A numeric vector containing the distribution parameters:
#'   \itemize{
#'     \item For single Gamma (length 2): \code{c(shape, scale)}
#'     \item For mixture Gamma (length 5): \code{c(w, alpha1, beta1, alpha2, beta2)},
#'           where \code{w} is the mixture weight, \code{alpha1} and \code{beta1} are
#'           the shape and scale for the first component, and \code{alpha2} and
#'           \code{beta2} for the second component.
#'   }
#' @param x A numeric vector of non-negative values (e.g., precipitation or discharge)
#'   at which to evaluate the cumulative probability.
#'
#' @return A numeric vector of the same length as \code{x} containing the calculated
#'   cumulative probabilities \eqn{P(X \le x)}.
#'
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



#' Calculate Return Period for a Given Precipitation Magnitude
#'
#' @description
#' Maps a precipitation magnitude (total rainfall amount) to its corresponding
#' return period based on a fitted magnitude distribution and event occurrence
#' frequency.
#'
#' @details
#' Since rainfall magnitudes are modeled as excesses over a given threshold
#' \eqn{Y = X - \text{thr} \sim \text{Gamma}(\alpha, \beta)}, the magnitude
#' \code{x} is first converted into an excess value \eqn{y = x - \text{thr}}.
#' The cumulative probability \eqn{F(y)} is then evaluated using the theoretical
#' CDF, and inverted via the Poisson process formula:
#' \deqn{RP = -\frac{1}{\lambda \cdot \ln(F(y))}}
#'
#' @param params A named numeric vector containing the fitted parameters of the
#'   magnitude model (Gamma or Mixture Gamma).
#' @param x.val Numeric. The total precipitation magnitude for which the return
#'   period is to be calculated.
#' @param lam Numeric. The rate parameter \eqn{\lambda}, representing the average
#'   number of wet events per scale period (e.g., per year or month).
#' @param thr Numeric. The non-negative threshold value used to define excess magnitudes.
#'   Default is 0.
#'
#' @return A numeric value representing the estimated return period.
#'
#' @seealso \code{\link{getProbability}}, \code{\link{returnPeriod}}
#'
rp.mapping <- function(params, x.val, lam, thr = 0) {
  # Convert total rainfall magnitude to excess over the threshold
  y <- x.val - thr

  # Return 0 if the evaluated rainfall is equal to or below the threshold
  if (y <= 0) {
    return(0)
  }

  # Compute cumulative probability of the excess amount F(y)
  p.y <- getProbability(params, y)

  # Numerical stability: clamp probability values away from exact 0 and 1
  p.y <- pmin(pmax(p.y, 1e-12), 1 - 1e-12)

  # Calculate return period via Poisson-Gamma inversion
  rp <- -1 / (lam * log(p.y))

  return(rp)
}
