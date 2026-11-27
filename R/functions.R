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
  n.wet_days <- sum(states)

  if (n.wet_days > 0) {
    res[states == 1] <- rgamma(n.wet_days, shape = alpha, scale = beta)
  }

  return(res)
}




#' Predict Quantiles with Uncertainty using the Delta Method
#'
#' @description
#' Estimates rainfall quantiles (return levels) for a given cumulative probability
#' and propagates parameter uncertainty using the Delta Method. This function
#' automatically detects if the input is a single Gamma or a Mixture Gamma model.
#' Automatically retrieves the model threshold from the fitted object.
#'
#' @param fit A \code{HydroFit} object containing the estimated parameters,
#'    covariance matrix, and rainfall frequency.
#' @param p Numeric. The cumulative probability (0 < p < 1). Use \code{\link{cumprob}}
#'    to calculate the appropriate \code{p} for a specific return period.
#' @param scale Character. The time scale for reporting the return period:
#'    \code{"annual"} (default), \code{"monthly"}, or \code{"daily"}.
#'
#' @details
#' The function calculates the return level (quantile) \eqn{x_p}. Quantiles are
#' calculated on the excess scale and automatically shifted back
#' using the threshold stored in \code{fit@thr} (\eqn{x_p = y_p + \text{thr}}).
#' While the underlying magnitude models are event-based, the reported \code{return_period}
#' in the output is adjusted using the average rainfall frequency (\eqn{\lambda})
#' and the chosen \code{scale} to ensure chronological consistency.
#'
#' For Mixture Gamma models, the quantile is found numerically by solving:
#' \deqn{w \cdot F_1(x|\alpha_1, \beta_1) + (1-w) \cdot F_2(x|\alpha_2, \beta_2) - p = 0}
#'
#' Uncertainty is propagated via the Delta Method:
#' \deqn{Var(x_p) \approx \nabla g^T \cdot \Sigma \cdot \nabla g}
#' where \eqn{\nabla g} is the gradient of the quantile function.
#'
#' @return An S4 object of class \code{\link{HydroQuantile}} containing:
#' \itemize{
#'   \item \code{estimate}: The rainfall magnitude (return level).
#'   \item \code{return_period}: The calculated RP in the selected scale.
#'   \item \code{std_error}: Standard error via Delta Method.
#'   \item \code{ci_95}: 95\% Confidence Interval.
#' }
#'
#' @seealso \code{\link{HydroFit}}, \code{\link{cumprob}}
#'
#' @importFrom numDeriv grad
#'
#' @examples
#' \dontrun{
#' x <- simulateRain(10000, p01 = 0.3, p11 = 0.6, alpha = 0.8, beta = 8)
#' fit <- simpleFitMLE(x, thr = 0.1)
#'
#' # Standard workflow for a 100-year return level:
#' p_100 <- cumprob(fit@rain_prob, rp = 100, scale = "annual")
#' q_100 <- Quantile(fit, p = p_100, scale = "annual")
#' print(q_100)
#' }
#'
#' @export
Quantile <- function(fit,
                     p = 0.95,
                     scale = c("annual", "monthly", "daily")) {
  # Input validation
  if (!inherits(fit, "HydroFit")) {
    stop("The 'fit' argument must be a 'HydroFit' object.")
  }
  if (!is.numeric(p) || p <= 0 || p >= 1) {
    stop("The 'p' argument must be a numeric value between 0 and 1.")
  }

  # Temporal scale multiplier selection
  scale <- match.arg(scale)
  sc <- switch(scale,
               "annual"  = 365.25,
               "monthly" = 365.25 / 12,
               "daily"   = 1)

  # Extract parameters and model threshold directly from the S4 object
  theta_hat <- fit@magnitude_params
  v.cov <- fit@vcov
  thr <- fit@thr

  # The covariance matrix is required for the Delta Method
  if (is.null(v.cov)) {
    stop("The 'fit' object has no variance-covariance matrix (vcov is NULL), ",
         "probably because the Hessian could not be inverted. ",
         "Uncertainty cannot be propagated with the Delta Method.")
  }

  # Dimensions alignment: Ensure covariance matrix matches the number of parameters
  if (nrow(v.cov) > length(theta_hat)) {
    n <- nrow(v.cov) - length(theta_hat)
    idx <- (n + 1):nrow(v.cov)
    v.cov <- v.cov[idx, idx]
  }

  # Point estimate of the total rainfall quantile (excess + threshold)
  qq <- getQuantile(theta_hat, p = p, thr = thr)

  # Calculate event rate and corresponding return period
  lambda <- fit@rain_prob * sc
  rp <- -1 / (lambda * log(p))
  npars <- length(theta_hat)

  # Compute Jacobian (gradient vector) with exact threshold bound
  grad_q <- numDeriv::grad(
    func = getQuantile,
    x = theta_hat,
    p = p,
    thr = thr
  )

  # Variance propagation via Delta Method
  varq <- t(grad_q) %*% v.cov %*% grad_q
  se_q <- sqrt(as.numeric(varq))

  # Assemble S4 return object
  res <- new(
    "HydroQuantile",
    cum_prob = p,
    return_period = rp,
    estimate = qq,
    std_error = se_q,
    ci_95 = c(low = max(0, qq - 1.96 * se_q), high = qq + 1.96 * se_q),
    model_type = ifelse(npars == 5, "Mixture Gamma", "Single Gamma")
  )

  return(res)
}

#' Calculate Cumulative Probability for Return Periods
#'
#' @description
#' Facilitates the calculation of the cumulative probability argument (\code{p})
#' required by the \code{\link{Quantile}} function. It translates annual,
#' monthly, or daily return periods into the event-based scale of the fitted
#' rainfall models.
#'
#' @param rain_prob Numeric. The probability of a day being wet (0-1),
#'    typically extracted from a \code{HydroFit} object (\code{fit@rain_prob}).
#' @param rp Numeric. The return period value (e.g., 100).
#' @param scale Character. The time scale of the return period:
#'    \code{"annual"} (default), \code{"monthly"}, or \code{"daily"}.
#'
#' @details
#' As magnitude models (Single or Mixture Gamma) are fitted only on wet days,
#' the \code{p} argument must account for the rainfall frequency (\eqn{\lambda}).
#' This function uses the Poisson approximation for extreme value processes:
#' \deqn{p = \exp(-1 / (rp \cdot \lambda_{scale}))}
#' where \eqn{\lambda_{scale}} is the average number of rain events in the
#' specified \code{scale}.
#'
#' @return A numeric value representing the cumulative probability \eqn{p},
#'    ready to be used as input for \code{\link{Quantile}}.
#'
#' @examples
#' \dontrun{
#' x <- simulateRain(10000, p01 = 0.3, p11 = 0.6, alpha = 0.8, beta = 8)
#' fit <- simpleFit(x, thr = 0.1)
#'
#' # Get the daily probability p for a 100-year return period
#' p100 <- cumprob(fit@rain_prob, rp = 100, scale = "annual")
#'
#' # Get the daily probability p for a 50-month return period
#' p50m <- cumprob(fit@rain_prob, rp = 50, scale = "monthly")
#' }
#'
#' @export
cumprob <- function(rain_prob,
                    rp = 100,
                    scale = c("annual", "monthly", "daily")) {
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
  sc <- switch(scale, "annual"  = 365.25, "monthly" = 365.25 / 12, "daily" = 1)

  # Lambda calculation (average rain events per scale period)
  lambda <- rain_prob * sc

  # p critic calculation based on the Poisson aproximation for puntual processes
  # of extreme events
  p <- exp(-1 / (rp * lambda))

  return(p)
}



#' Estimate Return Period for a Given Magnitude
#'
#' @description
#' Calculates the return period (RP) for a specific rainfall magnitude
#' and estimates the uncertainty (Standard Error and Confidence Intervals)
#' using the Delta Method.
#'
#' @param fit A \code{HydroFit} object.
#' @param x Numeric. The rainfall magnitude (e.g., 50.5 mm).
#' @param scale Character. The time scale for reporting:
#'    \code{"annual"} (default), \code{"monthly"}, or \code{"daily"}.
#'
#' @details
#' The return period is calculated by inverting the Poisson-Gamma process:
#' \deqn{RP = -1 / (\lambda_{scale} \cdot \log(F(x|\theta)))}
#' where \eqn{F(x)} is the CDF of the magnitude model. Uncertainty is
#' propagated from the parameter covariance matrix \eqn{\Sigma} to the RP
#' estimate using the Delta Method.
#'
#' @importFrom numDeriv grad
#'
#' @return A list (or optionally an S4 object) containing:
#' \itemize{
#'    \item \code{magnitude}: The input rainfall value.
#'    \item \code{return_period}: Estimated return period in the chosen scale.
#'    \item \code{std_error}: Standard error via Delta Method.
#'    \item \code{ci_95}: 95\% Confidence Interval for the RP.
#' }
#'
#' @export
returnPeriod <- function(fit, x, scale = c("annual", "monthly", "daily")) {
  # Input validation
  if (!inherits(fit, "HydroFit")) {
    stop("The 'fit' argument must be a 'HydroFit' object.")
  }

  scale <- match.arg(scale)
  sc <- switch(scale, "annual" = 365.25, "monthly" = 365.25 / 12, "daily" = 1)

  theta.hat <- fit@magnitude_params
  v.cov <- fit@vcov
  lambda <- fit@rain_prob * sc

  # The covariance matrix is required for the Delta Method
  if (is.null(v.cov)) {
    stop("The 'fit' object has no variance-covariance matrix (vcov is NULL), ",
         "probably because the Hessian could not be inverted. ",
         "Uncertainty cannot be propagated with the Delta Method.")
  }

  # Dimensions alignment: MLE fits include the occurrence probability (and
  # possibly other parameters) in the covariance matrix. Keep only the block
  # corresponding to the magnitude parameters.
  if (nrow(v.cov) > length(theta.hat)) {
    n <- nrow(v.cov) - length(theta.hat)
    idx <- (n + 1):nrow(v.cov)
    v.cov <- v.cov[idx, idx]
  }

  # Point estimate
  est.rp <- rp.mapping(params = theta.hat, x.val = x, lam = lambda, thr = fit@thr)

  # Delta Method: Gradient of the RP function with respect to theta
  grad <- numDeriv::grad(func = rp.mapping, x = theta.hat,
                         x.val = x, lam = lambda, thr = fit@thr)

  # Variance calculation: t(grad) %*% Sigma %*% grad
  variance <- t(grad) %*% v.cov %*% grad
  SE <- sqrt(as.numeric(variance))

  # Results assembly
  res <- new(
    "HydroInference",
    threshold = x,
    return_period = est.rp,
    std_error = SE,
    ci_95 = c(low = max(0, est.rp - 1.96 * SE),
              high = est.rp + 1.96 * SE),
    scale = scale,
    model_type = ifelse(length(theta.hat) == 5, "Mixture Gamma", "Single Gamma")
  )

  # Return the results
  return(res)
}



#' Probability Density Function of a Gamma Distribution
#'
#' @description
#' A wrapper around \code{\link[stats]{dgamma}} that accepts parameters
#' as a named vector.
#'
#' @param x Numeric vector of values at which to evaluate the density.
#' @param params A named numeric vector containing \code{"shape"} and \code{"scale"}.
#'
#' @return A numeric vector of the same length as \code{x}.
gammaDensity <- function(x, params) {
  dgamma(x, shape = params["shape"], scale = params["scale"])
}

#' Probability Density Function of a Bi-modal Gamma Mixture
#'
#' @description
#' Calculates the density of a mixture of two Gamma distributions at
#' specified points.
#'
#' @param x Numeric vector of values at which to evaluate the density.
#' @param params A named numeric vector containing \code{"w"} (weight of the
#'   first component), \code{"alpha1"}, \code{"beta1"} (parameters for
#'   the first Gamma), and \code{"alpha2"}, \code{"beta2"} (parameters for
#'   the second Gamma).
#'
#' @return A numeric vector representing the weighted sum of the two
#'   Gamma densities.
biModalGamma <- function(x, params) {
  w <- params["w"]
  w * dgamma(x, shape = params["alpha1"], scale = params["beta1"]) +
    (1 - w) * dgamma(x, shape = params["alpha2"], scale = params["beta2"])
}


#' Decluster Rainfall Series (Runs Method)
#'
#' @description
#' Filters a rainfall series to keep only the maximum value (peak) of each
#' independent storm event. This ensures the independence of observations,
#' a key assumption for Poisson-process extreme value models.
#'
#' @param x Numeric vector of daily rainfall.
#' @param thr Numeric. Threshold to define a wet day (default 0.1).
#' @param gap Integer. Minimum number of days between events to be
#'   considered independent (default 2).
#'
#' @details
#' If multiple days above the threshold are separated by fewer than \code{gap}
#' days, they are grouped into a single cluster. Only the maximum value of
#' the cluster is retained; all other days are set to 0.
#'
#' @return A numeric vector of the same length as \code{x}, where non-peak
#'   values are replaced by 0.
#' @export
decluster <- function(x, thr = 0.1, gap = 2) {
  # input checks
  if (!is.numeric(x)) {
    stop("Input 'x' must be a numeric vector.")
  }
  if (!is.numeric(thr) || length(thr) != 1) {
    stop("Threshold 'thr' must be a single numeric value.")
  }
  if (!is.numeric(gap) || length(gap) != 1) {
    stop("Threshold 'gap' must be a single numeric value.")
  }

  # Handle NAs to prevent algorithm failure by treating them as dry days
  xx <- x
  xx[is.na(xx)] <- 0

  # Initialize result vector with zeros (same length as input)
  res <- rep(0, length(x))

  # Identify indices of days exceeding the threshold
  idx <- which(xx > thr)

  # Return early if no days exceed the threshold
  if (length(idx) == 0)
    return(res)

  # Handle the single-event case
  if (length(idx) == 1) {
    res[idx] <- xx[idx]
    return(res)
  }

  # Calculate distance between extreme days to identify clusters
  # A new cluster starts if the gap between indices is greater than 'gap'
  diffs <- diff(idx)
  cluster.id <- c(1, cumsum(diffs > gap) + 1)

  # Split indices into groups according to their cluster ID
  cindex <- split(idx, cluster.id)

  # Iterate through each cluster to find and retain only the peak value
  for (i in cindex) {
    # Identify the maximum value within the current cluster
    max.val <- max(xx[i])

    # Find the position of the peak (take the first one in case of ties)
    max.pos <- i[which.max(xx[i])]

    # Assign the peak value to its original position in the result vector
    res[max.pos] <- max.val
  }

  return(res)
}


#' Evaluation of Rainfall Mixture Models using Anderson-Darling and Kullback-Leibler
#'
#' @title Evaluation of Rainfall Mixture Models using Anderson-Darling and Kullback-Leibler
#'
#' @description
#' Evaluates and compares four candidate rainfall magnitude models (Simple Gamma
#' and Double Gamma mixture, fitted via Empirical Characteristic Function [ECF]
#' and Maximum Likelihood Estimation [MLE]) using two complementary goodness-of-fit
#' metrics: the Anderson-Darling (AD) statistic and the Kullback-Leibler (KL) divergence.
#'
#' @param x A numeric vector of daily rainfall observations.
#' @param thr A non-negative numeric value representing the threshold below
#'   which observations are treated as dry days (no rain). Default is 0.1.
#'
#' @details
#' The evaluation focuses exclusively on positive rainfall amounts
#' (wet days, \eqn{x > \text{thr}}):
#'
#' \bold{1. Anderson-Darling Statistic (AD):}
#' Measures the distance between the theoretical cumulative distribution function (CDF),
#' \eqn{F(x)}, and the empirical CDF, \eqn{F_n(x)}. It places heavier weight on the tails
#' of the distribution, making it suitable for evaluating extreme precipitation events:
#' \deqn{A^2 = -n - \frac{1}{n} \sum_{i=1}^n (2i - 1) \left[ \ln F(x_{(i)}) + \ln(1 - F(x_{(n-i+1)})) \right]}
#' where \eqn{x_{(i)}} represents the sorted wet-day observations.
#'
#' \bold{2. Kullback-Leibler Divergence (KL):}
#' Quantifies the information loss when approximating the true data-generating process
#' (estimated via a non-parametric Kernel Density Estimator, \eqn{f(x)}) with the
#' parametric model density \eqn{g(x)}:
#' \deqn{D_{\text{KL}}(f \parallel g) = \int f(x) \ln\left(\frac{f(x)}{g(x)}\right) dx}
#' Integration is performed numerically using the trapezoidal rule across a fine grid.
#'
#' @return A \code{data.frame} with 4 rows (one per fitted model) and 2 columns:
#' \itemize{
#'   \item \code{AD}: Anderson-Darling test statistic (lower values indicate a
#'                    better fit in tails).
#'   \item \code{KL}: Kullback-Leibler divergence relative to empirical density
#'                    (lower values indicate higher information preservation).
#' }
#'
#' @references
#' Anderson, T. W., & Darling, D. A. (1952). Asymptotic theory of certain "goodness
#' of fit" criteria based on stochastic processes. \emph{The Annals of Mathematical
#' Statistics}, 23(2), 193-212. \doi{10.1214/aoms/1177729437}
#'
#' Kullback, S., & Leibler, R. A. (1951). On information and sufficiency.
#' \emph{The Annals of Mathematical Statistics}, 22(1), 79-86. \doi{10.1214/aoms/1177729694}
#'
#' @export
checkModels <- function(x, thr = 0.1) {
  # Input checks
  if (!is.numeric(x)) {
    stop("x must be a numeric vector.")
  }
  if (thr < 0) {
    stop("Threshold must be non-negative.")
  }

  suppressWarnings({
    # Fit all four candidate models
    m_s_ecf <- simpleFit(x, thr = thr)
    m_c_ecf <- complexFit(x, thr = thr)
    m_s_mle <- simpleFitMLE(x, thr = thr)
    m_c_mle <- complexFitMLE(x, thr = thr)

    fits <- list(
      "ECF_Simple"  = m_s_ecf,
      "ECF_Complex" = m_c_ecf,
      "MLE_Simple"  = m_s_mle,
      "MLE_Complex" = m_c_mle
    )

    # Prepare data for evaluation (Wet days only)
    x.wet <- sort(x[x > thr & !is.na(x)])
    y.wet <- x.wet - thr
    n.wet <- length(y.wet)

    if (n.wet < 5) {
      stop("Insufficient wet day observations above threshold.")
    }

    # Non-parametric empirical density (Kernel) for Kullback-Leibler divergence
    dens.emp <- stats::density(y.wet,
                               from = min(y.wet),
                               to = max(y.wet),
                               n = 512)
    grid.y <- dens.emp$x #
    f_emp <- pmax(dens.emp$y, 1e-12)
    dy <- grid.y[2] - grid.y[1]

    # Evaluate AD and KL for each model
    results <- lapply(names(fits), function(mname) {
      obj <- fits[[mname]]
      p_mag <- obj@magnitude_params

      # Compute CDF and PDF based on model structure
      if (length(p_mag) == 2) {
        # Simple Gamma Magnitude
        cdfs <- stats::pgamma(y.wet, shape = p_mag["shape"], scale = p_mag["scale"])
        dens <- stats::dgamma(grid.y, shape = p_mag["shape"], scale = p_mag["scale"])
      } else {
        # Double Gamma Mixture Magnitude
        cdfs <- biModalCDF(y.wet, p_mag, thr = 0)
        dens <- biModalGamma(grid.y, p_mag)
      }

      # Anderson-Darling Statistic (AD)
      # Truncate CDF values away from 0 and 1 for numerical stability in log
      cdfs_bounded <- pmin(pmax(cdfs, 1e-10), 1 - 1e-10)
      idx <- 1:n.wet
      ad_stat <- -n.wet - (1 / n.wet) * sum((2 * idx - 1) *
                                              (log(cdfs_bounded) + log(1 - cdfs_bounded[n.wet - idx + 1])))

      # Kullback-Leibler Divergence (KL)

      g <- pmax(dens, 1e-12) #

      # Numerical normalization of both densities
      area.emp <- sum(
        (f_emp[-1] + f_emp[-length(f_emp)]) / 2
      ) * dy

      area.model <- sum(
        (g[-1] + g[-length(g)]) / 2
      ) * dy

      # Normalize densities
      f.norm <- f_emp / area.emp
      g_model_norm <- g / area.model

      integrand <- f.norm * log(f.norm / g_model_norm)

      # Trapezoidal numerical integration
      kl_div <- sum(
        (integrand[-1] + integrand[-length(integrand)]) / 2
      ) * dy

      # Store the results in a dataframe
      data.frame(
        AD = round(ad_stat, 5),
        KL = round(kl_div, 5),
        row.names = mname
      )
    })

    # Assemble final 4x2 data frame
    res <- do.call(rbind, results)

  })

  return(res)
}
