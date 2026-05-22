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
#'
#' @param fit A \code{HydroFit} object containing the estimated parameters,
#'    covariance matrix, and rainfall frequency.
#' @param p Numeric. The cumulative probability (0 < p < 1). Use \code{\link{cumprob}}
#'    to calculate the appropriate \code{p} for a specific return period.
#' @param scale Character. The time scale for reporting the return period:
#'    \code{"annual"} (default), \code{"monthly"}, or \code{"daily"}.
#'
#' @details
#' The function calculates the return level (quantile) \eqn{x_p}. While the
#' underlying magnitude models are event-based, the reported \code{return_period}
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
#' @examples
#' \dontrun{
#' # Standard workflow for a 100-year return level:
#' p_100 <- cumprob(fit@rain_prob, rp = 100, scale = "annual")
#' q_100 <- Quantile(fit, p = p_100, scale = "annual")
#' print(q_100)
#' }
#'
#' @export
Quantile <- function(fit, p = 0.95, scale = c("annual", "monthly", "daily")) {
  # Input validation
  if (!inherits(fit, "HydroFit")) {
    stop("The 'fit' argument must be a 'HydroFit' object.")
  }
  if (!is.numeric(p) || p <= 0 || p >= 1) {
    stop("The 'p' argument must be a numeric value between 0 and 1.")
  }
  # Read the scale argument entered by the user
  scale <- match.arg(scale)
  sc <- switch(scale, "annual" = 365.25, "monthly" = 365.25 / 12, "daily" = 1)

  # Quantile function for the Gamma distribution given the fitted parameters
  theta_hat <- fit@magnitude_params
  v.cov <- fit@vcov
  qq <- getQuantile(theta_hat, p = p)
  lambda <- fit@rain_prob * sc
  rp <- -1 / (lambda * log(p))
  npars <- length(theta_hat)

  # Jacobian of the quantile function
  grad_q <- numDeriv::grad(func = getQuantile, x = theta_hat, p = p)

  # Variance propagation using Delta Method
  varq <- t(grad_q) %*% v.cov %*% grad_q
  se_q <- sqrt(as.numeric(varq))

  # Return the results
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
#' @import numDeriv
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

  # Point estimate
  est.rp <- rp.mapping(theta.hat, x, lambda)

  # Delta Method: Gradient of the RP function with respect to theta
  grad <- numDeriv::grad(func = rp.mapping, x = theta.hat,
                            thr = x, lam = lambda)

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

  # Input checks
  if (!is.numeric(x)) {
    stop("x must be a numeric vector.")
  }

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
  aics <- 2 * ks + n * fit_s@fitted_error
  aicc <- 2 * kc + n * fit_c@fitted_error

  # Creates a dataframe to store the results
  results <- data.frame(
    Model = c("Simple Gamma", "Double Gamma Mixture"),
    Parameters = c(ks, kc),
    Log_MSE = c(fit_s@fitted_error, fit_c@fitted_error),
    Pseudo_AIC = c(aics, aicc),
    Converged = c(fit_s@convergence, fit_c@convergence)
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



#' Comprehensive Model Comparison for Rainfall Mixture Distributions
#'
#' @description
#' This function performs a rigorous comparison between four candidate models
#' for rainfall data: Simple Gamma and Double Gamma mixtures, each fitted
#' using both Empirical Characteristic Function (ECF) and Maximum Likelihood
#' Estimation (MLE) methods.
#'
#' @param x A numeric vector of daily rainfall observations.
#' @param thr A non-negative numeric value representing the threshold below
#'   which observations are considered dry days. Default is 0.1.
#'
#' @details
#' The function evaluates models by bringing them to a common ground: the
#' Likelihood domain. Even for ECF-based models, it calculates the
#' Log-Likelihood of the observed data given the estimated parameters.
#' It considers both the occurrence (Bernoulli) and the magnitude (Gamma/Mixture).
#'
#' Complexity is penalized using the Akaike Information Criterion (AIC),
#' and the distance between the empirical and theoretical distributions
#' is measured via the Kolmogorov-Smirnov (KS) statistic.
#'
#' @return A data frame containing:
#' \itemize{
#'   \item \code{Model}: Name of the fitting method and structure.
#'   \item \code{K}: Number of free parameters in the model.
#'   \item \code{LogLik}: Total Log-Likelihood (Occurrence + Magnitude).
#'   \item \code{AIC}: Akaike Information Criterion.
#'   \item \code{KS_Stat}: Kolmogorov-Smirnov distance.
#'   \item \code{Converged}: Logical indicating if the optimizer converged.
#'   \item \code{Weight}: Akaike Weights (relative probability of being the best
#'   model).
#' }
#'
#' @export
compareModels <- function(x, thr = 0.1) {

  # Input checks
  if (!is.numeric(x)) {
    stop("x must be a numeric vector.")
  }
  if (thr < 0) {
    stop("Threshold must be non-negative.")
  }

  suppressWarnings({

  # Fit all four candidate models
  # ECF-based models (Frequency domain)
  m_s_ecf <- simpleFit(x, thr = thr)
  m_c_ecf <- complexFit(x, thr = thr)

  # MLE-based models (Likelihood domain)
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
  n.wet <- length(x.wet)
  n.total <- length(x[!is.na(x)])

  # Define evaluation logic
  results <- lapply(names(fits), function(model_name) {
    obj <- fits[[model_name]]
    p_mag <- obj@magnitude_params
    p_occ <- obj@rain_prob

    # Calculate Magnitude Likelihood (Common ground for all models)
    if (length(p_mag) == 2) {
      # Simple Gamma Magnitude
      dens <- dgamma(x.wet, shape = p_mag["shape"], scale = p_mag["scale"])
      cdfs <- gammaCDF(x.wet, p_mag)
      k <- 3 # shape, scale + prob_rain
    } else {
      # Double Gamma Mixture Magnitude
      dens <- p_mag["w"] * dgamma(x.wet, p_mag["alpha1"], scale = p_mag["beta1"]) +
        (1 - p_mag["w"]) * dgamma(x.wet, p_mag["alpha2"], scale = p_mag["beta2"])
      cdfs <- biModalCDF(x.wet, p_mag)
      k <- 6 # w, a1, b1, a2, b2 + prob_rain
    }

    # Global Log-Likelihood (Occurrence + Magnitude)
    # log(L) = sum(log(Bernoulli)) + sum(log(Gamma_Mixture))
    ll_occ <- (n.total - n.wet) * log(1 - p_occ) + n.wet * log(p_occ)
    ll_mag <- sum(log(pmax(dens, 1e-12))) # Numerical stability
    total_ll <- ll_occ + ll_mag

    # Kolmogorov-Smirnov Statistic (Maximum vertical distance to ECDF)
    # Measures how well the model follows the empirical distribution curve
    ecdf_vals <- (1:n.wet) / n.wet
    ks_stat <- max(abs(ecdf_vals - cdfs))

    data.frame(
      Model = model_name,
      K = k,
      LogLik = round(total_ll, 2),
      AIC = round(2 * k - 2 * total_ll, 2),
      KS_Stat = round(ks_stat, 4),
      Converged = obj@convergence
    )
  })

  # Final table assembly and ranking
  res <- do.call(rbind, results)

  # Calculate AIC Weights (Probability of being the best model)
  delta_aic <- res$AIC - min(res$AIC)
  res$Weight <- round(exp(-0.5 * delta_aic) / sum(exp(-0.5 * delta_aic)), 3)

  })

  # Sort by AIC (Lower is better)
  return(res)
}

#' Comprehensive Model Comparison for Rainfall Mixture Distributions
#'
#' @description
#' This function performs a rigorous comparison between four candidate models
#' for rainfall data: Simple Gamma and Double Gamma mixtures, each fitted
#' using both Empirical Characteristic Function (ECF) and Maximum Likelihood
#' Estimation (MLE) methods.
#'
#' @param x A numeric vector of daily rainfall observations.
#' @param thr A non-negative numeric value representing the threshold below
#'    which observations are considered dry days. Default is 0.1.
#'
#' @return A data frame containing global goodness-of-fit metrics and the
#'    RMSE for extreme upper-tail percentiles (P90-P99).
#'
#' @export
compareModels2 <- function(x, thr = 0.1) {
  
  # Input checks
  if (!is.numeric(x)) {
    stop("x must be a numeric vector.")
  }
  if (thr < 0) {
    stop("Threshold must be non-negative.")
  }
  
  suppressWarnings({
    
    # Fit all four candidate models
    # ECF-based models (Frequency domain)
    m_s_ecf <- simpleFit(x, thr = thr)
    m_c_ecf <- complexFit(x, thr = thr)
    
    # MLE-based models (Likelihood domain)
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
    n.wet <- length(x.wet)
    n.total <- length(x[!is.na(x)])
    
    # Para asegurar que la simulación de extremos sea reproducible al comparar
    set.seed(42)
    
    # Define evaluation logic
    results <- lapply(names(fits), function(model_name) {
      obj <- fits[[model_name]]
      p_mag <- obj@magnitude_params
      p_occ <- obj@rain_prob
      
      # Calculate Magnitude Likelihood & Generate Predictions for Extremes
      if (length(p_mag) == 2) {
        # --- SIMPLE GAMMA MODEL ---
        dens <- dgamma(x.wet, shape = p_mag["shape"], scale = p_mag["scale"])
        cdfs <- gammaCDF(x.wet, p_mag)
        k <- 3 # shape, scale + prob_rain
        
        # Simulación de observaciones para extremes.rmse
        x.pre <- rgamma(n.wet, shape = p_mag["shape"], scale = p_mag["scale"])
        
      } else {
        # --- DOUBLE GAMMA MIXTURE MODEL ---
        dens <- p_mag["w"] * dgamma(x.wet, p_mag["alpha1"], scale = p_mag["beta1"]) +
          (1 - p_mag["w"]) * dgamma(x.wet, p_mag["alpha2"], scale = p_mag["beta2"])
        cdfs <- biModalCDF(x.wet, p_mag)
        k <- 6 # w, a1, b1, a2, b2 + prob_rain
        
        # Simulación de observaciones para la mixtura:
        # 1. Decidimos a qué componente pertenece cada dato según el peso 'w'
        comp_selector <- rbinom(n.wet, size = 1, prob = p_mag["w"])
        # 2. Simulamos de la Gamma 1 o de la Gamma 2 según el selector
        x.pre <- ifelse(comp_selector == 1,
                        rgamma(n.wet, shape = p_mag["alpha1"], scale = p_mag["beta1"]),
                        rgamma(n.wet, shape = p_mag["alpha2"], scale = p_mag["beta2"]))
      }
      
      # Global Log-Likelihood (Occurrence + Magnitude)
      ll_occ <- (n.total - n.wet) * log(1 - p_occ) + n.wet * log(p_occ)
      ll_mag <- sum(log(pmax(dens, 1e-12))) 
      total_ll <- ll_occ + ll_mag
      
      # Kolmogorov-Smirnov Statistic
      ecdf_vals <- (1:n.wet) / n.wet
      ks_stat <- max(abs(ecdf_vals - cdfs))
      
      # Calcular el RMSE de extremos usando tu función externa
      rmse_extremos <- extremes.rmse(obs = x.wet, pre = x.pre)
      
      data.frame(
        Model     = model_name,
        K         = k,
        LogLik    = round(total_ll, 2),
        AIC       = round(2 * k - 2 * total_ll, 2),
        KS_Stat   = round(ks_stat, 4),
        RMSE_P90_P99 = rmse_extremos, # <--- ¡Tu nueva métrica aquí!
        Converged = obj@convergence
      )
    })
    
    # Final table assembly and ranking
    res <- do.call(rbind, results)
    
    # Calculate AIC Weights
    delta_aic <- res$AIC - min(res$AIC)
    res$Weight <- round(exp(-0.5 * delta_aic) / sum(exp(-0.5 * delta_aic)), 3)
    
  })
  
  # Return the summary table
  return(res)
}