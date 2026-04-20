### ---Library hydrofit (A set of statistical tools to fit probabilistic models
### to daily precipitation series) ### ----
#'
#'
#' Functions to adjust a probabilistic mixture (Bernouilli + Gamma / Double Gamma)
#' to a precipitations series with the aim of estimate the probability parameters
#' of wet days -P(x=0)- and magnitude (Y ~ Gamma(alpha, beta) | x > thr) using
#' the characteristic function and Nelder-Mead optimization method.
#' This packages allows also to compute transition probabilities, theoretical mean
#' lengths (averages), and variances of dry and wet spells in a rainfall series
#' using a discrete-time first-order Markov Chain.

source("./R/HydroFit_class.R")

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



#' Analyze Rainfall Spells using First-Order Markov Chains
#'
#' @description
#' Calculates transition probabilities, theoretical mean lengths (averages), and
#' variances of dry and wet spells in a rainfall series using a discrete-time
#' first-order Markov Chain.
#'
#' @param x A numeric vector representing daily rainfall observations.
#' @param thr A non-negative numeric value for the rainfall threshold. Observations
#'   below or equal to this value are considered "dry days". Default is 0.1.
#' @param na.rm Logical. If missing values should be ignored. Default is TRUE.
#'
#' @details
#' The function treats rainfall as a stochastic process with two states: Dry (0)
#' and Wet (1). It estimates the transition matrix and derives the properties
#' of the underlying geometric distributions that govern the spell lengths.
#' If na.rm = TRUE, transitions involving missing values (NA) are excluded from
#' the count to maintain the temporal structure of the first-order Markov Chain.
#'
#' @return A list containing:
#' \itemize{
#'   \item \code{transitions}: A \code{data.frame} representing the 2x2 transition
#'   probability matrix.
#'   \item \code{averages}: A named vector with the theoretical mean length of dry
#'   (\code{avg_dry}) and wet (\code{avg_wet}) spells.
#'   \item \code{variances}: A named vector with the theoretical variance of dry
#'   (\code{var_dry}) and wet (\code{var_wet}) spells.
#' }
#'
#' @examples
#' \dontrun{
#' rain_series <- c(0, 0, 5.2, 10.1, 0, 0, 0, 2.5, 0)
#' spells <- analyzeSpells(rain_series, thr = 0.1)
#' print(spells$transitions)
#' }
#' @export
analyzeSpells <- function(x, thr = 0.1, na.rm = TRUE) {
  # Binary states (0: Dry, 1: Rain)
  states <- as.numeric(x > thr)
  n <- length(states)

  # Lagged vectors to compare "today" vs "tomorrow"
  today <- states[1:(n - 1)]
  tomorrow <- states[2:n]

  # If na.rm = TRUE, transitions with missing values are ignored
  if (na.rm) {
    no.nas <- !is.na(today) & !is.na(tomorrow)
    today <- today[no.nas]
    tomorrow <- tomorrow[no.nas]
  }

  # Count transitions
  # n00: dry -> dry   | n01: dry -> rain
  # n10: rain -> dry  | n11: rain -> rain
  n00 <- sum(today == 0 & tomorrow == 0)
  n01 <- sum(today == 0 & tomorrow == 1)
  n10 <- sum(today == 1 & tomorrow == 0)
  n11 <- sum(today == 1 & tomorrow == 1)

  # Calculate transition probabilities
  p01 <- n01 / (n00 + n01) # Prob. of starting to rain
  p11 <- n11 / (n10 + n11) # Prob. of continuing to rain

  # Theoretical mean spell lengths using a geometric distribution
  # E[Dry Spell] = 1 / p01
  # E[Wet Spell] = 1 / (1 - p11)
  prob_stop_raining <- 1 - p11
  avg_dry <- 1 / p01
  avg_wet <- 1 / prob_stop_raining

  averages <- c(avg_dry, avg_wet)
  names(averages) <- c("avg_dry", "avg_wet")

  # Spell variances
  var_dry <- (1 - p01) / p01^2
  var_wet <- (1 - prob_stop_raining) / prob_stop_raining^2
  variances <- c(var_dry, var_wet)
  names(variances) <- c("var_dry", "var_wet")


  # Transition matrix
  tmatrix <- round(matrix(
    c(1 - p01, p01, 1 - p11, p11),
    nrow = 2,
    byrow = TRUE,
    dimnames = list(c("From_Dry", "From_Wet"), c("To_Dry", "To_Wet"))
  ), 3)
  # # Return the results
  # list(
  #   transitions = as.data.frame(tmatrix),
  #   averages = averages,
  #   variances = variances
  # )
  #
  # Return the results
  res <- new(
    "Spells",
    transitions = tmatrix,
    averages = averages,
    variances = variances
  )
  return(res)
}


#' Bivariate Rainfall Spell Analysis
#'
#' @description
#' Performs a joint spatial analysis of rainfall occurrence for two
#' meteorological stations. It estimates a 4x4 Markov Chain transition matrix
#' and calculates a Normalized Coincidence Probability Index (nCPI) to quantify
#' spatial dependence between the series.
#'
#' For a fair comparison, both series must cover the same time period.
#'
#' @param xdata A data frame or matrix with exactly two columns, where each
#'   column represents a daily precipitation time series for a specific station.
#' @param thr A numeric value representing the rainfall threshold (mm).
#'   Observations greater than \code{thr} are categorized as "Wet" (W),
#'   otherwise "Dry" (D). Default is 0.1.
#'
#' @details
#' The function categorizes each day into one of four possible joint spatial states:
#' \itemize{
#'   \item \code{DD}: Dry in both stations.
#'   \item \code{WD}: Wet in the first station, Dry in the second.
#'   \item \code{DW}: Dry in the first station, Wet in the second.
#'   \item \code{WW}: Wet in both stations.
#' }
#'
#' \bold{Handling Missing Values (NA):}
#' The analysis uses pairwise deletion. A day is excluded if either station has
#' a missing value (\code{NA}). Transition probabilities are only calculated
#' for consecutive days that both have valid data, ensuring the first-order
#' Markov property is preserved without "jumping" over temporal gaps.
#'
#' \bold{Normalized Coincidence Probability Index (CPI):}
#' The CPI measures spatial coupling by comparing the observed probability of
#' joint rain (\eqn{P_{obs}}) against the probability expected under
#' spatial independence (\eqn{P_{exp} = P(A) \times P(B)}). The index is
#' normalized to range from -1 to 1:
#' \itemize{
#'   \item \code{CPI > 0}: Positive spatial correlation (clustering). It indicates
#'     that joint rainfall occurs more often than expected by chance.
#'     A value of 1 represents perfect spatial coincidence.
#'   \item \code{CPI = 0}: Spatial independence. Rainfall at one station
#'     provides no information about the other.
#'   \item \code{CPI < 0}: Negative spatial correlation (exclusion). It indicates
#'     that rainfall events are localized or mutually exclusive.
#'     A value of -1 represents perfect spatial exclusion.
#' }
#'
#' @return An S4 object of class \code{JointSpells} containing:
#' \itemize{
#'   \item \code{t_matrix}: A 4x4 \code{table} of transition probabilities
#'     (\eqn{P(State_{t+1} | State_t)}).
#'   \item \code{cpi}: The Normalized Coincidence Probability Index (nCPI).
#'   \item \code{freq}: The relative frequency (pattern distribution) of
#'     the four joint states.
#'   \item \code{n}: The total number of valid (non-NA) days used in the analysis.
#' }
#'
#' @examples
#' \dontrun{
#' # Assuming 'serie' contains your rainfall data
#' xdat <- serie[, c("Station1", "Station2")]
#' results <- jointSpells(xdat, thr = 0.1)
#' show(results)
#' }
#'
#' @export
jointSpells <- function(xdata, thr = 0.1) {
  if (ncol(xdata) != 2) {
    stop("This function requires exactly 2 columns (stations).")
  }

  # Binary conversion (DRY:FALSE - WET:TRUE)
  x <- as.matrix(xdata > thr)

  # Create Descriptive Joint States
  # 00 -> "Dry-Dry", 10 -> "Wet-Dry", etc.
  j.states <- apply(x, 1, function(i) {
    if (any(is.na(i)))
      return(NA)
    paste0(ifelse(i[1] == 1, "W", "D"), ifelse(i[2] == 1, "W", "D"))
  })

  # Remove positions with missing values
  idx <- !is.na(j.states)
  j.states <- j.states[idx]
  n <- length(j.states)

  # Transition Matrix
  # We enforce all 4 levels to ensure a 4x4 matrix even if one state is missing
  levs <- c("DD", "WD", "DW", "WW")
  today <- factor(j.states[1:(n - 1)], levels = levs)
  tomorrow <- factor(j.states[2:n], levels = levs)

  # Proportion of days of each state
  tmatrix <- prop.table(table(today, tomorrow), 1)
  tmatrix[is.nan(tmatrix)] <- 0

  # Compute the Coincidence Probability Index (CPI) of rainy days between both series
  p.individual <- colMeans(x, na.rm = TRUE)
  pexp <- prod(p.individual)
  pobs <- sum(j.states == "WW") / n

  # # CPI > 1: Spatial clustering (if it rains in A, it's likely raining in B)
  # cpi <- if (pexp > 0)
  #   pobs / pexp
  # else
  #   NA
  #
  # Pattern Distribution
  pdist <- table(factor(j.states, levels = levs)) / n
  freq = round(as.numeric(pdist), 3)
  names(freq) = names(pdist)

  # Maximum and minimum possible Pobs given the individual probabilities
  # (worst case of negative association)
  pmax <- min(p.individual)
  pmin <- max(0, sum(p.individual) - 1) # Fréchet-Hoeffding

  if (pobs >= pexp) {
    # Positive or zero association (0 to +1)
    ncpi <- if (pmax > pexp)
      (pobs - pexp) / (pmax - pexp)
    else
      0
  } else {
    # negative association
    ncpi <- if (pexp > 0)
      (pobs - pexp) / (pexp - pmin)
    else
      0
  }
  # Round the results
  cpi <- round(ncpi, 3)

  # Return the results
  res <- new(
    "JointSpells",
    t_matrix = tmatrix,
    cpi = cpi,
    freq = freq,
    n = n
  )
  return(res)
}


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
#' @intern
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
#' @export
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

# 1. Función para Máxima Verosimilitud (MLE)
fit_mle <- function(datos) {
  # fitdistrplus es el estándar para MLE en R
  res <- fitdist(datos, "gamma", method = "mle")
  return(res$estimate)
}

# 2. Función para MCMC (Enfoque Bayesiano simple)
# Usaremos una versión simplificada para no alargar la compilación de Stan
fit_mcmc <- function(datos) {
  # Definimos una verosimilitud Gamma con priors no informativos
  # Por simplicidad de código, usamos una optimización bayesiana
  # (En un paper usarías 'brms' o 'rstan')
  log_post <- function(p) {
    if (any(p <= 0))
      return(-Inf)
    sum(dgamma(
      datos,
      shape = p[1],
      scale = p[2],
      log = TRUE
    ))
  }

  # Simulamos el tiempo que tardaría un muestreador MCMC real
  # (Aprox 1000 iteraciones)
  res <- optim(c(1, 1), log_post, control = list(fnscale = -1))
  return(res$par)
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
  thr <- if ("thr" %in% names(args)) args$thr else 0.1
  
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

#' Calculate the L2 Distance between Empirical and Model Density
#'
#' @description
#' Estimates the L2 norm (integrated squared error) between the kernel density
#' estimate of the data and a theoretical model. This serves as a goodness-of-fit
#' metric in the density domain.
#'
#' @param x A numeric vector of observations.
#' @param dens_fun A function that takes a numeric vector and returns the
#'   theoretical density (e.g., \code{gammaDensity} or \code{biModalGamma}).
#' @param q Numeric value (0 to 1) representing the quantile used to define the
#'   upper limit of the integration. Default is 0.995 to avoid extreme outliers.
#'
#' @details
#' The function computes the L2 distance using the formula:
#' \eqn{L2 = \int (\hat{f}_{emp}(x) - f_{model}(x))^2 dx}
#' It uses \code{\link[stats]{density}} for the empirical estimate and
#' performs numerical integration via the trapezoidal rule (Riemann sum).
#'
#' @return A single numeric value representing the L2 distance. Smaller
#'   values indicate a better fit.
#'
#' @export
l2_distance <- function(x, dens_fun, q = 0.995) {
  xmax <- quantile(x, q)
  emp <- density(x, from = 0, to = xmax)
  model <- dens_fun(emp$x)

  # protección numérica
  model[!is.finite(model)] <- 0

  dx <- diff(emp$x)[1]
  sum((emp$y - model)^2) * dx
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
    J <- Jmatrix(params = model$par, magnitudescal = dat, t.grid = t.grid)
    
    # Sandwich Estimator: Var = H^-1 %*% J %*% H^-1
    v.cov <- H.inv %*% J %*% H.inv
    
    # Standard errors are the square root of the diagonal of the variance-covariance matrix
    se <- sqrt(diag(v.cov))
    list(se = se, vcov = v.cov)
  }, error = function(e) NULL)

  # Return the results
  return(res)
}

#' Plot Gamma Distribution Fit for Rainfall Magnitudes
#'
#' @description
#' Visualizes the fit of a Gamma distribution to observed rainfall data.
#' The function plots a density histogram of magnitudes above a given threshold
#' and superimposes the theoretical Gamma density curve using estimated parameters.
#'
#' @param x A numeric vector containing the rainfall series.
#' @param fit A \code{HydroFit} object containing the estimated parameters,
#' @param thr A non-negative numeric value serving as the rainfall threshold.
#'   Only values strictly greater than \code{thr} are plotted. Default is 0.1.
#' @param legend Logical. If TRUE, legend will be displayed in the plot. Default
#' is TRUE.
#' @param ... Additional graphical parameters passed to the underlying
#'   \code{\link[graphics]{plot}} function (e.g., \code{main}, \code{xlab}, \code{xlim}).
#'
#' @details
#' The function applies professional aesthetic adjustments:
#' \itemize{
#'   \item It places a dotted grid behind the histogram bars for better readability.
#'   \item It uses a customized \code{mgp} setting for the x-axis label to bring
#'     it closer to the axis compared to the y-axis label.
#'   \item The legend includes mathematical expressions for \eqn{\alpha} and \eqn{\beta}.
#'   \item Original graphical parameters (\code{par}) are restored upon function exit.
#' }
#'
#' @note
#' This function requires the \code{gammaDensity} helper function to be
#' defined in the environment.
#'
#' @return
#' This function is called for its side effect of creating a plot. It returns
#' \code{NULL} invisibly.
#'
#' @export
#'
#' @examples
#' \dontrun{
#' # Assuming you have a series 'rain_data' and fitted parameters 'my_params'
#' my_params <- c(shape = 0.64, scale = 14.16)
#' plotGammaFit(rain_data, params = my_params, xlab = "Precipitation (mm)")
#' }
plotGammaFit <- function(x,
                         fit,
                         thr = 0.1,
                         legend = TRUE,
                         ...) {
  # Input checks
  if (!is.numeric(x)) {
    stop("x argument must be numeric.")
  }
  if (thr < 0) {
    stop("Threshold must be non-negative.")
  }
  if (!is.logical(legend)) {
    stop("legend argument must be logical.")
  }
  if (!inherits(fit, "HydroFit")) {
    stop("The 'fit' argument must be a 'HydroFit' object.")
  }

  # Remove missing values
  x <- x[!is.na(x)]

  # Filter magnitudes above the threshold
  magnitude <- x[x > thr & !is.na(x)]

  # Margin adjustments
  old.par <- par(no.readonly = TRUE)
  on.exit(par(old.par))
  par(
    mar = c(4, 5, 2, 1),
    mgp = c(3, 0.6, 0),
    las = 1,
    cex.lab = 1.1
  )

  # Capture additional arguments for plot if provided
  args <- list(...)
  plot_args <- args

  # To avoid problems with multiple xlab
  plot_args$xlab <- NULL

  # Plot basis
  h.calc <- hist(magnitude, breaks = 40, plot = FALSE)

  # Pass the modified arguments to the plot function
  do.call(plot, c(
    list(
      NULL,
      xlim = c(0, max(magnitude, na.rm = TRUE)),
      ylim = c(0, max(h.calc$density) * 1.1),
      ylab = "Density",
      xlab = "",
      axes = FALSE
    ),
    plot_args
  ))

  # If xlab is provided, we add it manually with mgp
  if (!is.null(args$xlab)) {
    title(xlab = args$xlab, mgp = c(2.2, 0.6, 0))
  }

  # Grid for the background
  grid(
    nx = NULL,
    ny = NULL,
    col = "lightgray",
    lty = "dotted"
  )

  # Histogram for the observed data
  hist(
    magnitude,
    prob = TRUE,
    breaks = 40,
    col = "skyblue",
    border = "black",
    add = TRUE
  )

  # Axis and box
  axis(1)
  axis(2)
  box()

  params <- fit@magnitude_params

  # Theoretical gamma curve with estimated parameters
  x.grid <- seq(0, max(magnitude, na.rm = TRUE), length.out = 1000)
  y.theoric <- gammaDensity(x.grid, params)
  lines(x.grid, y.theoric, col = "red", lwd = 2.5)

  if (legend) {
    # Expression for legend
    par_expressions <- as.expression(substitute(
      paste("Fitted model (", alpha, "=", a, ", ", beta, "=", b, ")"),
      list(a = round(params["shape"], 2), b = round(params["scale"], 2))
    ))

    # Legend specifications
    legend(
      "topright",
      inset = c(0.05, 0.08),
      legend = c("Observed data", par_expressions),
      fill = c("skyblue", NA),
      pch = c(22, NA),
      border = c("black", NA),
      lty = c(NA, 1),
      col = c(NA, "red"),
      lwd = c(NA, 2.5),
      cex = 0.85,
      merge = TRUE
    )
  }
  return(invisible(NULL))

}


#' Plot Bimodal Gamma Mixture Fit for Rainfall Magnitudes
#'
#' @description
#' Visualizes the fit of a bimodal Gamma mixture model to rainfall data. It plots
#' a density histogram of observations above a threshold and superimposes the
#' theoretical mixture density curve.
#'
#' @param x A numeric vector containing the rainfall observations.
#' @param fit A \code{HydroFit} object containing the estimated parameters using
#' the complexFit function.
#' @param thr A non-negative numeric value for the rainfall threshold.
#'   Default is 0.1.
#' @param legend Logical. If TRUE, legend will be displayed in the plot. Default
#' is TRUE.
#' @param ... Additional graphical parameters passed to the
#'   \code{\link[graphics]{plot}} function (e.g., \code{main}, \code{xlab}).
#'
#' @details
#' The function ensures professional aesthetics by:
#' \itemize{
#'   \item Placing a background grid behind the histogram bars.
#'   \item Adjusting \code{mgp} to bring the x-axis label closer to the ticks.
#'   \item Using a multi-line legend with mathematical notation for the mixture
#'     parameters (\eqn{w, \alpha, \beta}).
#' }
#'
#' @note
#' This function requires \code{biModalGamma} to be defined in the environment.
#'
#' @return
#' The function is used for its side effect of creating a plot. It returns
#' \code{NULL} invisibly.
#'
#' @export
#'
#' @examples
#' \dontrun{
#' fit <- complexFit(rain_series, thr = 0.3))
#' plotComplexGammaFit(rain_series, fit, xlab = "Rainfall (mm)")
#' }
plotComplexGammaFit <- function(x,
                                fit,
                                thr = 0.1,
                                legend = TRUE,
                                ...) {
  # Input checks
  if (!is.numeric(x)) {
    stop("x argument must be numeric.")
  }
  if (thr < 0) {
    stop("Threshold must be non-negative.")
  }
  if (!is.logical(legend)) {
    stop("legend argument must be logical.")
  }
  if (!inherits(fit, "HydroFit")) {
    stop("The 'fit' argument must be a 'HydroFit' object.")
  }

  # Save the magnitude params
  params <- fit@magnitude_params

  # Remove missing values
  x <- x[!is.na(x)]

  # Filter magnitudes above the threshold
  magnitude <- x[x > thr & !is.na(x)]

  # Margin adjustments
  # old.par <- par(no.readonly = TRUE)
  # on.exit(par(old.par))
  settings <- par(
    mar = c(4, 5, 2, 1),
    mgp = c(3, 0.6, 0),
    las = 1,
    cex.lab = 1.1
  )

  # Capture additional arguments for plot if provided
  args <- list(...)
  plot_args <- args

  # To avoid problems with multiple xlab
  plot_args$xlab <- NULL

  # Plot basis
  h.calc <- hist(magnitude, breaks = 40, plot = FALSE)

  # Pass the modified arguments to the plot function
  do.call(plot, c(
    list(
      NULL,
      xlim = c(0, max(magnitude, na.rm = TRUE)),
      ylim = c(0, max(h.calc$density) * 1.1),
      ylab = "Density",
      xlab = "",
      axes = FALSE
    ),
    plot_args
  ))

  # If xlab is provided, we add it manually with mgp
  if (!is.null(args$xlab)) {
    title(xlab = args$xlab, mgp = c(2.2, 0.6, 0))
  }

  # Grid for the background
  grid(
    nx = NULL,
    ny = NULL,
    col = "lightgrey",
    lty = "dotted"
  )

  # Histogram for the observed data
  hist(
    magnitude,
    prob = TRUE,
    breaks = 40,
    col = "skyblue",
    border = "black",
    add = TRUE
  )

  # Axis and box
  axis(1)
  axis(2)
  box()

  # Theoretical gamma curve with estimated parameters
  x.grid <- seq(0, max(magnitude, na.rm = TRUE), length.out = 1000)
  y.theoric <- biModalGamma(x.grid, params)
  lines(x.grid, y.theoric, col = "red", lwd = 2.5)

  if (legend) {
    # Expression for legend
    leg_labels <- c(
      "Observed data",
      as.expression(substitute(
        paste("Mixture: ", w, " = ", v), list(v = round(params["w"], 3))
      )),
      as.expression(substitute(
        paste(G[1], ": ", alpha, "=", a, ", ", beta, "=", b),
        list(a = round(params["alpha1"], 2), b = round(params["beta1"], 2))
      )),
      as.expression(substitute(
        paste(G[2], ": ", alpha, "=", a, ", ", beta, "=", b),
        list(a = round(params["alpha2"], 2), b = round(params["beta2"], 2))
      ))
    )

    # Legend specifications
    legend(
      "topright",
      inset = c(0.02, 0.02),
      legend = leg_labels,
      fill = c("skyblue", NA, NA, NA),
      pch = c(22, NA, NA, NA),
      border = c("black", NA, NA, NA),
      lty = c(NA, 1, NA, NA),
      col = c(NA, "red", NA, NA),
      lwd = c(NA, 2.5, NA, NA),
      cex = 0.75,
      seg.len = 1.5
    )
  }

  return(invisible(NULL))
}


#' Diagnostic Plots for Rainfall Magnitude Models
#'
#' @description
#' Generates a side-by-side two-panel diagnostic visualization to assess the
#' goodness-of-fit of the estimated Gamma or Double Gamma models.
#'
#' The first panel shows the Empirical Cumulative Distribution Function (ECDF)
#' against the theoretical model. The second panel displays a
#' Probability-Probability (P-P) plot to detect systematic biases or
#' deviations in the distribution's tail.
#'
#' @param x A numeric vector of daily precipitation observations.
#' @param fit A \code{HydroFit} object containing the estimated parameters using
#' simpleFit or complexFit function.
#' @param thr Numeric. The rainfall threshold used to define a "wet day".
#'   Default is 0.1 mm.
#'
#' @details
#' The function automatically detects whether the input results (\code{fit})
#' correspond to a simple Gamma model (2 parameters) or a bimodal Gamma
#' mixture (5 parameters) and invokes the corresponding CDF calculation
#' (\code{gammaCDF} or \code{biModalCDF}).
#'
#' In the CDF plot, the empirical data is plotted as a step function (\code{type = "s"}),
#' which is the mathematically correct representation for discrete observations.
#' The P-P plot compares theoretical vs. empirical probabilities; a perfect fit
#' should align with the 1:1 dashed red line.
#'
#' @return No return value. This function is called for its side effect
#'   of creating a plot.
#'
#' @note
#' For better visual clarity, the legend is slightly inset from the bottom-right
#' corner, and the grid is rendered behind the main data lines.
#'
#' @seealso \code{\link{gammaCDF}}, \code{\link{biModalCDF}}, \code{\link{simpleFit}}
#'
#' @examples
#' \dontrun{
#' # Example usage:
#' fit_results <- simpleFit(rain_data)
#' plotDiagnostic(rain_data, fit_results)
#' }
#'
#' @export
plotDiagnostic <- function(x, fit, thr = 0.1) {

  # Input checks
  if (!inherits(fit, "HydroFit")) {
    stop("The 'fit' argument must be a 'HydroFit' object.")
  }
  if(!is.numeric(x)) {
    stop("The 'x' argument must be a numeric vector.")
  }

  # Save original par settings and ensure they are restored on exit
  old.par <- par(no.readonly = TRUE)
  on.exit(par(old.par))

  # Prepare data (Wet days only)
  mag <- sort(x[x > thr])
  n <- length(mag)
  prob_emp <- (1:n) / (n + 1)

  # Extract parameters and calculate theoretical CDF
  params <- fit@magnitude_params

  # Modular Logic: Choose the right CDF function based on parameter length
  if (length(params) == 2) {
    theo_cdf <- gammaCDF(mag, params)
  } else {
    theo_cdf <- biModalCDF(mag, params)
  }

  # Setup Plotting Area
  par(
    mfrow = c(1, 2),
    mar = c(4, 4, 2, 1),
    mgp = c(2.5, 0.7, 0),
    las = 1
  )

  # --- PANEL 1: CDF Comparison ---
  plot(
    mag,
    prob_emp,
    type = "s",
    lwd = 2.5,
    col = "darkorange",
    xlab = "Precipitation (mm)",
    ylab = "Cumulative Probability",
    main = "CDF Comparison",
    frame.plot = FALSE
  )

  # Add grid BEFORE the lines so it stays in the background
  grid(
    nx = NA,
    ny = NULL,
    col = "lightgray",
    lty = "dotted"
  )

  lines(mag, theo_cdf, col = "darkblue", lwd = 2.5)

  legend(
    "bottomright",
    legend = c("Empirical", "Model (Theoretical)"),
    col = c("darkorange", "darkblue"),
    lty = 1,
    lwd = c(2.5, 2.5),
    cex = 0.8,
    inset = c(0.05, 0.05)
  )

  # --- PANEL 2: P-P Plot (Probability-Probability) ---
  # Helps to see if the model deviates at certain probability ranges
  plot(
    theo_cdf,
    prob_emp,
    pch = 21,
    bg = rgb(0.1, 0.1, 0.8, 0.3),
    col = "black",
    xlab = "Theoretical Probabilities",
    ylab = "Empirical Probabilities",
    main = "P-P Plot",
    xlim = c(0, 1),
    ylim = c(0, 1),
    frame.plot = FALSE
  )

  grid(col = "lightgray", lty = "dotted")
  abline(0,
         1,
         col = "firebrick",
         lty = 2,
         lwd = 1.5)

  # Add a small text indicating perfect fit line
  text(
    0.2,
    0.8,
    "Perfect Fit (1:1)",
    col = "firebrick",
    srt = 45,
    cex = 0.7
  )

  return(invisible(NULL))
}


#' Plot Rainfall Spell Statistics and Theoretical Distributions
#'
#' @description
#' Generates a side-by-side visual diagnostic of dry and wet spells. The left panel
#' displays the mean duration with error bars (standard deviation), and the right
#' panel shows the theoretical probability of spell lengths based on a geometric distribution.
#'
#' @param spells A list of class \code{POMA_spells} (or a list with components
#'   \code{averages} and \code{variances}) containing the Markov chain results.
#'
#' @details
#' The function uses a "two-layer" plotting approach for the barplot to ensure the
#' grid lines are placed behind the bars. The error bars represent one standard
#' deviation (\eqn{\sigma = \sqrt{Variance}}). The probability plot shows the
#' probability mass function of the geometric distribution for both states.
#'
#' @return No return value, called for side effects (plotting).
#'
#' @examples
#' \dontrun{
#' # Assuming you have an object from analyzeSpells
#' results <- analyzeSpells(rain_data)
#' plotSpells(results)
#' }
#'
#' @importFrom graphics barplot grid arrows text plot lines legend par box abline
#' @export
plotSpells <- function(spells) {
  # To avoid permanent modifications in par()
  old.par <- par(no.readonly = TRUE)
  on.exit(par(old.par))

  # Compute SD and limits
  sdesv <- sqrt(spells$variances)
  upper_limit <- max(spells$averages + sdesv, na.rm = TRUE)

  # Set up layout
  par(
    mfrow = c(1, 2),
    mar = c(5, 5, 4, 2),
    mgp = c(3, 0.7, 0),
    las = 1,
    cex.main = 0.95
  )

  names(spells[["averages"]]) <- c("dry", "wet")

  # Barplot -----
  # Creates the barplot structure
  bp <- barplot(
    spells$averages,
    col = NA,
    border = NA,
    main = "Mean Spell Duration",
    ylab = "Days",
    ylim = c(0, upper_limit * 1.1)
  )

  # Grid
  grid(
    nx = NA,
    ny = NULL,
    col = "lightgray",
    lty = "dotted"
  )

  # Plot the bars
  barplot(
    spells$averages,
    col = c("#E69F00", "#56B4E9"),
    border = "black",
    add = TRUE,
    axes = FALSE
  )

  # Box outside the plot
  box()

  # Error bars and labels
  arrows(
    bp,
    spells$averages,
    bp,
    spells$averages + sdesv,
    angle = 90,
    code = 2,
    length = 0.08,
    lwd = 1.2
  )
  text(bp,
       spells$averages / 2,
       round(spells$averages, 1),
       cex = 1,
       font = 2)

  # Lines plot------
  # Create a vector of days to be evaluated
  max.days <- round(max(spells$averages) * 3)
  days <- 1:max.days

  # Probability of success (geometric dist.)
  p_d <- 1 / spells$averages["dry"]
  p_w <- 1 / spells$averages["wet"]

  # Compute theoretical distributions
  dist_dry <- dgeom(days - 1, p_d)
  dist_wet <- dgeom(days - 1, p_w)

  # Create the plot
  plot(
    days,
    dist_dry,
    type = "o",
    col = "#E69F00",
    pch = 16,
    lwd = 2,
    main = "Probability of Spell Length",
    xlab = "Duration (Days)",
    ylab = "Probability",
    xlim = c(1, max.days)
  )
  lines(
    days,
    dist_wet,
    type = "o",
    col = "#56B4E9",
    pch = 17,
    lwd = 2
  )
  grid(
    nx = NULL,
    ny = NULL,
    col = "lightgrey",
    lty = "dotted"
  )
  legend(
    "topright",
    legend = c("Dry Spells", "Wet Spells"),
    col = c("#E69F00", "#56B4E9"),
    lty = 1,
    pch = c(16, 17),
    inset = c(0.05, 0.08),
    cex = 0.8
  )

  return(invisible(NULL))

}


#' Plot Transition Analysis (Heatmap and Node Diagram)
#'
#' @description
#' Provides a dual visualization of the rainfall transition matrix. The left panel
#' displays a professional heatmap of probability intensities, while the right
#' panel shows a directed graph (node-link diagram) representing the state flow
#' and persistence.
#'
#' @param tmatrix A data.frame or matrix containing the transition probabilities.
#'   It must include columns (or cells) for \code{To_Dry} and \code{To_Wet}.
#'
#' @details
#' This function splits the graphical device into two side-by-side panels.
#' The heatmap uses a blue color gradient where darker shades indicate higher
#' probabilities. The node diagram uses directed arrows for transitions and
#' self-loops for state persistence (staying in the same state).
#'
#' Colors are consistent with the \code{POMA} package theme:
#' Orange (#E69F00) for Dry-related transitions and Blue (#56B4E9) for Wet-related
#' transitions.
#'
#' @return No return value, called for side effects (plotting).
#'
#' @importFrom graphics image abline axis text box par symbols arrows plot
#' @importFrom grDevices colorRampPalette
#' @export
#'
#' @examples
#' \dontrun{
#' # Assuming 'res' is the output from your transition analysis
#' plotTransitionMatrix(res$transitions)
#' }
plotTransitionMatrix <- function(tmatrix) {
  # Data Preparation
  m <- as.matrix(tmatrix[, c("To_Dry", "To_Wet")])
  p00 <- m[1, 1]
  p01 <- m[1, 2]
  p10 <- m[2, 1]
  p11 <- m[2, 2]

  # Setup Layout for two panels
  old.par <- par(no.readonly = TRUE)
  on.exit(par(old.par))

  # Global parameters for the dual plot
  par(mfrow = c(1, 2),
      las = 1,
      cex.main = 0.95)

  # Heatmap --------
  # Setup color palette
  col_palette <- colorRampPalette(c("#f7fbff", "#084594"))(100)

  # Specific margins for heatmap to fit the legend
  par(mar = c(5, 4, 4, 5))

  image(
    1:2,
    1:2,
    t(m[2:1, ]),
    col = col_palette,
    zlim = c(0, 1),
    axes = FALSE,
    xlab = "To State",
    ylab = "From State",
    main = "Transition Heatmap"
  )

  abline(
    h = c(0.5, 1.5, 2.5),
    v = c(0.5, 1.5, 2.5),
    col = "grey80"
  )
  axis(
    1,
    at = 1:2,
    labels = c("Dry", "Wet"),
    tick = FALSE,
    line = -0.5
  )
  axis(
    2,
    at = 1:2,
    labels = c("Wet", "Dry"),
    tick = FALSE,
    line = -0.5
  )

  # Text labels for heatmap
  for (i in 1:2) {
    for (j in 1:2) {
      val <- m[i, j]
      text(
        j,
        3 - i,
        labels = sprintf("%.3f", val),
        col = ifelse(val > 0.6, "white", "black"),
        font = 2,
        cex = 1
      )
    }
  }
  box(lwd = 1.2)

  # Node Diagram ----------
  # Specific margins for the diagram (less space needed for axes)
  par(mar = c(1, 1, 4, 1))

  plot(
    1,
    type = "n",
    xlim = c(0, 10),
    ylim = c(0, 10),
    axes = FALSE,
    xlab = "",
    ylab = "",
    main = "State Transition Diagram"
  )

  # Coordinates and Radius
  xdry <- 2.5
  y_dry <- 5
  xwet <- 7.5
  y_wet <- 5
  rad <- 1.2

  # Transitions: Dry -> Wet (Blue) and Wet -> Dry (Orange)
  arrows(
    xdry + 0.8,
    y_dry + 0.5,
    xwet - 0.8,
    y_wet + 0.5,
    length = 0.12,
    lwd = 2,
    col = "#56B4E9"
  )
  text(
    5,
    y_dry + 1.2,
    labels = sprintf("p01 = %.3f", p01),
    font = 2,
    cex = 0.8
  )

  arrows(
    xwet - 0.8,
    y_wet - 0.5,
    xdry + 0.8,
    y_dry - 0.5,
    length = 0.12,
    lwd = 2,
    col = "#E69F00"
  )
  text(
    5,
    y_dry - 1.2,
    labels = sprintf("p10 = %.3f", p10),
    font = 2,
    cex = 0.8
  )

  # Self-loops (Persistence)
  symbols(
    xdry - 1.2,
    y_dry,
    circles = 0.6,
    add = TRUE,
    inches = FALSE,
    lwd = 1.5
  )
  arrows(xdry - 1.2, y_dry + 0.1, xdry - 1.1, y_dry, length = 0.08)
  text(xdry - 2.4,
       y_dry,
       labels = sprintf("p00=\n%.3f", p00),
       cex = 0.7)

  symbols(
    xwet + 1.2,
    y_wet,
    circles = 0.6,
    add = TRUE,
    inches = FALSE,
    lwd = 1.5
  )
  arrows(xwet + 1.2, y_wet + 0.1, xwet + 1.1, y_wet, length = 0.08)
  text(xwet + 2.4,
       y_wet,
       labels = sprintf("p11=\n%.3f", p11),
       cex = 0.7)

  # Nodes (Drawn last for clean overlay)
  symbols(
    xdry,
    y_dry,
    circles = rad,
    bg = "white",
    fg = "black",
    add = TRUE,
    inches = FALSE,
    lwd = 2
  )
  text(xdry, y_dry, "DRY", font = 2, cex = 1)

  symbols(
    xwet,
    y_wet,
    circles = rad,
    bg = "#56B4E9",
    fg = "black",
    add = TRUE,
    inches = FALSE,
    lwd = 2
  )
  text(
    xwet,
    y_wet,
    "WET",
    font = 2,
    cex = 1,
    col = "white"
  )

  return(invisible(NULL))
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
#' @seealso \code{\link{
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
#' @param n.iter Integer. The number of bootstrap resamples to perform. Default is 100.
#' @param t.grid A numeric vector of frequency values for the Empirical Characteristic Function.
#' @param alpha_0 Numeric. Initial guess for the shape parameter (alpha).
#' @param beta_0 Numeric. Initial guess for the scale parameter (beta).
#' @param model The fitted model object (from optim) to determine the case (simple or complex).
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
#'   \item \code{vcov}: The variance-covariance matrix derived from the bootstrap distribution.
#' }
bootstrapError <- function(magnitude, n.iter = 100, t.grid, model) {
  
  # Determine if we are in the Simple (2 params) or Complex (5 params) case
  n_params <- length(model$par)
  
  if (n_params == 2) {
    c.names <- c("shape", "scale")
    fn <- objectiveFun.simple
  } else if (n_params == 5) {
    c.names <- c("w", "alpha1", "beta1", "alpha2", "beta2")
    fn <- objectiveFun.complex
  } else {
    stop("Model must have 2 or 5 parameters.")
  }
  
  # Initialize storage matrix
  boot_params <- matrix(NA, nrow = n.iter, ncol = n_params)
  colnames(boot_params) <- c.names
  
  for (i in 1:n.iter) {
    # 1. Resample with replacement
    sample_i <- sample(magnitude, size = length(magnitude), replace = TRUE)
    mu_i <- mean(sample_i)
    scaled_i <- sample_i / mu_i
    
    # 2. Re-compute ECF for this sample
    phi_emp_i <- ecf(scaled_i, t.grid)
    
    # 3. Optimize using the global optimal parameters as starting points
    fit_i <- tryCatch({
      stats::optim(
        par = model$par, # We use the already fitted parameters as start
        fn = fn,
        t.grid = t.grid,
        phi_emp = phi_emp_i
      )
    }, error = function(e) list(par = rep(NA, n_params)))
    
    # 4. Save and Back-transform parameters
    # Note: Only 'beta' parameters need to be multiplied by mu_i
    if (n_params == 2) {
      boot_params[i, 1] <- fit_i$par[1]          # alpha (shape)
      boot_params[i, 2] <- fit_i$par[2] * mu_i   # beta (scale)
    } else {
      boot_params[i, 1] <- fit_i$par[1]          # w (weight)
      boot_params[i, 2] <- fit_i$par[2]          # alpha1
      boot_params[i, 3] <- fit_i$par[3] * mu_i   # beta1
      boot_params[i, 4] <- fit_i$par[4]          # alpha2
      boot_params[i, 5] <- fit_i$par[5] * mu_i   # beta2
    }
  }
  
  # Clean failed iterations
  boot_params <- boot_params[complete.cases(boot_params), ]
  
  # Check if we have enough successful iterations
  if (nrow(boot_params) < n.iter * 0.5) {
    warning("High failure rate in bootstrap iterations. Standard errors might be unreliable.")
  }
  
  # Calculate SE (Standard Deviation) and VCOV (Covariance matrix)
  se <- apply(boot_params, 2, sd)
  vcov_mat <- cov(boot_params)
  
  return(list(se = se, vcov = vcov_mat))
}