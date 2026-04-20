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
