#' hydrofit class definition ---
#'
#'allows a given slot to accept two different types of input values
setClassUnion("numericOrNULL", c("numeric", "NULL"))
setClassUnion("matrixOrNULL", c("matrix", "NULL"))

setClass("HydroBase", slots = c(n = "numeric"))


#' HydroFit S4 Class Definition
#'
#' Defines an S4 class to store the results of a compound precipitation model
#' fit, including occurrence probability, mixture distribution parameters,
#' standard errors, fitting error, and convergence status.
#'
#' @details
#' The class is designed to encapsulate the output of functions such as
#' \code{complexFit()} or \code{simpleFit()}, which estimate precipitation occurrence
#' and magnitude using a mixture model (e.g., Bernoulli + double Gamma).
#'
#' A class union \code{numericOrNULL} is used to allow the \code{se_params}
#' slot to contain either numeric values or \code{NULL}, depending on whether
#' standard errors are available.
#'
#' @slot rain_prob Numeric. Estimated probability of rainfall occurrence.
#' @slot magnitude_params Numeric vector. Parameters of the fitted magnitude model
#'   (e.g., mixture weights and Gamma distribution parameters).
#' @slot se_params Numeric vector or NULL. Standard errors of the estimated parameters.
#'   May be \code{NULL} if standard errors are not computed.
#' @slot fitted_error Numeric. Value of the objective function at the optimum.
#' @slot convergence Logical. Indicates whether the optimization converged successfully.
#'
#' @seealso \code{\link{complexFit}}
#'
setClass(
  "HydroFit",
  slots = c(
    rain_prob = "numeric",
    magnitude_params = "numeric",
    se_params = "numericOrNULL",
    vcov = "matrixOrNULL",
    fitted_error = "numeric",
    convergence = "logical"
  )
)


#' S4 Class representing Rainfall Spells properties
#'
#' @description
#' A formal class to store the statistical properties of dry and wet spells
#' derived from a first-order Markov Chain analysis of a single station.
#'
#' @slot transitions A \code{matrix} containing the transition probabilities
#'   between dry and wet states.
#' @slot averages A \code{numeric} vector storing the theoretical mean lengths
#'   (expected values) of dry and wet spells.
#' @slot variances A \code{numeric} vector storing the theoretical variances
#'   of the lengths of dry and wet spells.
#'
setClass("Spells",
         slots = c(
           transitions = "matrix",
           averages = "numeric",
           variances = "numeric"
         ))

#' S4 Class representing Joint Rainfall Spells for Station Pairs
#'
#' @description
#' A formal class to store the results of a bivariate spatial rainfall
#' analysis. This class extends \code{HydroBase} and includes metrics
#' for spatial coupling and joint state transitions.
#'
#' @slot t_matrix A \code{table} (4x4) representing the transition probabilities
#'   between joint spatial states (DD, WD, DW, WW).
#' @slot cpi A \code{numeric} value representing the Coincidence Probability
#'   Index, quantifying the spatial dependence between the two stations.
#' @slot freq A named \code{numeric} vector containing the relative frequencies
#'   (pattern distribution) of the four joint spatial states.
#'
setClass(
  "JointSpells",
  contains = "HydroBase",
  slots = c(
    t_matrix = "table",
    cpi = "numeric",
    freq = "numeric"
  )
)


#' S4 Class representing Rainfall Quantiles and Uncertainty
#'
#' @description
#' A formal class to store estimated rainfall quantiles (return levels),
#' their standard errors, and confidence intervals derived via the Delta Method.
#'
#' @slot probability \code{numeric}. The cumulative probability (p).
#' @slot return_period \code{numeric}. The return period adjusted by frequency and scale.
#' @slot estimate \code{numeric}. The point estimate of the quantile.
#' @slot std_error \code{numeric}. The standard error of the estimate.
#' @slot ci_95 \code{numeric}. The 95% confidence interval (lower and upper bounds).
#' @slot model_type \code{character}. Description of the model used (e.g., "Single" or "Mixture").
#'
setClass(
  "HydroQuantile",
  contains = "HydroBase",
  slots = c(
    probability = "numeric",
    return_period = "numeric",
    estimate = "numeric",
    std_error = "numeric",
    ci_95 = "numeric",
    model_type = "character"
  )
)


#' S4 Class representing Return Period Inference
#'
#' @description
#' A formal class to store the estimated return period for a specific
#' rainfall magnitude, including uncertainty bounds.
#'
#' @slot threshold \code{numeric}. The rainfall magnitude used as input.
#' @slot return_period \code{numeric}. The estimated return period (point estimate).
#' @slot std_error \code{numeric}. Standard error of the RP via Delta Method.
#' @slot ci_95 \code{numeric}. 95% confidence interval for the return period.
#' @slot scale \code{character}. The time scale used (annual, monthly, daily).
#' @slot model_type \code{character}. "Single Gamma" or "Mixture Gamma".
#'
setClass(
  "HydroInference",
  contains = "HydroBase",
  slots = c(
    threshold = "numeric",
    return_period = "numeric",
    std_error = "numeric",
    ci_95 = "numeric",
    scale = "character",
    model_type = "character"
  )
)

#' Show method for HydroInference objects
#'
#' @param object An object of class \code{HydroInference}.
setMethod("show", "HydroInference", function(object) {
  cat("========================================\n")
  cat("      Rainfall Return Period Inference  \n")
  cat("========================================\n")
  cat("Model Type:      ", object@model_type, "\n")
  cat("Time Scale:      ", object@scale, "\n")
  cat("Rain Threshold:  ", round(object@threshold, 2), " units\n")
  cat("----------------------------------------\n")
  cat("ESTIMATED RP:    ", round(object@return_period, 2), " ", object@scale, "(s)\n")
  cat("Std. Error:      ", round(object@std_error, 3), "\n")
  cat("95% CI:          [", round(object@ci_95[1], 2), ",", round(object@ci_95[2], 2), "]\n")
  cat("========================================\n")
})

#' Show method for Quantile objects
#'
#' @description
#' Custom print method for the \code{Quantile} S4 class. It provides a
#' clean, formatted summary of the quantile analysis, the method of adjustment,
#' the return period, the return level, the confidence intervals, and the standard
#' error of the estimate.
#'
#' @param object An object of class \code{HydroQuantile}.
#'
#' @return No return value. The function prints a summary to the console
#' as a side effect.
#'
setMethod("show", "HydroQuantile", function(object) {
  cat("========================================\n")
  cat("       Rainfall Quantile Estimate        \n")
  cat("========================================\n")
  cat("Model Type:    ", object@model_type, "\n")
  cat("Prob (p):      ", object@probability, "\n")
  cat("Ret. Period:   ", object@return_period, "\n")
  cat("Ret. Level:      ", round(object@estimate, 3), "\n")
  cat("Std. Error:    ", round(object@std_error, 3), "\n")
  cat("95% CI:        [", round(object@ci_95[1], 3), ",", round(object@ci_95[2], 3), "]\n")
  cat("----------------------------------------\n")
})

#' Show method for JointSpells objects
#'
#' @description
#' Custom print method for the \code{JointSpells} S4 class. It provides a
#' clean, formatted summary of the bivariate rainfall analysis, including
#' the transition matrix, Coincidence Probability Index (CPI), and state
#' frequencies.
#'
#' @param object An object of class \code{JointSpells}.
#'
#' @return No return value. The function prints a summary to the console
#' as a side effect.
#'
setMethod("show", "JointSpells", function(object) {
  cat("========================================\n")
  cat("       Joint Rainfall Spell Analysis     \n")
  cat("========================================\n")

  cat("Transition Matrix (P[t+1 | t]):\n")
  print(round(object@t_matrix, 3))

  cat("\nNormalized Coincidence Probability Index (CPI):", round(object@cpi, 3), "\n")

  cat("\nJoint State Frequencies (pattern_dist):\n")
  print(round(object@freq, 3))

  cat("\nTotal Valid Observations (n):", object@n, "\n")
  cat("----------------------------------------\n")
})



#' Display Method for HydroFit Objects
#'
#' Custom \code{show} method for objects of class \code{HydroFit}.
#' Provides a concise and user-friendly summary of the model results.
#'
#' @param object An object of class \code{HydroFit}.
#'
#' @details
#' The method prints:
#' \itemize{
#'   \item Estimated rainfall probability
#'   \item Model parameters
#'   \item Standard errors (if available)
#'   \item Convergence status
#' }
#'
#' @return Invisibly returns \code{NULL}. Called automatically when printing
#' a \code{HydroFit} object.
setMethod("show", "HydroFit", function(object) {
  cat("HydroFit object\n")
  cat("Rain probability:", round(object@rain_prob, 3), "\n")
  cat("Parameters:\n")
  print(object@magnitude_params)
  if (!is.null(object@se_params)) {
    cat("\nStandard Errors:\n")
    print(object@se_params)
  } else {
    cat("\nStandard Errors: Not available\n")
  }
  cat("\nVariance-Covariance Matrix (VCOV):\n")
  if (!is.null(object@vcov)) {
    print(round(object@vcov, 6))
  } else {
    cat("Not available\n")
  }
  cat("\nConverged:", object@convergence, "\n")
})

#' Display Method for Spells Objects
#'
#' Custom \code{show} method for objects of class \code{Spells}.
#'
#' @param object An object of class \code{Spells}.
setMethod("show", "Spells", function(object) {
  cat("\n========================================\n")
  cat("       Rainfall Spells Analysis         \n")
  cat("========================================\n")

  cat("Transition Matrix:\n")
  print(object@transitions)

  cat("----------------------------------------\n")
  cat("Theoretical Spell Properties (days):\n\n")

  # Table of means, variances, and standard deviations
  stable <- data.frame(
    Mean = object@averages,
    Variance = object@variances,
    Std.Dev = sqrt(object@variances)
  )
  rownames(stable) <- c("Dry Spell", "Wet Spell")

  print(round(stable, 3))

  cat("----------------------------------------\n")
  # useful information
  p01 <- object@transitions[1, 2]
  p11 <- object@transitions[2, 2]
  cat("Prob. start raining (p01):", round(p01, 3), "\n")
  cat("Prob. continue raining (p11):", round(p11, 3), "\n")
  cat("========================================\n\n")
})


#' Plot method for HydroFit objects
#'
#' @description
#' Automatically selects between a simple Gamma plot or a Mixture Gamma plot
#' based on the number of fitted parameters in the \code{HydroFit} object.
#'
#' @param x A \code{HydroFit} object.
#' @param y A numeric vector containing the original rainfall observations
#'   (required to plot the histogram).
#' @param ... Additional graphical parameters passed to the underlying
#'   plotting functions.
setMethod("plot", signature(x = "HydroFit", y = "numeric"),
          function(x, y, ...) {

            # Count the number of parameters in the magnitude model to determine
            # the plot type
            n <- length(x@magnitude_params)

            if (n == 2) {
              # Simple Gamma
              plotGammaFit(x = y, fit = x, ...)
            } else if (n == 5) {
              # Gamma mixture
              plotComplexGammaFit(x = y, fit = x, ...)
            } else {
              stop("Unknown model type: magnitude_params must have 2 or 5 elements.")
            }
          }
)
