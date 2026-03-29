#' hydrofit class definition ---
#'
#'allows a given slot to accept two different types of input values
setClassUnion("numericOrNULL", c("numeric", "NULL"))

setClass("HydroBase",
         slots = c(
           n = "numeric"
         )
)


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
HydroFitClass <- setClass(
  "HydroFit",
  slots = c(
    rain_prob = "numeric",
    magnitude_params = "numeric",
    se_params = "numericOrNULL",
    fitted_error = "numeric",
    convergence = "logical"
  )
)



setClass("Spells",
         slots = c(
           transitions = "matrix",
           averages = "numeric",
           variances = "numeric"
         )
)

setClass("JointSpells",
         contains = "HydroBase",
         slots = c(
           t_matrix = "table",
           cpi = "numeric",
           freq = "numeric"
         )
)

setMethod("show", "JointSpells", function(object) {
  cat("Joint Spell Analysis\n")
  cat("Transition Matrix (t_matrix):\n")
  print(round(object@t_matrix, 3))
  cat("CPI:", round(object@cpi, 3), "\n")
  cat("\nFrequencies (freq):\n")
  print(round(object@freq, 3))
  cat("Observations:", object@n, "\n")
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
    cat("Standard Errors:\n")
    print(object@se_params)
  } else {
    cat("Standard Errors: Not available\n")
  }
  cat("Converged:", object@convergence, "\n")
})
