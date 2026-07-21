#' Plot Gamma Distribution Fit for Rainfall Magnitudes
#'
#' @description
#' Visualizes the fit of a Gamma distribution to observed excess rainfall data.
#' The function plots a density histogram of magnitudes above a given threshold
#' and superimposes the theoretical Gamma density curve using estimated parameters.
#'
#' @param x A numeric vector containing the rainfall series.
#' @param fit A \code{HydroFit} object containing the estimated parameters.
#' @param thr A non-negative numeric value serving as the rainfall threshold.
#'   Only values strictly greater than \code{thr} are plotted. Default is 0.1.
#' @param legend Logical. If TRUE, legend will be displayed in the plot. Default
#'   is TRUE.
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
#' # Assuming you have a series 'rain_data' and a HydroFit object 'my_fit'
#' plotGammaFit(rain_data, fit = my_fit, xlab = "Precipitation (mm)")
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

  # Remove missing values and compute excesses over threshold Y = X - thr
  x <- x[!is.na(x)]
  magnitude <- x[x > thr] - thr

  if (length(magnitude) == 0) {
    stop("No values found strictly greater than the specified threshold.")
  }

  # Margin adjustments
  old.par <- par(c("mar", "mgp", "las", "cex.lab"))
  on.exit(par(old.par))
  par(
    mar = c(4, 5, 2, 1),
    mgp = c(3, 0.6, 0),
    las = 1,
    cex.lab = 1.1
  )

  # Capture additional arguments for plot
  args <- list(...)
  plot_args <- args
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

  # Set default xlab if none was provided by user
  default_xlab <- paste0("Rainfall excess over ", thr, " mm")
  xlab_to_use <- if (!is.null(args$xlab)) args$xlab else default_xlab
  title(xlab = xlab_to_use, mgp = c(2.2, 0.6, 0))

  # Grid for the background
  grid(nx = NULL, ny = NULL, col = "lightgray", lty = "dotted")

  # Histogram for the observed excess data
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

  # Extract parameters from HydroFit object (S4 slot)
  params <- fit@magnitude_params

  # Theoretical gamma curve with estimated parameters
  x.grid <- seq(0, max(magnitude, na.rm = TRUE), length.out = 1000)
  y.theoric <- gammaDensity(x.grid, params)
  lines(x.grid, y.theoric, col = "red", lwd = 2.5)

  if (legend) {
    # Robust extraction of shape and scale parameters
    sh_val <- if ("shape" %in% names(params)) params["shape"] else params[1]
    sc_val <- if ("scale" %in% names(params)) params["scale"] else params[2]

    par_expressions <- as.expression(substitute(
      paste("Fitted model (", alpha, "=", a, ", ", beta, "=", b, ")"),
      list(
        a = round(as.numeric(sh_val), 2),
        b = round(as.numeric(sc_val), 2)
      )
    ))

    legend(
      "topright",
      inset = c(0.05, 0.08),
      legend = c("Observed excesses", par_expressions),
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
#' theoretical mixture density curve of the excess over the threshold.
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
  magnitude <- x[x > thr & !is.na(x)] - thr

  # Margin adjustments
  # old.par <- par(no.readonly = TRUE)
  # on.exit(par(old.par))
  old.par <- par(c("mar", "mgp", "las", "cex.lab"))
  on.exit(par(old.par))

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
#' The first panel shows the Empirical Cumulative Distribution Function (ECDF) of
#' the excess rainfall magnitudes (above a specified threshold) compared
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
  mag <- sort(x[x > thr]) - thr
  n <- length(mag)
  prob_emp <- (1:n) / (n + 1)

  # Extract parameters and calculate theoretical CDF
  params <- fit@magnitude_params

  # Modular Logic: Choose the right CDF function based on parameter length
  if (length(params) == 2) {
    theo_cdf <- gammaCDF(mag, params, thr)
  } else {
    theo_cdf <- biModalCDF(mag, params, thr)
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
#' panel shows the theoretical probability of spell lengths based on a geometric
#' distribution.
#'
#' @param spells An object of class \code{Spells} containing the Markov chain results.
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

  if (!inherits(spells, "Spells")) {
    stop("The 'spells' argument must be an object of class 'Spells'.")
  }

  spells <- attributes(spells)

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
#' @param spells An object of class \code{Spells} containing the Markov chain results.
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
plotTransitionMatrix <- function(spells) {


  if (!inherits(spells, "Spells")) {
    stop("The 'spells' argument must be an object of class 'Spells'.")
  }

  tmatrix <- spells@transitions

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
