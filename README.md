
# hydrofit <img src="man/figures/logo.png" align="right" height="139" />

[![R-CMD-check](https://github.com/alexroyoar/hydrofit/workflows/R-CMD-check/badge.svg)](https://github.com/alexroyoar/hydrofit/actions)
[![Lifecycle:
experimental](https://img.shields.io/badge/lifecycle-experimental-orange.svg)](https://lifecycle.r-lib.org/articles/stages.html)
The goal of **hydrofit** is to provide advanced statistical tools for
hydrological analysis. It specializes in fitting Single and Mixture
Gamma distributions to rainfall data, accounting for both occurrence
(Markov Chains) and magnitude.

## Features

- **Advanced MLE & ECF Fitting**: Fit Single Gamma or Bimodal Gamma
  Mixtures using Maximum Likelihood or Empirical Characteristic
  Function.

- **Rainfall Spell Analysis**: Analyze dry and wet spells using
  First-Order Markov Chains.

- **Spatial Dependence**: Calculate the Normalized Coincidence
  Probability Index (CPI) between stations.

- **Extreme Value Prediction**: Estimate return periods and quantiles
  with uncertainty propagation.

- **Declustering**: Filter dependent storm events using the runs method.

- **Simulation**: Generate synthetic rainfall data with user-defined
  parameters.

- **Pluvio**: Provide an example dataset from Spain for testing and
  demonstration.

## Installation

You can install the development version of **hydrofit** from
[GitHub](https://github.com/) with:

``` r
# install.packages("devtools")
devtools::install_github("alexroyoar/hydrofit")
```

## Usage

The hydrofit package is designed to bridge the gap between raw
hydrological data and engineering design values. It handles the two
fundamental components of rainfall series:

1.  Spells: Modeled as a stochastic process using First-Order Markov
    Chains to capture the persistence of dry and wet spells.

2.  Magnitude: Modeled using Gamma distributions. While a single Gamma
    is standard, hydrofit allows for Bimodal Gamma Mixtures, which are
    essential for capturing multiple physical mechanisms (e.g.,
    convective vs. stratiform rain) in a single series.

``` r
library(hydrofit)

# Load some rainfall data
set.seed(42)
xdat <- simulateRain(n = 1000, p01 = 0.2, p11 = 0.6, alpha = 2, beta = 10)

# Fit the best model (compares Simple vs Mixture)
comp <- checkModels(xdat, thr = 0.1)
print(comp)

# Fit a simple model for the example
xdat <- decluster(xdat) # Decluster to get independent events (necessary only for EVA)
fit <- simpleFit(xdat, thr = 0.1)

# Calculate the 100-year return level (Annual scale)
p100 <- cumprob(fit@rain_prob, rp = 100, scale = "annual")
q100 <- Quantile(fit, p = p100, scale = "annual")
show(q100)
```

## Uncertainty propagation

A key advantage of hydrofit is that it doesn’t just provide a point
estimate (e.g., “150mm for a 100-year event”). By using the Delta
Method, the package propagates the variance-covariance matrix of the
fitted parameters to the final quantile.

The resulting HydroQuantile object includes:

- Standard Error: The precision of your estimate.

- 95% Confidence Intervals: A range for informed decision-making and
  risk assessment.

## Bivariate Spells Sanalysis

If you have data from two nearby stations, you cuantify their probabilty
of storm using the Normalized Coincidence Probability Index (CPI). This
index ranges from -1 (inverse coincidence), 0 (no coincidence) to 1
(perfect coincidence), providing insights into the spatial dependence of
rainfall events.

``` r
# Analyze joint states (DD, WD, DW, WW)
joint <- jointSpells(xdat, thr = 0.1) # xdat should be a data frame of two stations

# CPI > 0 indicates spatial clustering (it rains in both at the same time)
# CPI < 0 indicates spatial exclusion (rain is localized)
# CPI = 0 indicates independence (rain in one station doesn't affect the other)

print(joint@cpi)
```

## License

This project is licensed under the GPL License. See the
[LICENSE](LICENSE) file for details.
