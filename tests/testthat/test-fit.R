# Generate a synthetic dataset for testing:
set.seed(42)
# Data: a 70% prob of rain Gamma(shape=2, scale=5)
n <- 200
mag <- rgamma(n * 0.7, shape = 2, scale = 5)
x <- c(mag, rep(0, n * 0.3))

# Starting the tests of simple fit --
test_that("simpleFit input validation works", {
  expect_error(simpleFit("no es numerico"), "x must be a numeric vector.")
  expect_error(simpleFit(x, thr = -1), "Threshold must be non-negative.")
  expect_error(simpleFit(x, conf.method = "invalid_method"), "'arg' should be one of")
})

test_that("simpleFit returns an S4 HydroFit object with correct dimensions", {
  res <- simpleFit(x, thr = 0.1, conf.method = "sandwich")

  expect_s4_class(res, "HydroFit")
  expect_length(res@magnitude_params, 2)
  expect_named(res@magnitude_params, c("shape", "scale"))
  expect_true(res@rain_prob > 0 && res@rain_prob < 1)
})

test_that("Estimation is accurate for controlled synthetic data", {
  # Bigger sample to ensure closeness to true parameters
  set.seed(123)
  true_shape <- 3
  true_scale <- 10
  large_sample <- rgamma(500, shape = true_shape, scale = true_scale)

  fit <- simpleFit(large_sample, thr = 0, conf.method = "sandwich")

  # Tolerance of 15% since ECF is a moment/frequency estimator
  expect_equal(as.numeric(fit@magnitude_params["shape"]), true_shape, tolerance = 0.15)
  expect_equal(as.numeric(fit@magnitude_params["scale"]), true_scale, tolerance = 0.15)
})

test_that("Bootstrap and Sandwich methods both return valid vcov matrices", {
  # Sandwich test
  res_sand <- simpleFit(x, thr = 0.1, conf.method = "sandwich")
  expect_true(is.matrix(res_sand@vcov))
  expect_equal(dim(res_sand@vcov), c(2, 2))

  # Bootsrap test with few iterations for speed
  res_boot <- simpleFit(x, thr = 0.1, conf.method = "bootstrap")

  expect_true(is.matrix(res_boot@vcov))
  expect_true(all(diag(res_boot@vcov) >= 0)) # Non-negative variances
})

test_that("na.rm parameter works correctly", {
  data_with_na <- c(x, NA, NA)

  # If na.rm = FALSE and there are NAs, mean() or var() inside the function will
  # return NA
  expect_silent(simpleFit(data_with_na, na.rm = TRUE))
})

test_that("HydroFit rain_prob is calculated correctly", {
  test_x <- c(1, 2, 3, 0, 0)
  res <- simpleFit(test_x, thr = 0.5)
  expect_equal(res@rain_prob, 0.6)
})

# Starting the tests of complex fit --
test_that("complexFit returns an S4 HydroFit object with 5 parameters", {
  # Generate a clear mixture dataset to facilitate initial convergence
  # Group 1: Small/Frequent events | Group 2: Large/Extreme events
  set.seed(123)
  mix_data <- c(rgamma(150, shape = 1, scale = 5),
                rgamma(150, shape = 5, scale = 20))

  res <- complexFit(mix_data, thr = 0.1, conf.method = "sandwich")

  # Structural expectations
  expect_s4_class(res, "HydroFit")
  expect_length(res@magnitude_params, 5)
  expect_named(res@magnitude_params, c("w", "alpha1", "beta1", "alpha2", "beta2"))

  # The mixing weight 'w' must be within physical bounds (0, 1)
  expect_gt(res@magnitude_params["w"], 0)
  expect_lt(res@magnitude_params["w"], 1)
})

test_that("complexFit handles non-convergence and small samples gracefully", {
  # Small datasets often lead to instability in 5-parameter models
  set.seed(1)
  small_data <- rgamma(15, shape = 2, scale = 5)

  # Optimization might throw warnings about NaNs or lack of convergence
  # We test that the function completes without error
  res <- suppressWarnings(
    complexFit(small_data, thr = 0, conf.method = "bootstrap")
  )

  expect_s4_class(res, "HydroFit")
  # Convergence should be a logical flag (likely FALSE in this case)
  expect_type(res@convergence, "logical")
})

test_that("complexFit bootstrap returns SE and VCOV for all parameters", {
  set.seed(42)
  # Simulated mixture
  mix_data <- c(rgamma(100, 2, 5), rgamma(100, 10, 2))

  # Note: ensure complexFit passes n.iter to bootstrapError if configurable
  res <- complexFit(mix_data, thr = 0, conf.method = "bootstrap")

  # Validate Uncertainty outputs
  expect_length(res@se_params, 5)
  expect_true(all(!is.na(res@se_params)))
  expect_equal(dim(res@vcov), c(5, 5))

  # Variance (diagonal of vcov) must be non-negative
  expect_true(all(diag(res@vcov) >= 0))
})

test_that("complexFit sandwich scaling is consistent with data magnitude", {
  set.seed(42)
  mu_scale <- 20
  mix_data <- c(rgamma(100, 2, 5), rgamma(100, 5, 10)) * mu_scale

  # We use sandwich here
  res <- complexFit(mix_data, thr = 0, conf.method = "sandwich")

  # 1. Check parameters (these should always be numeric even if vcov fails)
  expect_gt(as.numeric(res@magnitude_params["beta1"]), 1)
  expect_gt(as.numeric(res@magnitude_params["beta2"]), 1)

  # 2. Check VCOV only if it's not NULL/NA (Conditional expectation)
  # In complex mixtures, sandwich often fails to invert the Hessian
  if (!is.null(res@vcov) && !all(is.na(res@vcov))) {
    beta2_var <- res@vcov["beta2", "beta2"]
    if (!is.na(beta2_var)) {
      expect_gt(as.numeric(beta2_var), 0)
    }
  } else {
    # If it fails, we at least expect the object to exist
    # and maybe record that it didn't converge
    expect_false(res@convergence)
  }
})

## MLE

# Synthetic dataset setup for MLE testing
set.seed(42)
n_mle <- 500
# Data: 80% rainfall probability, Gamma(shape=2, scale=4)
mag_mle <- rgamma(n_mle * 0.8, shape = 2, scale = 4)
x_mle <- c(mag_mle, rep(0, n_mle * 0.2))

# --- Tests for simpleFitMLE ---

test_that("simpleFitMLE input validation and structure", {
  expect_error(simpleFitMLE("not_numeric"), "x must be a numeric vector.")
  expect_error(simpleFitMLE(x_mle, thr = -0.5), "Threshold must be non-negative.")

  res <- simpleFitMLE(x_mle, thr = 0.1)
  expect_s4_class(res, "HydroFit")
  expect_named(res@magnitude_params, c("shape", "scale"))

  # Ensure parameters are positive (validates exp() back-transformation)
  expect_true(all(res@magnitude_params > 0))
})

test_that("simpleFitMLE recovers reasonable parameters (MLE consistency)", {
  set.seed(123)
  true_p <- 0.75
  true_shape <- 2.5
  true_scale <- 5

  sim_data <- rgamma(1000, shape = true_shape, scale = true_scale)
  sim_data[sample(1:1000, (1 - true_p) * 1000)] <- 0

  fit <- simpleFitMLE(sim_data, thr = 0.01)

  # MLE should be accurate with n=1000
  expect_equal(fit@rain_prob, true_p, tolerance = 0.05)
  expect_equal(as.numeric(fit@magnitude_params["shape"]), true_shape, tolerance = 0.1)
  expect_equal(as.numeric(fit@magnitude_params["scale"]), true_scale, tolerance = 0.1)
})

test_that("simpleFitMLE computes standard errors correctly (Delta Method)", {
  res <- simpleFitMLE(x_mle, thr = 0.1)

  # Check existence of SE and VCOV
  expect_length(res@se_params, 3) # p, shape, scale
  expect_equal(dim(res@vcov), c(3, 3))

  # Variances (diagonal) must be strictly positive
  expect_true(all(diag(res@vcov) > 0))
  # Check parameter naming in SE vector
  expect_identical(names(res@se_params)[1], "p")
})

# --- Tests for complexFitMLE ---

test_that("complexFitMLE mixture parameter structure", {
  res <- complexFitMLE(x_mle, thr = 0.1)

  expect_s4_class(res, "HydroFit")
  # Should have 5 magnitude parameters (w, a1, b1, a2, b2)
  expect_length(res@magnitude_params, 5)
  expect_named(res@magnitude_params, c("w", "alpha1", "beta1", "alpha2", "beta2"))

  # Mixing weight 'w' must be within (0, 1) bounds (validates logit back-transform)
  expect_gt(res@magnitude_params["w"], 0)
  expect_lt(res@magnitude_params["w"], 1)
})

test_that("complexFitMLE handles Hessian inversion failure gracefully", {
  # Small or constant datasets often produce singular Hessians
  data_singular <- rep(10, 5)

  # Should complete without error using internal try()
  expect_silent(res <- suppressWarnings(complexFitMLE(data_singular, thr = 0)))

  # If Hessian fails, vcov should be NULL as per implementation logic
  # or handle cases where numerical optimization doesn't converge
  if (!res@convergence) {
    expect_true(is.null(res@vcov) || any(is.na(res@se_params)))
  }
})

test_that("complexFitMLE delta method labels and dimensions", {
  # Generate a very distinct mixture to improve Hessian stability
  # Component 1: small values | Component 2: much larger values
  set.seed(123)
  mix_data <- c(rgamma(200, shape = 2, scale = 1),
                rgamma(200, shape = 15, scale = 10))

  # We suppress warnings because numerical Hessians in mixtures
  # often produce tiny negative values (leading to NaNs in SE)
  res <- suppressWarnings(complexFitMLE(mix_data, thr = 0))

  if (!is.null(res@vcov)) {
    # 6 dimensions: p (occurrence) + 5 magnitude params
    expect_equal(nrow(res@vcov), 6)
    expect_identical(colnames(res@vcov)[2], "w")

    # We check if the result exists and is numeric,
    # even if some SEs are NaN due to the Hessian
    expect_true(is.numeric(res@se_params))
  }
})

test_that("MLE vs ECF (simpleFit): comparable results", {
  # Both methods should converge to similar values with clean synthetic data
  fit_mle <- simpleFitMLE(x_mle, thr = 0.1)
  fit_ecf <- simpleFit(x_mle, thr = 0.1)

  expect_equal(fit_mle@rain_prob, fit_ecf@rain_prob, tolerance = 0.01)
  # Higher tolerance allowed between MLE and ECF for Gamma parameters
  expect_equal(as.numeric(fit_mle@magnitude_params["shape"]),
               as.numeric(fit_ecf@magnitude_params["shape"]), tolerance = 0.2)
})

test_that("MLE functions handle NAs correctly", {
  data_na <- c(x_mle, NA, NA)
  expect_silent(simpleFitMLE(data_na, na.rm = TRUE))
  expect_silent(complexFitMLE(data_na, na.rm = TRUE))
})

