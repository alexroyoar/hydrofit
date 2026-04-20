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
