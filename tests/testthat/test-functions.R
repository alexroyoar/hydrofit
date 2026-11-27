# Context: Testing Rainfall Simulation, Quantiles, and Model Comparison
# --- Tests for simulateRain ---

test_that("simulateRain produces correct output structure", {
  n_sim <- 100
  res <- simulateRain(n = n_sim, p01 = 0.2, p11 = 0.8, alpha = 2, beta = 5)

  expect_type(res, "double")
  expect_length(res, n_sim)
  expect_true(all(res >= 0))
})

test_that("simulateRain respects transition probabilities", {
  set.seed(123)
  # Case 1: p01 = 1, p11 = 1 -> Should rain every day after the first
  res_always <- simulateRain(n = 10, p01 = 1, p11 = 1, alpha = 2, beta = 2, init = 1)
  expect_true(all(res_always > 0))

  # Case 2: p01 = 0, p11 = 0 -> Should never rain after the first day
  res_never <- simulateRain(n = 10, p01 = 0, p11 = 0, alpha = 2, beta = 2, init = 0)
  expect_true(all(res_never == 0))
})

# --- Tests for cumprob and Quantile ---

test_that("cumprob handles temporal scales correctly", {
  p_ann <- cumprob(rain_prob = 0.1, rp = 10, scale = "annual")
  p_day <- cumprob(rain_prob = 0.1, rp = 3652.5, scale = "daily") # Same RP in days

  # Both should be equivalent for a 10-year return period
  expect_equal(p_ann, p_day, tolerance = 1e-5)
  expect_error(cumprob(rain_prob = 1.5), "rain_prob must be between 0 and 1")
})

test_that("Quantile returns valid HydroQuantile objects", {
  # Mocking a HydroFit object for testing
  mock_fit <- new("HydroFit",
                  rain_prob = 0.2,
                  thr = 0.1,
                  magnitude_params = c(shape = 2, scale = 10),
                  vcov = diag(c(0.01, 0.01)), # Simple diagonal covariance
                  convergence = TRUE)

  # Use numDeriv in Quantile requires getQuantile to be available in the environment
  res <- Quantile(mock_fit, p = 0.95, scale = "annual")

  expect_s4_class(res, "HydroQuantile")
  expect_gt(res@estimate, 0)
  expect_gt(res@std_error, 0)
  expect_length(res@ci_95, 2)
  expect_equal(res@model_type, "Single Gamma")
})

# --- Tests for returnPeriod ---

test_that("returnPeriod propagates uncertainty via Delta Method", {
  mock_fit <- new("HydroFit",
                  rain_prob = 0.1,
                  thr = 0.1,
                  magnitude_params = c(shape = 1.5, scale = 8),
                  vcov = matrix(c(0.02, 0.001, 0.001, 0.02), 2, 2),
                  convergence = TRUE)

  # Test with a specific magnitude
  res <- returnPeriod(mock_fit, x = 50, scale = "annual")

  expect_s4_class(res, "HydroInference")
  expect_true(res@return_period > 0)
  expect_true(res@ci_95["high"] > res@ci_95["low"])
})

# --- Tests for decluster ---

test_that("decluster identifies peaks and independent events", {
  # Two events: [10, 15, 10] and [20, 25] separated by 3 zeros
  # With gap = 2, these are independent.
  rain_vec <- c(0, 10, 15, 10, 0, 0, 0, 20, 25, 0)
  declustered <- decluster(rain_vec, thr = 1, gap = 2)

  # Should only keep 15 and 25
  expect_equal(sum(declustered > 0), 2)
  expect_true(15 %in% declustered)
  expect_true(25 %in% declustered)

  # If gap = 5, they should merge into one cluster and keep only the max (25)
  merged <- decluster(rain_vec, thr = 1, gap = 5)
  expect_equal(sum(merged > 0), 1)
  expect_equal(max(merged), 25)
})

# --- Tests for checkModels and checkModels ---

test_that("compareModels returns a dataframe", {
  # Small synthetic series
  set.seed(123)
  x_test <- rgamma(50, 2, 0.5)

  # We suppress warnings from optimization during tests
  comparison <- suppressWarnings(checkModels(x_test, thr = 0.1))
  expect_true(is.data.frame(comparison))

  expect_s3_class(comparison, "data.frame")
})

test_that("Helper density functions work", {
  p_gamma <- c(shape = 2, scale = 5)
  expect_equal(length(gammaDensity(c(1, 2, 3), p_gamma)), 3)

  p_mix <- c(w = 0.5, alpha1 = 2, beta1 = 5, alpha2 = 10, beta2 = 10)
  expect_equal(length(biModalGamma(c(1, 10, 20), p_mix)), 3)
})

# --- Quantile / returnPeriod with real fits ---

test_that("Quantile and returnPeriod work with ECF and MLE fits", {
  set.seed(7)
  sim <- simulateRain(3000, p01 = 0.3, p11 = 0.6, alpha = 0.8, beta = 8)

  fits <- list(
    simpleFit(sim),
    simpleFitMLE(sim),
    suppressWarnings(complexFitMLE(sim))
  )

  for (fit in fits) {
    q <- Quantile(fit, p = cumprob(fit@rain_prob, rp = 10))
    rp <- returnPeriod(fit, x = 60)

    expect_s4_class(q, "HydroQuantile")
    expect_s4_class(rp, "HydroInference")
    expect_true(is.finite(q@std_error))
    expect_true(is.finite(rp@std_error))
  }
})

test_that("Quantile and returnPeriod fail clearly when vcov is NULL", {
  fit <- new("HydroFit",
             rain_prob = 0.2,
             thr = 0.1,
             magnitude_params = c(shape = 2, scale = 10),
             vcov = NULL,
             convergence = FALSE)

  expect_error(Quantile(fit, p = 0.95), "vcov is NULL")
  expect_error(returnPeriod(fit, x = 50), "vcov is NULL")
})
