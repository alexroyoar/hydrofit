# Context: Testing Markov Chain Spell Analysis (Univariate and Bivariate)
# File: tests/testthat/test-spells.R

# Setup synthetic data for Markov testing
set.seed(42)
# Simple sequence: D, D, W, W, D, D, W, W (Transition probabilities should be 0.5)
simple_series <- c(0, 0, 1, 1, 0, 0, 1, 1)

# --- Tests for analyzeSpells ---

test_that("analyzeSpells returns correct S4 Spells object", {
  res <- analyzeSpells(simple_series, thr = 0.5)

  expect_s4_class(res, "Spells")
  expect_named(res@averages, c("avg_dry", "avg_wet"))
  expect_named(res@variances, c("var_dry", "var_wet"))
})

test_that("analyzeSpells transition probabilities are accurate", {
  # In 0,0,1,1,0,0,1,1:
  # Dry to Wet (0->1) happens 2 times out of 4 dry days (last state doesn't count as 'today')
  # Wet to Dry (1->0) happens 1 time out of 3 wet days...
  # Let's use a more predictable sequence for math verification:
  seq_test <- c(0, 1, 0, 1, 0, 1) # p01 = 1, p11 = 0
  res <- analyzeSpells(seq_test, thr = 0.5)

  # If p01 = 1, average dry spell length must be 1
  expect_equal(as.numeric(res@averages["avg_dry"]), 1)
  # Transition from Dry to Wet (To_Wet) should be 1.0
  expect_equal(res@transitions["From_Dry", "To_Wet"], 1.0)
})

test_that("analyzeSpells handles NA values correctly", {
  series_na <- c(0, 0, NA, 1, 1)
  # With na.rm=TRUE, it should ignore the gap but calculate remaining transitions
  expect_silent(res <- analyzeSpells(series_na, na.rm = TRUE))
  expect_s4_class(res, "Spells")
})

# --- Tests for jointSpells ---

test_that("jointSpells input validation and structure", {
  # Error if not 2 columns
  wrong_data <- data.frame(A = 1:10, B = 1:10, C = 1:10)
  expect_error(jointSpells(wrong_data), "requires exactly 2 columns")

  # Valid 2-column data
  valid_data <- data.frame(S1 = c(0, 5, 0, 5), S2 = c(0, 0, 5, 5))
  res <- jointSpells(valid_data, thr = 0.1)

  expect_s4_class(res, "JointSpells")
  expect_equal(dim(res@t_matrix), c(4, 4))
  expect_length(res@freq, 4)
})

test_that("jointSpells CPI (Spatial Correlation) logic", {
  # Case 1: Perfect spatial coincidence (Clustering)
  # Both stations always have the same state
  coincident_data <- data.frame(S1 = c(0, 1, 0, 1), S2 = c(0, 1, 0, 1))
  res_pos <- jointSpells(coincident_data, thr = 0.5)
  expect_gt(res_pos@cpi, 0.9) # Should be close to 1

  # Case 2: Perfect exclusion
  # When S1 is wet, S2 is dry, and vice versa
  exclusive_data <- data.frame(S1 = c(1, 0, 1, 0), S2 = c(0, 1, 0, 1))
  res_neg <- jointSpells(exclusive_data, thr = 0.5)
  expect_lt(res_neg@cpi, 0) # Should be negative
})

test_that("jointSpells handles missing values (Pairwise deletion)", {
  # Station 1 has NA on day 2, Station 2 has NA on day 3
  data_na <- data.frame(
    S1 = c(0, NA, 5, 5, 0),
    S2 = c(0, 0, NA, 5, 0)
  )

  res <- jointSpells(data_na, thr = 0.1)

  # Out of 5 days, only 3 are completely valid (DD, WW, DD)
  expect_equal(res@n, 3)

  # Use unname() to ignore the "DD" label during comparison
  expect_equal(unname(res@freq["DD"]), 2/3, tolerance = 0.01)
})

test_that("JointSpells show method works", {
  valid_data <- data.frame(S1 = rgamma(20, 2, 5), S2 = rgamma(20, 2, 5))
  res <- jointSpells(valid_data)
  expect_output(show(res))
})
