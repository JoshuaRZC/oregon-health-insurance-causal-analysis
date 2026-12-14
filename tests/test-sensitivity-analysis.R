library(testthat)
source("scripts/sensitivity-functions.R")

test_that("protective and harmful risk ratios use the correct E-value", {
  x <- e_value(.4, .2); expect_equal(unname(x["rr"]), .5)
  expect_equal(unname(x["e_value"]), 2 + sqrt(2))
  expect_equal(unname(e_value(.2, .4)["e_value"]), unname(x["e_value"]))
  expect_true(is.na(e_value(0, .5)["e_value"]))
})

test_that("sensitivity means follow counterfactual ratios and respect binary support", {
  m0 <- c(.2, .3); m1 <- c(.4, .5); e <- c(.25, .75); q <- c(1, 2)
  z <- sensitivity_estimate(m0, m1, e, q, 1.2, .8)
  expect_true(z$feasible)
  expect_equal(z$mu1, weighted.mean(m1 * (e + (1-e)/.8), q))
  expect_equal(z$mu0, weighted.mean(m0 * ((1-e) + e*1.2), q))
  null <- sensitivity_estimate(m0, m1, e, q, 1, 1)
  expect_equal(null$ate, weighted.mean(m1 - m0, q))
  impossible <- sensitivity_estimate(m0, m1, e, q, 4, 1)
  expect_false(impossible$feasible)
  expect_equal(impossible$invalid_n, 1)
  expect_true(is.na(impossible$ate))
})

test_that("grid calculation matches individual feasibility and estimates", {
  m0 <- c(.2, .8, .4); m1 <- c(.6, .1, .7); e <- c(.3, .6, .4); q <- c(1, 2, 3)
  grid <- sensitivity_grid(m0, m1, e, q, c(.5, 1, 2))
  for (i in seq_len(nrow(grid))) {
    one <- sensitivity_estimate(m0, m1, e, q, grid$epsilon0[i], grid$epsilon1[i])
    expect_equal(grid$feasible[i], one$feasible)
    expect_equal(grid$invalid_n[i], one$invalid_n)
    expect_equal(grid$invalid_weight_share[i], one$invalid_weight_share, tolerance = 1e-12)
    expect_equal(grid$ate[i], one$ate, tolerance = 1e-12)
  }
})
