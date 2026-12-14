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

test_that("DR sensitivity equals textbook weighting formula and AIPW at no confounding", {
  source("scripts/observational-functions.R")
  y <- c(1, 0, 1, 0); d <- c(1, 1, 0, 0); q <- c(1, 2, 3, 4)
  m0 <- c(.2, .3, .4, .5); m1 <- c(.5, .6, .7, .8); e <- c(.4, .6, .3, .2)
  e0 <- 1.1; e1 <- .9
  result <- dr_sensitivity_estimate(y, d, m0, m1, e, q, e0, e1)
  w1 <- e + (1 - e) / e1; w0 <- 1 - e + e * e0
  textbook <- weighted.mean(w1 * d * y / e - w0 * (1 - d) * y / (1 - e) -
    (d - e) * (m1 / (e * e1) + m0 * e0 / (1 - e)), q)
  expect_equal(result$ate, textbook)
  aipw <- potential_means(y, d, q, "aipw", e, m0, m1)
  null <- dr_sensitivity_estimate(y, d, m0, m1, e, q, 1, 1)
  expect_equal(null$mu1, aipw$mu1); expect_equal(null$mu0, aipw$mu0)
  infeasible <- dr_sensitivity_estimate(y, d, m0, m1, e, q, 3, 1)
  expect_false(infeasible$feasible); expect_true(is.na(infeasible$means_in_range))
})

test_that("DR sensitivity remains correct with either nuisance model correct", {
  # Exact finite distribution with E[Y | D=1]=.6, E[Y | D=0]=.4 and P(D=1)=.3.
  y <- c(1, 0, 1, 0); d <- c(1, 1, 0, 0); q <- c(.18, .12, .28, .42)
  e0 <- 1.1; e1 <- .9
  truth <- .3 * .6 + .7 * .6 / e1 - (.7 * .4 + .3 * .4 * e0)
  correct_outcome <- dr_sensitivity_estimate(y, d, rep(.4, 4), rep(.6, 4), rep(.5, 4), q, e0, e1)
  correct_propensity <- dr_sensitivity_estimate(y, d, rep(.3, 4), rep(.5, 4), rep(.3, 4), q, e0, e1)
  expect_equal(correct_outcome$ate, truth); expect_equal(correct_propensity$ate, truth)
})

test_that("DR reports feasible assumptions and out-of-range means separately", {
  z <- dr_sensitivity_estimate(c(1, 0), c(1, 0), c(.1, .1), c(.9, .9),
                               c(.1, .1), c(1, 1), 1, 1)
  expect_true(z$feasible); expect_false(z$means_in_range); expect_gt(z$mu1, 1)
})

test_that("DR grid agrees with individual scenarios and preserves infeasibility", {
  y <- c(1, 0, 1, 0); d <- c(1, 1, 0, 0); q <- c(1, 2, 3, 4)
  m0 <- c(.2, .3, .4, .5); m1 <- c(.5, .6, .7, .8); e <- c(.4, .6, .3, .2)
  grid <- dr_sensitivity_grid(y, d, m0, m1, e, q, c(.5, 1, 2))
  for (i in seq_len(nrow(grid))) {
    one <- dr_sensitivity_estimate(y, d, m0, m1, e, q, grid$epsilon0[i], grid$epsilon1[i])
    expect_equal(grid$feasible[i], one$feasible)
    expect_equal(grid$means_in_range[i], one$means_in_range)
    expect_equal(grid$ate[i], one$ate, tolerance = 1e-12)
  }
})
