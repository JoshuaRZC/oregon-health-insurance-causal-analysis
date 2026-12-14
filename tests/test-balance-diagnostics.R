library(testthat)
source("scripts/diagnostic-functions.R")

test_that("balance uses a fixed pooled survey SD and target mean", {
  x <- cbind(value = c(0, 2, 1, 5)); d <- c(0, 0, 1, 1); q <- rep(1, 4)
  b <- balance_diagnostics(x, d, q, c(1, 1, 3, 1))
  expect_equal(b$sd_base, sqrt((1 + 4) / 2))
  expect_equal(b$smd_treated_control, (2 - 1) / sqrt(2.5))
  expect_equal(b$smd_treated_target, (2 - 2) / sqrt(2.5))
  expect_equal(b$smd_control_target, (1 - 2) / sqrt(2.5))
})

test_that("ESS and weighted quantiles use all weights", {
  w <- c(1, 2, 3, 4)
  a <- weight_statistics(w)
  expect_equal(a$ess, sum(w)^2 / sum(w^2))
  expect_equal(a$top1_share, 4 / 10)
  expect_equal(weighted_quantile(1:4, w, c(0, .1, .3, .5, 1)), c(1L, 1L, 2L, 3L, 4L))
})

test_that("household bootstrap preserves clusters and labels duplicate draws separately", {
  d <- data.frame(household_id = c(1, 1, 2, 2, 3, 3), person_id = 1:6)
  set.seed(1)
  out <- household_draw(d)
  expect_equal(length(unique(out$bootstrap_household_id)), 3)
  expect_true(all(table(out$bootstrap_household_id) == 2))
  expect_true(all(vapply(split(out$household_id, out$bootstrap_household_id),
                         function(x) length(unique(x)) == 1, logical(1))))
})
