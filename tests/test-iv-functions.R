library(testthat)
source("scripts/iv-functions.R")

iv_fixture <- function() data.frame(household_id = 1:8, S = rep(1:2, each = 4),
 Z = rep(c(0,0,1,1), 2), D = c(0,0,1,1,0,1,1,1),
 Y = c(0,1,0,0,1,1,0,1), q = c(1,1,1,1,2,2,2,2))

test_that("standardization and joint moments use common target weights", {
  x <- standardized_iv(iv_fixture())
  expect_equal(x$stratum$target_weight, c(1/3,2/3))
  expect_equal(x$summary$first_stage, (1/3)*1 + (2/3)*.5)
  expect_equal(x$summary$reduced_form, (1/3)*(-.5) + (2/3)*(-.5))
  expect_equal(x$summary$wald, x$summary$reduced_form / x$summary$first_stage)
  check <- check_joint_identities(x)
  expect_equal(check$sum_probability, c(1,1))
  expect_true(all(abs(as.matrix(check[,4:7])) < 1e-12))
  by_stratum <- check_stratum_joint(x)
  expect_true(all(abs(by_stratum$sum_probability - 1) < 1e-12))
  expect_true(all(abs(as.matrix(by_stratum[,5:8])) < 1e-12))
  y <- iv_fixture(); y$q <- y$q * 7
  expect_equal(standardized_iv(y)$summary$wald, x$summary$wald)
})

test_that("missing lottery arms fail explicitly", {
  x <- iv_fixture(); x$Z[x$S == 2] <- 1
  expect_error(standardized_iv(x), "Empty lottery arm")
})

test_that("cluster delta variance includes estimated stratum shares", {
  dat <- iv_fixture(); out <- standardized_iv(dat); n <- nrow(dat)
  derivatives <- sapply(seq_len(n), function(i) {
    x <- dat; x$q[i] <- x$q[i] * (1 + 1e-5)
    (standardized_iv(x)$summary$wald - out$summary$wald) / 1e-5
  })
  expect_equal(out$summary$wald_se, sqrt(sum(derivatives^2) * n/(n-1)), tolerance = 1e-5)
})
