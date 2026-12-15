library(testthat)
source('scripts/principal-strata-functions.R')

joint_fixture <- function() data.frame(z = rep(0:1, each = 4), d = rep(rep(0:1, each = 2), 2),
 y = rep(0:1, 4), probability = c(.30,.30,.15,.25, .25,.15,.25,.35))

test_that('mixtures recover probabilities, proportions and Wald ratio', {
  x <- principal_summary(joint_fixture())
  expect_equal(x$proportions$proportion, c(.4,.2,.4), tolerance = 1e-12)
  expect_equal(x$means$mean, c(.625,.5,.75,.375), tolerance = 1e-12)
  expect_equal(x$checks$sum_proportions, 1)
  expect_equal(x$checks$first_stage_treated_sum, x$checks$first_stage)
  expect_equal(x$checks$first_stage_untreated_sum, x$checks$first_stage)
  expect_equal(x$checks$complier_effect, x$checks$wald, tolerance = 1e-12)
  expect_equal(x$checks$reconstructed_DY_z1, x$checks$observed_DY_z1)
  expect_equal(x$checks$reconstructed_notD_Y_z0, x$checks$observed_notD_Y_z0)
  expect_true(all(x$inequalities$status == 'satisfied'))
})

test_that('zero mass and invalid mixture probabilities are retained', {
  x <- joint_fixture(); x$probability[5:8] <- x$probability[1:4]
  z <- principal_summary(x)
  expect_equal(z$proportions$status[2], 'zero_mass')
  expect_true(all(is.na(z$means$mean[2:3])))
  expect_true(all(z$means$status[2:3] == 'zero_mass'))
  x <- joint_fixture(); x$probability[7:8] <- c(.4,.2)
  z <- principal_summary(x)
  expect_true(any(z$means$status == 'invalid_probability'))
  expect_true(any(z$inequalities$status == 'violation'))
})

test_that('profile standardizes moments before dividing', {
  d <- data.frame(S = rep(1:2, each = 4), Z = rep(c(0,0,1,1),2),
    D = c(0,1,1,1,0,1,0,1), q = rep(c(1,1,2,2),2))
  x <- c(1,3,2,4,2,4,5,7)
  m <- profile_feature(d,x)
  expected <- sum(sapply(1:2, function(s) sum(d$q[d$S == s])/sum(d$q) * weighted.mean(d$D[d$S == s & d$Z == 0]*x[d$S == s & d$Z == 0],d$q[d$S == s & d$Z == 0])))
  expect_equal(unname(m['d0']), expected)
})


test_that('invalid observed joint probability inputs are rejected', {
  x <- joint_fixture()
  expect_error(principal_summary(x[-1, ]), 'Invalid joint probabilities')
  y <- x; y[1, c('z','d','y')] <- y[2, c('z','d','y')]
  expect_error(principal_summary(y), 'Invalid joint probabilities')
  y <- x; y$probability[1] <- NA_real_
  expect_error(principal_summary(y), 'Invalid joint probabilities')
  y <- x; y$probability[1] <- -0.1
  expect_error(principal_summary(y), 'Invalid joint probabilities')
  y <- x; y$probability[1] <- 0.2
  expect_error(principal_summary(y), 'Invalid joint probabilities')
})
