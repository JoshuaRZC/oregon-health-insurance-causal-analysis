library(testthat)
source("scripts/observational-functions.R")

test_that("weighted estimators follow their formulas and are invariant to weight scaling", {
  y <- c(1, 0, 1, 0); d <- c(1, 1, 0, 0); q <- c(1, 3, 2, 4)
  e <- c(.6, .3, .4, .2); m0 <- c(.3, .4, .5, .6); m1 <- c(.5, .6, .7, .8)
  for (method in c("naive", "or", "ht", "hajek", "aipw")) {
    first <- potential_means(y, d, q, method, e, m0, m1)
    second <- potential_means(y, d, q * 11, method, e, m0, m1)
    expect_equal(first$estimate, second$estimate)
    expect_equal(first$mu1 - first$mu0, first$estimate)
    expect_equal(mean(first$influence), 0, tolerance = 1e-12)
  }
  expect_equal(potential_means(y, d, q, "ht", e)$mu1, sum(q * d * y / e) / sum(q))
  expect_equal(potential_means(y, d, q, "hajek", e)$mu0,
               sum(q * (1 - d) * y / (1 - e)) / sum(q * (1 - d) / (1 - e)))
  expect_equal(potential_means(y, d, q, "aipw", e, m0, m1)$mu1,
               sum(q * (m1 + d * (y - m1) / e)) / sum(q))
})

test_that("cluster variance combines individual scores within household", {
  influence <- c(1, 2, -1, -2)
  expect_equal(cluster_se(influence, c(1, 1, 2, 2)), 1.5)
  expect_false(isTRUE(all.equal(cluster_se(influence, c(1, 1, 2, 2)),
                                cluster_se(influence, 1:4))))
})

test_that("CBPS fitted scores reproduce its combined survey weights up to scale", {
  set.seed(256)
  x <- rnorm(400); d <- rbinom(400, 1, plogis(x / 2)); q <- runif(400, 0.5, 2)
  fit <- CBPS::CBPS(d ~ x, ATT = 0, method = "exact", standardize = FALSE, sample.weights = q)
  combined <- q * ifelse(d == 1, 1 / fit$fitted.values, 1 / (1 - fit$fitted.values))
  expect_equal(fit$converged, 0)
  expect_equal(unname(fit$weights / sum(fit$weights)), unname(combined / sum(combined)), tolerance = 1e-8)
})

test_that("just-identified CBPS solves survey-weighted balancing equations", {
  set.seed(256)
  x <- cbind(1, rnorm(400), rbinom(400, 1, 0.3))
  d <- rbinom(400, 1, plogis(x %*% c(-0.3, 0.4, 0.2)))
  q <- runif(400, 0.5, 2)
  logistic <- glm.fit(x, d, weights = q, family = quasibinomial())
  fit <- fit_exact_cbps(x, d, q, logistic$coefficients)
  moment <- colSums(x * (q * (d / fit$fitted.values - (1 - d) / (1 - fit$fitted.values)))) / sum(q)
  expect_lt(max(abs(moment)), 1e-8)
  scaled <- fit_exact_cbps(x, d, q * 5, logistic$coefficients)
  expect_equal(fit$fitted.values, scaled$fitted.values, tolerance = 1e-10)
})
