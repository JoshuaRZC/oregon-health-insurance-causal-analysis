library(testthat)
source('scripts/partial-identification-functions.R')
fixture <- function() data.frame(z=rep(0:1,each=4), d=rep(rep(0:1,each=2),2),
 y=rep(0:1,4), probability=c(.30,.30,.15,.25,.25,.15,.25,.35))

test_that('Manski bounds use actual treatment outcome cells', {
 x <- manski_bounds(c(0,0,1,1),c(0,1,0,1),rep(1,4))
 expect_equal(c(x$lower,x$upper),c(-.5,.5))
 expect_equal(c(x$mu1_lower,x$mu1_upper,x$mu0_lower,x$mu0_upper),c(.25,.75,.25,.75))
 expect_error(manski_bounds(c(0,2),c(0,1),c(1,1)),'Invalid Manski')
})

test_that('joint and decomposition IV formulas agree and handle zero mass', {
 x <- iv_bounds(fixture())
 expect_equal(c(x$lower,x$upper),c(-.35,.45),tolerance=1e-12)
 expect_equal(c(x$lower,x$upper),c(x$decomposition_lower,x$decomposition_upper),tolerance=1e-12)
 expect_equal(x$upper-x$lower,1-x$complier,tolerance=1e-12)
 expect_true(x$feasible)
 y <- fixture(); y$probability[1:4] <- c(.50,.50,0,0)
 z <- iv_bounds(y)
 expect_equal(z$always,0)
 expect_equal(z$lower,z$decomposition_lower,tolerance=1e-12)
 expect_equal(z$upper,z$decomposition_upper,tolerance=1e-12)
 y$probability[1] <- -1
 expect_error(iv_bounds(y),'Invalid joint probabilities')
})

test_that('incompatible empirical IV cells are retained and marked', {
 y <- fixture(); y$probability[7:8] <- c(.4,.2)
 x <- iv_bounds(y)
 expect_false(x$feasible)
 expect_equal(x$status,'empirical_incompatibility')
 expect_lt(x$min_slack,0)
})

test_that('heterogeneity restrictions nest, saturate and flag incompatibility', {
 p <- principal_summary(fixture()); b <- iv_bounds(fixture())
 x <- do.call(rbind,lapply(seq(0,2,.01),function(k) heterogeneity_bounds(p,k)))
 valid <- x[x$status=='feasible',]
 expect_true(all(diff(valid$lower) <= 1e-12))
 expect_true(all(diff(valid$upper) >= -1e-12))
 expect_equal(c(x$lower[1],x$upper[1]),rep(b$late,2),tolerance=1e-12)
 expect_equal(c(tail(x$lower,1),tail(x$upper,1)),c(b$lower,b$upper),tolerance=1e-12)
 y <- fixture(); y$probability <- c(.67,.13,.18,.02,.40,.10,.21,.29)
 expect_equal(heterogeneity_bounds(principal_summary(y),0)$status,'incompatible_heterogeneity')
})

test_that('standardized joint bounds equal weighted conditional bounds', {
 a <- fixture(); b <- fixture()
 b$probability <- c(.25,.25,.20,.30,.20,.10,.30,.40)
 weight <- c(.3,.7)
 combined <- a; combined$probability <- weight[1]*a$probability + weight[2]*b$probability
 x <- iv_bounds(combined); aa <- iv_bounds(a); bb <- iv_bounds(b)
 expect_true(aa$feasible && bb$feasible)
 expect_equal(x$lower, weight[1]*aa$lower + weight[2]*bb$lower, tolerance=1e-12)
 expect_equal(x$upper, weight[1]*aa$upper + weight[2]*bb$upper, tolerance=1e-12)
 y <- fixture(); y$probability[5:8] <- y$probability[1:4]
 z <- iv_bounds(y)
 expect_equal(z$complier,0, tolerance=1e-12)
 expect_true(is.finite(z$decomposition_lower) && is.finite(z$decomposition_upper))
 expect_equal(z$lower,z$decomposition_lower,tolerance=1e-12)
})

test_that('invalid kappa, empty samples and overflowing total weights are rejected', {
 p <- principal_summary(fixture())
 for (k in list(-1, NA_real_, Inf, numeric(0), c(0,1)))
   expect_error(heterogeneity_bounds(p,k), 'Invalid kappa')
 expect_error(manski_bounds(numeric(), numeric(), numeric()), 'Invalid Manski')
 expect_error(manski_bounds(c(0,1), c(0,1), c(1e308,1e308)), 'Invalid Manski')
})

test_that('continuous tipping honors support and infeasible restrictions', {
 p <- principal_summary(fixture())
 expect_equal(continuous_tipping(p, 0), .3125, tolerance=1e-9)
 expect_equal(continuous_tipping(p, p$checks$wald), 0)
 expect_true(is.na(continuous_tipping(p, .9)))
 y <- fixture(); y$probability <- c(.67,.13,.18,.02,.40,.10,.21,.29)
 p <- principal_summary(y)
 k <- continuous_tipping(p, .6)
 expect_gt(k, 0)
 expect_equal(heterogeneity_bounds(p,k)$status, 'feasible')
 expect_false(heterogeneity_bounds(p,k-1e-6)$status == 'feasible' &&
              heterogeneity_bounds(p,k-1e-6)$lower <= .6 && heterogeneity_bounds(p,k-1e-6)$upper >= .6)
})
