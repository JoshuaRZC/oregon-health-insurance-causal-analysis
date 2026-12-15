library(testthat)
source('scripts/inference-summary.R')

test_that('confidence-limit E-values use the interval endpoint nearest the null', {
 expect_equal(confidence_limit_evalue(.8,1.2),1)
 expect_equal(confidence_limit_evalue(.6,.8),1.25+sqrt(1.25*.25))
 expect_equal(confidence_limit_evalue(1.25,1.5),1.25+sqrt(1.25*.25))
 expect_true(is.na(confidence_limit_evalue(0,.8)))
 expect_true(is.na(confidence_limit_evalue(1.5,1.2)))
})

test_that('inequality tests use the null boundary and outer region is Bonferroni normal', {
 expect_equal(inequality_pvalue(-1,1),pnorm(-1))
 expect_equal(inequality_pvalue(0,1),.5)
 expect_true(is.na(inequality_pvalue(0,0)))
 x <- outer_region(-.4,.3,.1,.2)
 expect_equal(x$lower,-.4-qnorm(.975)*.1)
 expect_equal(x$upper,.3+qnorm(.975)*.2)
})


test_that('infeasible original sensitivity scenarios do not receive formal intervals', {
 x <- data.frame(estimator=c('dr_logistic','logistic_aipw'),point=c(NA,-.1),
   status=c('ok','ok'),inference=c('bootstrap','bootstrap'),
   percentile_low=c(-.3,-.2),percentile_high=c(.1,0),normal_low=c(-.3,-.2),normal_high=c(.1,0))
 y <- flag_unavailable_sensitivity(x)
 expect_match(y$status[1], 'original_sensitivity_infeasible')
 expect_equal(y$inference[1], 'bootstrap_diagnostic_only_original_infeasible')
 expect_true(is.na(y$percentile_low[1]) && is.na(y$percentile_high[1]))
 expect_equal(y$percentile_low[2],-.2)
})
