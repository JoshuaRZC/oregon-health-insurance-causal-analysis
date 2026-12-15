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


test_that('formal inference eligibility retains raw diagnostics and suppresses intervals', {
 x <- data.frame(estimator=c('logistic_aipw','logistic_aipw','dr_logistic','dr_logistic','dr_logistic'),
   metric=rep('ate',5), point=rep(-.1,5), original_sensitivity_feasible=c(TRUE,TRUE,FALSE,TRUE,TRUE),
   invalid=c(0,10,0,1,0), n_dr_out_of_range=c(0,0,0,0,1),
   attempted=rep(200,5), valid=c(200,190,200,199,200), inference='bootstrap',
   se=.1, percentile_low=-.3, percentile_high=.1, normal_low=-.3, normal_high=.1)
 y <- apply_inference_eligibility(x,200,200)
 expect_equal(y$inference_eligible,c(TRUE,TRUE,FALSE,FALSE,FALSE))
 expect_equal(y$eligibility_reason[3], 'original_sensitivity_infeasible')
 expect_true(all(is.na(y$percentile_low[3:5])))
 expect_equal(y$diagnostic_percentile_low[3:5],rep(-.3,3))
 expect_equal(y$diagnostic_se[5],.1)
 z <- apply_inference_eligibility(x,200,999)
 expect_true(all(!z$inference_eligible))
 expect_true(all(z$eligibility_reason=='incomplete_run'))
 x$valid[1] <- 99; x$valid[2] <- 189
 z <- apply_inference_eligibility(x,200,200)
 expect_false(z$inference_eligible[1]); expect_false(z$inference_eligible[2])
 expect_true(is.na(z$se[1])); expect_equal(z$diagnostic_se[1],.1)
})

test_that('computational diagnostics are descriptive even in a complete run', {
 x <- data.frame(estimator='diagnostic',metric='conditional_feasible',point=1,
   original_sensitivity_feasible=TRUE,invalid=0,n_dr_out_of_range=0,
   attempted=999,valid=999,inference='bootstrap',se=.5,
   percentile_low=0,percentile_high=1,normal_low=0,normal_high=1)
 y <- apply_inference_eligibility(x,999,999)
 expect_false(y$inference_eligible)
 expect_equal(y$eligibility_reason,'descriptive_diagnostic')
 expect_true(is.na(y$percentile_low))
 expect_equal(y$diagnostic_percentile_low,0)
})
