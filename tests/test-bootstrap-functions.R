library(testthat)
source('scripts/bootstrap-functions.R')

test_that('replicate streams are independent of requested total and leave RNG unchanged', {
  set.seed(45); before <- .Random.seed
  a <- bootstrap_streams(123, 5); b <- bootstrap_streams(123, 9)
  expect_identical(a, b[1:5])
  expect_identical(.Random.seed, before)
  expect_false(identical(a[[1]], a[[2]]))
  expect_error(bootstrap_streams(-1, 1), 'Invalid')
})

test_that('household draws preserve membership and pair outcome samples', {
  d <- data.frame(household_id = c(1,1,2,3,3), person_id = 1:5,
                  sample_a = c(TRUE,TRUE,TRUE,FALSE,TRUE), sample_b = c(TRUE,FALSE,TRUE,TRUE,TRUE))
  stream <- bootstrap_streams(42,1)[[1]]
  x <- paired_household_draw(d,stream); y <- paired_household_draw(d,stream)
  expect_identical(x,y)
  expect_equal(length(unique(x$bootstrap_household_id)),3)
  for (idx in split(seq_len(nrow(x)),x$bootstrap_household_id)) {
    h <- unique(x$household_id[idx]); expect_length(h,1)
    expect_equal(sort(x$person_id[idx]), sort(d$person_id[d$household_id == h]))
  }
  a <- x[x$sample_a,]; b <- x[x$sample_b,]
  for (id in intersect(a$bootstrap_household_id,b$bootstrap_household_id))
    expect_equal(unique(a$household_id[a$bootstrap_household_id==id]),unique(b$household_id[b$bootstrap_household_id==id]))
  expect_error(paired_household_draw(d[FALSE,],stream),'Invalid')
})

test_that('repeated source households receive distinct bootstrap IDs', {
  d <- data.frame(household_id = rep(1:5,each=2), person_id=1:10)
  x <- paired_household_draw(d,bootstrap_streams(42,1)[[1]])
  ids <- unique(x[c('household_id','bootstrap_household_id')])
  expect_true(any(duplicated(ids$household_id)))
  expect_equal(nrow(ids),5)
  expect_equal(length(unique(ids$bootstrap_household_id)),5)
  expect_true(all(table(x$bootstrap_household_id)==2))
})

test_that('stratified household draw fixes design-cell counts and assigns new cluster IDs', {
  d <- data.frame(household_id=rep(1:8,each=2),S=rep(rep(1:2,each=4),each=2),
                  Z=rep(rep(rep(0:1,each=2),2),each=2),person_id=1:16)
  x <- stratified_household_draw(d,bootstrap_streams(90,1)[[1]])
  a <- unique(d[c('household_id','S','Z')]); b <- unique(x[c('bootstrap_household_id','S','Z')])
  expect_equal(table(a$S,a$Z),table(b$S,b$Z))
  expect_true(all(table(x$bootstrap_household_id)==2))
  y <- d; y$Z[1] <- 1-y$Z[1]
  expect_error(stratified_household_draw(y,bootstrap_streams(1,1)[[1]]),'inconsistent')
})

test_that('household multiplicity agrees with explicit duplication for weighted fits', {
  d <- data.frame(household_id=rep(1:8,each=2), x=rep(c(0,1),8),
                  y=rep(c(0,1,1,0),4), q=rep(c(1,2,1.5,.8),4))
  x <- paired_household_draw(d,bootstrap_streams(42,1)[[1]])
  counts <- table(x$household_id); m <- as.numeric(counts[as.character(d$household_id)]); m[is.na(m)] <- 0
  expect_equal(weighted.mean(x$y,x$q),weighted.mean(d$y[m>0],(d$q*m)[m>0]))
  explicit <- glm(y~x,data=x,weights=q,family=quasibinomial())
  d$wm <- d$q*m
  compressed <- glm(y~x,data=d[m>0,],weights=wm,family=quasibinomial())
  expect_equal(unname(coef(explicit)),unname(coef(compressed)),tolerance=1e-7)
})

test_that('replicate seeds give identical synthetic serial and forked draws', {
  skip_on_os('windows')
  d <- data.frame(household_id=rep(1:5,each=2),value=1:10)
  streams <- bootstrap_streams(7,4)
  f <- function(i) paired_household_draw(d,streams[[i]])
  expect_identical(lapply(1:4,f),parallel::mclapply(1:4,f,mc.cores=2,mc.set.seed=FALSE))
})

test_that('nuisance predictions are returned once and auxiliary prediction failures remain local', {
  source('scripts/observational-functions.R'); source('scripts/diagnostic-functions.R')
  set.seed(12); d <- data.frame(x=rnorm(120)); d$D <- rbinom(120,1,.5)
  d$y <- rbinom(120,1,plogis(-.2+.2*d$x+.1*d$D)); d$survey_weight <- runif(120,.8,1.2)
  d$q <- d$survey_weight/mean(d$survey_weight)
  logistic <- glm(D~x,data=d,weights=q,family=quasibinomial())
  m0 <- glm(y~x,data=d[d$D==0,],weights=q,family=quasibinomial())
  m1 <- glm(y~x,data=d[d$D==1,],weights=q,family=quasibinomial())
  e <- fitted(logistic)
  f <- list(logistic=logistic,outcome0=m0,outcome1=m1,exact=list(fitted.values=e),over=list(fitted.values=e),
    status=c(logistic=TRUE,outcome0=TRUE,outcome1=TRUE,cbps_exact=TRUE,cbps_over=TRUE))
  ordinary <- restricted_estimates(d,f,'x')
  shared <- restricted_estimates(d,f,'x',return_predictions=TRUE)
  nuisance <- attr(shared,'nuisance_predictions'); attr(shared,'nuisance_predictions') <- NULL
  expect_equal(shared,ordinary)
  expect_equal(unname(nuisance$m0),as.numeric(predict(m0,newdata=d,type='response')))
  expect_equal(unname(nuisance$scores$logistic),as.numeric(e))
  f$outcome0 <- list()
  bad <- restricted_estimates(d,f,'x',return_predictions=TRUE)
  expect_equal(bad$status[bad$estimator=='outcome_regression'],'failed')
  expect_equal(bad$status[bad$estimator=='naive'],'ok')
  expect_equal(bad$status[bad$estimator=='logistic_hajek'],'ok')
})

test_that('core failure alerts count missing and invalid outcomes separately', {
  x <- expand.grid(outcome=c('medical_debt','borrowing','primary_care_utilization'),estimator=c('logistic_aipw','cbps_aipw','standardized_iv'),stringsAsFactors=FALSE)
  x$target <- 'full'; x$spec <- ifelse(x$estimator=='standardized_iv','design','X2')
  x$metric <- ifelse(x$estimator=='standardized_iv','wald','ate'); x$value <- 1; x$status <- 'ok'
  bad <- x; bad$status[1] <- 'failed'; bad$value[1] <- NA_real_
  rates <- core_failure_rates(list(list(statistics=x),list(statistics=bad)))
  expect_equal(rates$failure_rate[1],.5)
  expect_true(all(rates$failure_rate[-1]==0))
})


test_that('monitoring catches crossed thresholds for arbitrary batch sizes and resumes', {
  expect_true(monitor_threshold_crossed(99,102))
  expect_true(monitor_threshold_crossed(118,125))
  expect_true(monitor_threshold_crossed(98,145))
  expect_false(monitor_threshold_crossed(100,119))
  expect_false(monitor_threshold_crossed(0,99))
  expect_error(monitor_threshold_crossed(5,4),'Invalid')
})
