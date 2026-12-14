library(testthat)
script <- normalizePath("scripts/02_published-benchmark.R")

make_candidate <- function() {
  set.seed(256)
  n <- 240
  d <- data.frame(person_id = seq_len(n), household_id = seq_len(n),
                  treatment = rep(0:1, length.out = n), numhh_list = rep(1:3, length.out = n),
                  sample_12m = 1, returned_12m = 1, sample_12m_resp = 1,
                  weight_12m = 1, weight_intensive_12m = 1, weight_newlottery_12m = 1,
                  wave_survey12m = rep(rep(1:2, each = 6), length.out = n),
                  ohp_all_ever_firstn_30sep2009 = rbinom(n, 1, 0.4),
                  cost_any_owe_12m = rbinom(n, 1, 0.5))
  for (name in c("birthyear_list", "female_list", "english_list", "self_list", "first_day_list",
                 "last_day_list", "week_list", "have_phone_list", "pobox_list", "zip_msa_list",
                 "snap_ever_presurvey12m", "snap_tot_hh_presurvey12m", "tanf_ever_presurvey12m",
                 "tanf_tot_hh_presurvey12m")) d[[name]] <- rbinom(n, 1, 0.5)
  d
}

run_benchmark <- function(d) {
  dir.create("data/processed", recursive = TRUE)
  saveRDS(d, "data/processed/01_candidate-first-year.rds")
  source(script, local = new.env())
}

test_that("benchmark uses the outcome sample and IV equals ITT divided by first stage", {
  withr::with_tempdir({
    d <- make_candidate()
    d$cost_any_owe_12m[1:5] <- NA
    run_benchmark(d)
    b <- read.csv("results/tables/02_replication-benchmark.csv")
    expect_equal(b$n[match("first_stage_all_respondents", b$measure)], 240)
    expect_equal(b$n[match("itt_debt", b$measure)], 235)
    estimate <- setNames(b$estimate, b$measure)
    expect_equal(unname(estimate["iv_debt"]),
                 unname(estimate["itt_debt"] / estimate["first_stage_debt_sample"]), tolerance = 1e-8)
    expect_true(all(read.csv("results/tables/02_integrity-audit.csv")$count == 0))
  })
})

test_that("invalid weights and conflicting household assignments stop analysis", {
  withr::with_tempdir({
    d <- make_candidate()
    d$weight_12m[1] <- 0
    expect_error(run_benchmark(d), "integrity")
    expect_equal(read.csv("results/tables/02_integrity-audit.csv")$count[2], 1)
  })
  withr::with_tempdir({
    d <- make_candidate()
    d$household_id[2] <- d$household_id[1]
    expect_error(run_benchmark(d), "integrity")
    expect_equal(read.csv("results/tables/02_integrity-audit.csv")$count[3], 1)
  })
})
