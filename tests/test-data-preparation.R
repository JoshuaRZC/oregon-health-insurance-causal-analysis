library(testthat)

script <- normalizePath("scripts/01_data-preparation.R")

write_test_data <- function(duplicate_id = FALSE) {
  dir.create("data/raw", recursive = TRUE)

  descriptive <- data.frame(
    person_id = c(3, 1, 2), household_id = c(13, 11, 12),
    treatment = c(0, 1, 0)
  )
  stateprograms <- data.frame(
    person_id = c(2, 3, 1), ohp_all_ever_firstn_30sep2009 = c(0, 1, 1)
  )
  if (duplicate_id) stateprograms$person_id[3] <- 2
  survey <- data.frame(
    person_id = c(1, 3, 2), sample_12m = c(1, 1, 0),
    returned_12m = c(1, 0, NA), sample_12m_resp = c(1, 0, 0),
    weight_12m = c(1, 1, NA), cost_any_owe_12m = c(1, NA, NA),
    cost_borrow_12m = c(0, NA, NA), doc_any_12m = c(1, NA, NA)
  )

  haven::write_dta(descriptive, "data/raw/oregonhie_descriptive_vars.dta")
  haven::write_dta(stateprograms, "data/raw/oregonhie_stateprograms_vars.dta")
  haven::write_dta(survey, "data/raw/oregonhie_survey12m_vars.dta")
}

test_that("data preparation joins records by person ID", {
  withr::with_tempdir({
    write_test_data()
    source(script, local = new.env())

    result <- readRDS("data/processed/01_candidate-first-year.rds")
    result <- result[match(c(1, 2, 3), result$person_id), ]
    expect_equal(result$person_id, c(1, 2, 3))
    expect_equal(result$treatment, c(1, 0, 0))
    expect_equal(result$ohp_all_ever_firstn_30sep2009, c(1, 0, 1))
    expect_equal(result$cost_any_owe_12m, c(1, NA, NA))

    flow <- read.csv("results/tables/01_sample-flow.csv")
    expect_equal(flow$n[match(c("all", "invited", "returned", "debt_observed"), flow$sample)],
                 c(3, 2, 1, 1))
  })
})

test_that("duplicate person IDs stop the join", {
  withr::with_tempdir({
    write_test_data(duplicate_id = TRUE)
    expect_error(source(script, local = new.env()), "duplicate_id")
    expect_false(file.exists("data/processed/01_candidate-first-year.rds"))
  })
})
