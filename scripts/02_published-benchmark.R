# Replicate the first-year QJE survey analysis and audit its experimental design.
d <- readRDS("data/processed/01_candidate-first-year.rds")
required <- c("person_id", "household_id", "treatment", "numhh_list", "sample_12m",
              "returned_12m", "sample_12m_resp", "weight_12m", "weight_intensive_12m",
              "weight_newlottery_12m", "wave_survey12m", "ohp_all_ever_firstn_30sep2009",
              "cost_any_owe_12m", "birthyear_list", "female_list", "english_list",
              "self_list", "first_day_list", "last_day_list", "week_list", "have_phone_list",
              "pobox_list", "zip_msa_list", "snap_ever_presurvey12m", "snap_tot_hh_presurvey12m",
              "tanf_ever_presurvey12m", "tanf_tot_hh_presurvey12m")
missing_columns <- setdiff(required, names(d))
dir.create("results/tables", recursive = TRUE, showWarnings = FALSE)
if (length(missing_columns)) {
  write.csv(data.frame(check = "missing_required_column", detail = missing_columns),
            "results/tables/02_integrity-audit.csv", row.names = FALSE)
  stop("Missing required columns: ", paste(missing_columns, collapse = ", "))
}

responders <- subset(d, sample_12m_resp == 1)
invalid_weights <- sum(!is.finite(responders$weight_12m) | responders$weight_12m <= 0)
assignments <- aggregate(treatment ~ household_id, d, function(x) length(unique(x)))
inconsistent_households <- sum(assignments$treatment != 1)
integrity <- data.frame(check = c("missing_required_columns", "invalid_responder_weights",
                                  "inconsistent_household_assignments", "missing_household_id",
                                  "missing_lottery_assignment", "missing_responder_model_values"),
                        count = c(length(missing_columns), invalid_weights, inconsistent_households,
                                  sum(is.na(d$household_id)), sum(is.na(d$treatment)),
                                  sum(!complete.cases(responders[c("numhh_list", "wave_survey12m",
                                                                    "ohp_all_ever_firstn_30sep2009")]))))
write.csv(integrity, "results/tables/02_integrity-audit.csv", row.names = FALSE)
if (any(integrity$count != 0)) stop("Data integrity checks failed; see 02_integrity-audit.csv")

debt <- subset(responders, !is.na(cost_any_owe_12m))
controls <- "factor(numhh_list) * factor(wave_survey12m)"
fit_ols <- function(outcome, data) {
  fixest::feols(as.formula(paste(outcome, "~ treatment +", controls)), data = data,
                weights = ~weight_12m, cluster = ~household_id, notes = FALSE)
}
fs_all <- fit_ols("ohp_all_ever_firstn_30sep2009", responders)
fs_debt <- fit_ols("ohp_all_ever_firstn_30sep2009", debt)
itt <- fit_ols("cost_any_owe_12m", debt)
iv <- fixest::feols(cost_any_owe_12m ~ factor(numhh_list) * factor(wave_survey12m) |
                      ohp_all_ever_firstn_30sep2009 ~ treatment,
                    data = debt, weights = ~weight_12m, cluster = ~household_id, notes = FALSE)
coefficient <- function(model, name) {
  c(estimate = unname(coef(model)[name]), se = unname(fixest::se(model)[name]))
}
mean_control <- with(subset(debt, treatment == 0), weighted.mean(cost_any_owe_12m, weight_12m))
benchmark <- data.frame(
  measure = c("control_mean_debt", "itt_debt", "first_stage_all_respondents",
              "first_stage_debt_sample", "iv_debt"),
  estimate = c(mean_control, coefficient(itt, "treatment")[1], coefficient(fs_all, "treatment")[1],
               coefficient(fs_debt, "treatment")[1], coefficient(iv, "fit_ohp_all_ever_firstn_30sep2009")[1]),
  se = c(NA, coefficient(itt, "treatment")[2], coefficient(fs_all, "treatment")[2],
         coefficient(fs_debt, "treatment")[2], coefficient(iv, "fit_ohp_all_ever_firstn_30sep2009")[2]),
  n = c(sum(debt$treatment == 0), nrow(debt), nrow(responders), nrow(debt), nrow(debt)),
  paper_estimate = c(0.597, -0.052, 0.290, NA, -0.180),
  paper_se = c(NA, 0.0076, 0.0066, NA, 0.026))
write.csv(benchmark, "results/tables/02_replication-benchmark.csv", row.names = FALSE)

# Each rate uses the preceding stage as its denominator, within lottery arm.
stages <- list(invited = d$sample_12m == 1,
               returned = d$sample_12m == 1 & !is.na(d$returned_12m) & d$returned_12m == 1,
               positive_weight_respondent = d$sample_12m_resp == 1,
               debt_observed = d$sample_12m_resp == 1 & !is.na(d$cost_any_owe_12m))
selection <- do.call(rbind, lapply(0:1, function(z) {
  previous <- d$treatment == z
  do.call(rbind, lapply(names(stages), function(stage) {
    current <- previous & stages[[stage]]
    result <- data.frame(lottery = z, stage = stage, denominator = sum(previous),
                         n = sum(current), rate = sum(current) / sum(previous))
    previous <<- current
    result
  }))
}))
write.csv(selection, "results/tables/02_survey-selection.csv", row.names = FALSE)

# Weight components are defined for invitees, including zero-weight nonrespondents.
weight_audit <- data.frame(
  invited = sum(d$sample_12m == 1), returned = sum(d$returned_12m == 1, na.rm = TRUE),
  returned_zero_weight = sum(d$returned_12m == 1 & d$weight_12m == 0, na.rm = TRUE),
  positive_weight_respondents = nrow(responders),
  maximum_product_difference = max(abs(d$weight_12m - d$weight_intensive_12m * d$weight_newlottery_12m), na.rm = TRUE))
write.csv(weight_audit, "results/tables/02_weight-audit.csv", row.names = FALSE)

strata <- do.call(rbind, lapply(1:3, function(size) do.call(rbind, lapply(0:1, function(z) {
  x <- subset(debt, numhh_list == size & treatment == z)
  data.frame(household_size = size, lottery = z, people = nrow(x),
             households = length(unique(x$household_id)), weight = sum(x$weight_12m),
             share_of_arm_weight = sum(x$weight_12m) / sum(debt$weight_12m[debt$treatment == z]),
             share_of_sample_weight = sum(x$weight_12m) / sum(debt$weight_12m))
}))))
write.csv(strata, "results/tables/02_household-strata.csv", row.names = FALSE)

# SMD uses each group's weighted population variance and available observations.
variables <- c("birthyear_list", "female_list", "english_list", "self_list", "first_day_list",
               "last_day_list", "week_list", "have_phone_list", "pobox_list", "zip_msa_list",
               "snap_ever_presurvey12m", "snap_tot_hh_presurvey12m", "tanf_ever_presurvey12m",
               "tanf_tot_hh_presurvey12m", "household_size_1", "household_size_2", "household_size_3")
d$household_size_1 <- as.integer(d$numhh_list == 1)
d$household_size_2 <- as.integer(d$numhh_list == 2)
d$household_size_3 <- as.integer(d$numhh_list == 3)
debt <- subset(d, sample_12m_resp == 1 & !is.na(cost_any_owe_12m))
balance <- function(data, group, weights, sample_name, standardize_size = FALSE) {
  do.call(rbind, lapply(variables, function(variable) {
    x <- as.numeric(data[[variable]])
    g <- data[[group]]
    w <- if (weights) data$weight_12m else rep(1, nrow(data))
    if (standardize_size) {
      # Standardize both lottery arms to the same household-size distribution.
      available <- !is.na(x) & !is.na(g) & is.finite(w) & w > 0
      for (size in 1:3) {
        in_size <- available & data$numhh_list == size
        total <- sum(w[in_size])
        for (level in 0:1) {
          cell <- in_size & g == level
          if (sum(w[cell]) > 0) w[cell] <- w[cell] * total / sum(w[cell])
        }
      }
    }
    stats <- lapply(0:1, function(level) {
      keep <- !is.na(x) & !is.na(g) & g == level & is.finite(w) & w > 0
      if (!any(keep)) return(c(n = 0, mean = NA, variance = NA))
      m <- weighted.mean(x[keep], w[keep])
      c(n = sum(keep), mean = m, variance = weighted.mean((x[keep] - m)^2, w[keep]))
    })
    sd_pooled <- sqrt((stats[[1]]["variance"] + stats[[2]]["variance"]) / 2)
    data.frame(sample = sample_name, comparison = group, size_standardized = standardize_size, variable = variable,
               n_0 = unname(stats[[1]]["n"]), n_1 = unname(stats[[2]]["n"]),
               mean_0 = unname(stats[[1]]["mean"]), mean_1 = unname(stats[[2]]["mean"]),
               smd = if (is.finite(sd_pooled) && sd_pooled > 0)
                 unname((stats[[2]]["mean"] - stats[[1]]["mean"]) / sd_pooled) else NA_real_)
  }))
}
balance_results <- rbind(balance(d, "treatment", FALSE, "lottery_list"),
                         balance(d, "treatment", FALSE, "lottery_list", TRUE),
                         balance(debt, "treatment", TRUE, "debt_respondents"),
                         balance(debt, "treatment", TRUE, "debt_respondents", TRUE),
                         balance(debt, "ohp_all_ever_firstn_30sep2009", TRUE, "debt_respondents"))
write.csv(balance_results, "results/tables/02_baseline-balance.csv", row.names = FALSE)

# ED records cover a geographic subsample and are not merged into the analysis sample.
ed_path <- "data/raw/OHIE_Public_Use_Files/OHIE_Data/oregonhie_ed_vars.dta"
if (file.exists(ed_path)) {
  ed <- haven::read_dta(ed_path)
  ed_vars <- grep("_pre_", names(ed), value = TRUE)
  debt_ed <- match(debt$person_id, ed$person_id)
  ed_audit <- do.call(rbind, lapply(ed_vars, function(variable) {
    x <- ed[[variable]]
    data.frame(variable = variable, label = as.character(attr(x, "label")),
               ed_records_nonmissing = sum(!is.na(x)),
               debt_sample_nonmissing = sum(!is.na(x[debt_ed])), debt_sample_n = nrow(debt))
  }))
  write.csv(ed_audit, "results/tables/02_pre-lottery-ed-availability.csv", row.names = FALSE)
}

print(benchmark, row.names = FALSE)
