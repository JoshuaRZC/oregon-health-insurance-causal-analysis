source("scripts/iv-functions.R")
source("scripts/plotting-functions.R")

# Reconstruct the outcome-specific M2 samples and their original survey weights.
raw <- as.data.frame(readRDS("data/processed/01_candidate-first-year.rds"))
predictions <- readRDS("data/processed/03_observational-diagnostics.rds")
config <- yaml::read_yaml("configs/analysis.yml")
outcomes <- c(medical_debt = "cost_any_owe_12m", borrowing = "cost_borrow_12m",
              primary_care_utilization = "doc_any_12m")
benchmark <- read.csv("results/tables/03_common-sample-benchmark.csv")
results <- strata <- distributions <- joint <- stratum_joint <- moments <- stratum_moments <- checks <- list()
samples <- list()

# Standardize lottery arms to household-size distributions for both target populations.
for (outcome in names(outcomes)) {
  p <- predictions[[paste0(outcome, "_X2")]]
  ix <- match(p$person_id, raw$person_id)
  if (anyNA(ix) || anyDuplicated(p$person_id) || anyDuplicated(raw$person_id)) stop("Invalid person_id merge")
  d <- raw[ix, ]
  if (any(d[[outcomes[[outcome]]]] != p$y) || any(d[[config$treatment]] != p$D) ||
      any(d$weight_12m != p$survey_weight)) stop("M2 sample mismatch: ", outcome)
  d$S <- d$numhh_list; d$Z <- d$treatment; d$D <- p$D; d$Y <- p$y; d$q <- p$survey_weight
  samples[[outcome]] <- d
  for (target in c("full", "size_1_2")) {
    dat <- if (target == "full") d else d[d$S %in% 1:2, ]
    iv <- standardized_iv(dat)
    check <- check_joint_identities(iv)
    if (any(check$min_probability < -1e-12) || any(abs(check$sum_probability - 1) > 1e-12) ||
        any(abs(as.matrix(check[, 4:7])) > 1e-12)) stop("Joint probability identity failed")
    check$scope <- "standardized"; check$stratum <- NA
    by_stratum <- check_stratum_joint(iv)
    if (any(by_stratum$min_probability < -1e-12) || any(abs(by_stratum$sum_probability - 1) > 1e-12) ||
        any(abs(as.matrix(by_stratum[, 5:8])) > 1e-12)) stop("Stratum joint probability identity failed")
    by_stratum$scope <- "stratum"
    check <- rbind(check[names(by_stratum)], by_stratum)
    check$outcome <- outcome; check$target <- target; checks[[length(checks) + 1]] <- check

    # Compare the standardized Wald estimate with household-clustered regressions.
    fs <- fixest::feols(D ~ Z + factor(S), data = dat, weights = ~q, cluster = ~household_id, notes = FALSE)
    b <- fixest::feols(Y ~ factor(S) * factor(wave_survey12m) | D ~ Z, data = dat,
                        weights = ~q, cluster = ~household_id, notes = FALSE)
    original_fs <- fixest::feols(D ~ Z + factor(S) * factor(wave_survey12m), data = dat,
                                 weights = ~q, cluster = ~household_id, notes = FALSE)
    summary <- iv$summary
    summary$outcome <- outcome; summary$target <- target
    summary$wald_ci_low <- summary$wald - qnorm(.975) * summary$wald_se
    summary$wald_ci_high <- summary$wald + qnorm(.975) * summary$wald_se
    summary$regression_first_stage <- unname(coef(fs)["Z"])
    summary$regression_first_stage_se <- unname(fixest::se(fs)["Z"])
    summary$regression_wald_f <- (summary$regression_first_stage / summary$regression_first_stage_se)^2
    summary$wave_regression_first_stage <- unname(coef(original_fs)["Z"])
    summary$qje_style_2sls <- unname(coef(b)["fit_D"])
    summary$qje_style_2sls_se <- unname(fixest::se(b)["fit_D"])
    if (target == "full") {
      prior <- benchmark[benchmark$outcome == outcome, ]
      if (abs(summary$qje_style_2sls - prior$iv) > 1e-10 || abs(summary$qje_style_2sls_se - prior$iv_se) > 1e-10)
        stop("Common-sample benchmark mismatch: ", outcome)
    }
    results[[length(results) + 1]] <- summary
    for (item in c("stratum", "joint", "cells", "moments", "stratum_moments")) {
      x <- iv[[item]]; x$outcome <- outcome; x$target <- target
      if (item == "stratum") strata[[length(strata) + 1]] <- x
      if (item == "joint") joint[[length(joint) + 1]] <- x
      if (item == "cells") stratum_joint[[length(stratum_joint) + 1]] <- x
      if (item == "moments") moments[[length(moments) + 1]] <- x
      if (item == "stratum_moments") stratum_moments[[length(stratum_moments) + 1]] <- x
    }
    for (z in 0:1) for (dd in 0:1) {
      take <- dat$Z == z & dat$D == dd
      distributions[[length(distributions) + 1]] <- data.frame(outcome = outcome, target = target, Z = z, D = dd,
        n = sum(take), households = length(unique(dat$household_id[take])),
        weight = sum(dat$q[take]), weighted_joint_proportion = sum(dat$q[take]) / sum(dat$q),
        weighted_conditional_Z = sum(dat$q[take]) / sum(dat$q[dat$Z == z]))
    }
  }
}

# Save standardized estimates, joint probabilities, and stratum diagnostics.
write.csv(do.call(rbind, results), "results/tables/06_standardized-iv.csv", row.names = FALSE)
write.csv(do.call(rbind, strata), "results/tables/06_household-strata.csv", row.names = FALSE)
write.csv(do.call(rbind, distributions), "results/tables/06_lottery-enrollment.csv", row.names = FALSE)
write.csv(do.call(rbind, joint), "results/tables/06_standardized-joint.csv", row.names = FALSE)
write.csv(do.call(rbind, stratum_joint), "results/tables/06_stratum-joint.csv", row.names = FALSE)
write.csv(do.call(rbind, moments), "results/tables/06_standardized-moments.csv", row.names = FALSE)
write.csv(do.call(rbind, checks), "results/tables/06_joint-checks.csv", row.names = FALSE)
write.csv(do.call(rbind, stratum_moments), "results/tables/06_stratum-moments.csv", row.names = FALSE)

# Table III uses matched-notification windows for the full sample and first-notification windows for the survey sample.
programs <- data.frame(program = c("snap_participation", "snap_household_amount", "tanf_participation", "tanf_household_amount"),
  full_y = c("snap_ever_matchn_30sep2009", "snap_tot_hh_30sep2009", "tanf_ever_matchn_30sep2009", "tanf_tot_hh_30sep2009"),
  full_pre = c("snap_ever_prenotify07", "snap_tot_hh_prenotify07", "tanf_ever_prenotify07", "tanf_tot_hh_prenotify07"),
  survey_y = c("snap_ever_firstn_survey12m", "snap_tot_hh_firstn_survey12m", "tanf_ever_firstn_survey12m", "tanf_tot_hh_firstn_survey12m"),
  survey_pre = c("snap_ever_presurvey12m", "snap_tot_hh_presurvey12m", "tanf_ever_presurvey12m", "tanf_tot_hh_presurvey12m"),
  paper_full_mean = c(.606,1776,.031,124), paper_full_itt = c(.017,61.3,.0011,-1.659),
  paper_full_se = c(.0029,15,.0013,5.813), paper_survey_mean = c(.622,2202,.023,100),
  paper_survey_itt = c(.023,122.4,.0019,-4.991), paper_survey_se = c(.0054,33.4,.0025,10.884))
program_results <- list()
for (i in seq_len(nrow(programs))) for (sample_name in c("paper_full", "paper_survey", "debt_common")) {
  a <- programs[i, ]
  if (sample_name == "paper_full") {
    dat <- raw; outcome_var <- a$full_y; pre_var <- a$full_pre; dat$q <- 1
    controls <- "factor(numhh_list) + factor(draw_lottery)"
  } else {
    dat <- if (sample_name == "paper_survey") subset(raw, sample_12m_resp == 1) else samples$medical_debt
    outcome_var <- a$survey_y; pre_var <- a$survey_pre; dat$q <- dat$weight_12m
    controls <- "factor(numhh_list) * factor(wave_survey12m)"
  }
  f <- as.formula(paste(outcome_var, "~ treatment +", controls, "+", pre_var))
  fit <- fixest::feols(f, data = dat, weights = ~q, cluster = ~household_id, notes = FALSE)
  mu <- weighted.mean(dat[[outcome_var]][dat$treatment == 0], dat$q[dat$treatment == 0])
  program_results[[length(program_results) + 1]] <- data.frame(program = a$program, sample = sample_name,
    outcome_variable = outcome_var, adjustment_variable = pre_var, n = nobs(fit), control_mean = mu,
    itt = unname(coef(fit)["treatment"]), se = unname(fixest::se(fit)["treatment"]),
    paper_control_mean = if (sample_name == "paper_full") a$paper_full_mean else if (sample_name == "paper_survey") a$paper_survey_mean else NA,
    paper_itt = if (sample_name == "paper_full") a$paper_full_itt else if (sample_name == "paper_survey") a$paper_survey_itt else NA,
    paper_se = if (sample_name == "paper_full") a$paper_full_se else if (sample_name == "paper_survey") a$paper_survey_se else NA)
}
program_results <- do.call(rbind, program_results)
write.csv(program_results, "results/tables/06_snap-tanf-itt.csv", row.names = FALSE)

# Compare IV estimates and illustrate enrollment rates by household size.
iv_results <- do.call(rbind, results)
plot_iv <- subset(iv_results, target == "full")
plot_iv <- rbind(data.frame(outcome = plot_iv$outcome, method = "Standardized Wald", estimate = plot_iv$wald, se = plot_iv$wald_se),
                 data.frame(outcome = plot_iv$outcome, method = "QJE-style 2SLS", estimate = plot_iv$qje_style_2sls, se = plot_iv$qje_style_2sls_se))
plot_iv$outcome <- factor(plot_iv$outcome, levels = names(outcomes), labels = c("Medical debt", "Borrowing or late bills", "Primary care utilization"))
p1 <- ggplot2::ggplot(plot_iv, ggplot2::aes(x = estimate * 100, y = outcome, color = method, shape = method)) +
  ggplot2::geom_vline(xintercept = 0, color = "grey60") +
  ggplot2::geom_errorbar(ggplot2::aes(xmin = (estimate - qnorm(.975) * se) * 100, xmax = (estimate + qnorm(.975) * se) * 100), width = .15, position = ggplot2::position_dodge(width = .5)) +
  ggplot2::geom_point(size = 3, position = ggplot2::position_dodge(width = .5)) +
  ggplot2::labs(title = "Lottery-based IV estimates", subtitle = "95% normal intervals; household-clustered analytical SEs", x = "IV estimate (percentage points)", y = NULL, color = NULL, shape = NULL) +
  ggplot2::theme_minimal(base_size = 10) + ggplot2::theme(legend.position = "bottom")
save_figure("06_iv-benchmark-comparison", p1, 8, 5)
stratum_table <- do.call(rbind, strata)
plot_strata <- subset(stratum_table, outcome == "medical_debt" & target == "full")
plot_rates <- rbind(data.frame(size = plot_strata$stratum, lottery = "Not selected", rate = plot_strata$D_z0),
                    data.frame(size = plot_strata$stratum, lottery = "Selected", rate = plot_strata$D_z1))
p2 <- ggplot2::ggplot() +
  ggplot2::geom_segment(data = plot_strata,
    ggplot2::aes(x = stratum, xend = stratum, y = D_z0 * 100, yend = D_z1 * 100,
                 linetype = factor(stratum == 3)), color = "grey55", linewidth = .7, show.legend = FALSE) +
  ggplot2::scale_linetype_manual(values = c("FALSE" = "solid", "TRUE" = "dashed")) +
  ggplot2::geom_point(data = plot_rates, ggplot2::aes(x = size, y = rate * 100, color = lottery), size = 3) +
  ggplot2::geom_text(data = plot_rates, ggplot2::aes(x = size, y = rate * 100, label = sprintf("%.1f%%", rate * 100)),
                     nudge_x = -.08, hjust = 1, size = 3.3) +
  ggplot2::geom_text(data = plot_strata,
    ggplot2::aes(x = stratum + .08, y = (D_z0 + D_z1) * 50,
                 label = sprintf("%+.1f pp", (D_z1 - D_z0) * 100)), hjust = 0, size = 3.3) +
  ggplot2::scale_x_continuous(breaks = 1:3, limits = c(.6, 3.5)) +
  ggplot2::labs(title = "Medicaid enrollment by lottery assignment", subtitle = "Survey-weighted rates; size-3 controls: 6 people, 3 households", x = "Household members on lottery list", y = "Ever enrolled in Medicaid (%)", color = NULL) +
  ggplot2::theme_minimal(base_size = 10) + ggplot2::theme(legend.position = "bottom")
save_figure("06_enrollment-by-lottery", p2, 8, 5)
print(iv_results[, c("outcome", "target", "n", "reduced_form", "first_stage", "wald", "wald_se", "qje_style_2sls")], row.names = FALSE)
print(program_results[, c("program", "sample", "n", "control_mean", "itt", "se", "paper_itt")], row.names = FALSE)
