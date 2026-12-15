source("scripts/plotting-functions.R")
source("scripts/observational-functions.R")
source("scripts/diagnostic-functions.R")

# Load the frozen samples and construct common diagnostic features for all specifications.
config <- yaml::read_yaml("configs/analysis.yml")
raw <- as.data.frame(readRDS("data/processed/01_candidate-first-year.rds"))
predictions <- readRDS("data/processed/03_observational-diagnostics.rds")
existing <- read.csv("results/tables/03_observational-estimates.csv")
x0 <- unlist(config$covariate_sets$X0)
x1 <- c(x0, unlist(config$covariate_sets$X1)[-1])
x2 <- c(x1, unlist(config$covariate_sets$X2)[-1])
terms <- paste(x2, collapse = " + ")
raw$age_decade <- (config$reference_year - raw$birthyear_list) / 10
raw$log1p_snap_amount <- log1p(raw$snap_tot_hh_presurvey12m)
raw$log1p_tanf_amount <- log1p(raw$tanf_tot_hh_presurvey12m)

# These nonlinear terms and raw benefit amounts are not all in the fitted model basis.
raw$age_squared <- raw$age_decade^2
raw$age_female <- raw$age_decade * raw$female_list
raw$size2_snap <- as.integer(raw$numhh_list == 2) * raw$snap_ever_presurvey12m
raw$snap_tanf <- raw$snap_ever_presurvey12m * raw$tanf_ever_presurvey12m
basis_formula <- as.formula(paste("~", terms))
extra <- c("age_squared", "age_female", "size2_snap", "snap_tanf",
           "snap_tot_hh_presurvey12m", "tanf_tot_hh_presurvey12m")
outcomes <- c("medical_debt", "borrowing", "primary_care_utilization")
models <- c("logistic", "cbps_exact", "cbps_over")
balance <- summaries <- weights <- scores <- support <- tails <- trim_flow <- trim_estimates <- list()
trim_ids <- list(); plot_data <- list()

# Join saved predictions to the candidate data using person_id.
for (outcome in outcomes) {
  for (spec in c("X0", "X1", "X2")) {
    key <- paste(outcome, spec, sep = "_")
    p <- predictions[[key]]
    if (anyDuplicated(p$person_id) || anyDuplicated(raw$person_id)) stop("Duplicate person_id")
    indices <- match(p$person_id, raw$person_id)
    if (anyNA(indices)) stop("Missing person_id in candidate data")
    d <- cbind(p, raw[indices, setdiff(names(raw), names(p)), drop = FALSE])
    if (!identical(d$person_id, p$person_id) || any(d$D != d[[config$treatment]]) ||
        any(d$survey_weight != d[[config$survey_weight]])) stop("M2 data do not match candidate data")
    x <- model.matrix(basis_formula, d)[, -1, drop = FALSE]
    x <- cbind(x, as.matrix(d[extra]))
    q <- d$survey_weight

    # Compare each group with the other group and with the survey-weighted target.
    for (method in c("unadjusted", models)) {
      w <- if (method == "unadjusted") q else d[[paste0(method, "_weight")]]
      b <- balance_diagnostics(x, d$D, q, w)
      b$outcome <- outcome; b$specification <- spec; b$method <- method
      b$feature_type <- ifelse(b$variable %in% extra, "out_of_basis", "X2_basis")
      balance[[length(balance) + 1]] <- b
      for (comparison in c("treated_control", "treated_target", "control_target")) {
        vals <- abs(b[[paste0("smd_", comparison)]])
        for (feature in c("all", "X2_basis", "out_of_basis")) {
          v <- vals[if (feature == "all") rep(TRUE, length(vals)) else b$feature_type == feature]
          v <- v[is.finite(v)]
          summaries[[length(summaries) + 1]] <- data.frame(outcome = outcome, specification = spec,
            method = method, comparison = comparison, feature_type = feature, variables = length(v),
            max_abs_smd = if (length(v)) max(v) else NA_real_, mean_abs_smd = if (length(v)) mean(v) else NA_real_,
            n_above_0_1 = sum(v > .1), n_above_0_05 = sum(v > .05))
        }
      }
    }

    # Examine common support and distinguish survey, propensity, and composite weights.
    for (model in models) {
      e <- d[[paste0(model, "_ps")]]
      limits <- sapply(0:1, function(g) range(e[d$D == g]))
      support[[length(support) + 1]] <- data.frame(outcome = outcome, specification = spec, model = model,
        control_min = limits[1, 1], control_max = limits[2, 1], treated_min = limits[1, 2], treated_max = limits[2, 2],
        common_min = max(limits[1, ]), common_max = min(limits[2, ]),
        n_outside_common = sum(e < max(limits[1, ]) | e > min(limits[2, ])),
        weight_outside_common_share = sum(q[e < max(limits[1, ]) | e > min(limits[2, ])]) / sum(q))
      for (g in 0:1) {
        sel <- d$D == g
        probabilities <- c(0, .01, .05, .25, .5, .75, .95, .99, 1)
        scores[[length(scores) + 1]] <- data.frame(outcome = outcome, specification = spec, model = model, group = g,
          probability = probabilities, quantile = weighted_quantile(e[sel], q[sel], probabilities))
        for (threshold in c(.01, .05)) {
          tail <- e[sel] < threshold | e[sel] > 1 - threshold
          tails[[length(tails) + 1]] <- data.frame(outcome = outcome, specification = spec, model = model, group = g,
            threshold = threshold, n = sum(tail), n_group = sum(sel), survey_weight_share = sum(q[sel][tail]) / sum(q[sel]))
        }
        inverse <- if (g == 1) 1 / e[sel] else 1 / (1 - e[sel])
        for (type in c("survey", "inverse_propensity", "composite")) {
          w <- switch(type, survey = q[sel], inverse_propensity = inverse, composite = q[sel] * inverse)
          weights[[length(weights) + 1]] <- cbind(data.frame(outcome = outcome, specification = spec,
            model = model, group = g, weight_type = type), weight_statistics(w))
        }
      }
      if (outcome == "medical_debt" && spec == "X2") {
        plot_data[[model]] <- data.frame(model = model, group = factor(d$D, labels = c("Not enrolled", "Enrolled")),
                                        score = e, survey_weight = q,
                                        composite_weight = d[[paste0(model, "_weight")]])
      }
    }

    # Define one logistic-based restricted sample for all estimators at each threshold.
    if (spec == "X2") {
      for (threshold in c(.01, .05)) {
        e <- d$logistic_ps
        retained <- e >= threshold & e <= 1 - threshold
        sub <- d[retained, ]
        trim_ids[[paste(outcome, threshold, sep = "_")]] <- list(retained = sub$person_id, excluded = d$person_id[!retained])
        full_ranges <- sapply(0:1, function(g) range(e[d$D == g]))
        retained_ranges <- sapply(0:1, function(g) range(e[retained & d$D == g]))
        for (g in 0:1) {
          group <- d$D == g
          trim_flow[[length(trim_flow) + 1]] <- data.frame(outcome = outcome, threshold = threshold, group = g,
            n_before = sum(group), n_retained = sum(group & retained), n_excluded = sum(group & !retained),
            weight_excluded_share = sum(q[group & !retained]) / sum(q[group]),
            households_before = length(unique(d$household_id[group])),
            households_retained = length(unique(d$household_id[group & retained])),
            common_min_before = max(full_ranges[1, ]), common_max_before = min(full_ranges[2, ]),
            common_min_retained = max(retained_ranges[1, ]), common_max_retained = min(retained_ranges[2, ]))
        }
        cat("Trimming", outcome, threshold, "excluded", sum(!retained), "\n")
        if (all(retained)) {
          a <- existing[existing$outcome == outcome & existing$specification == "X2", c("estimator", "mu0", "mu1", "ate", "status", "note")]
          a$note <- "Sample unchanged; M2 nuisance fits reused"
        } else {
          fit <- fit_diagnostic_models(sub, terms)
          a <- restricted_estimates(sub, fit, terms)
        }
        a$outcome <- outcome; a$threshold <- threshold; a$n <- nrow(sub)
        trim_estimates[[length(trim_estimates) + 1]] <- a
      }
    }
  }
}

# Save diagnostic tables and the identifiers of retained and excluded participants.
balance_table <- do.call(rbind, balance)
summary_table <- do.call(rbind, summaries)
score_table <- do.call(rbind, scores)
weight_table <- do.call(rbind, weights)
support_table <- do.call(rbind, support)
write.csv(balance_table, "results/tables/04_covariate-balance.csv", row.names = FALSE)
write.csv(summary_table, "results/tables/04_balance-summary.csv", row.names = FALSE)
write.csv(score_table, "results/tables/04_propensity-quantiles.csv", row.names = FALSE)
write.csv(support_table, "results/tables/04_common-support.csv", row.names = FALSE)
write.csv(do.call(rbind, tails), "results/tables/04_propensity-tails.csv", row.names = FALSE)
write.csv(weight_table, "results/tables/04_weight-stability.csv", row.names = FALSE)
write.csv(do.call(rbind, trim_flow), "results/tables/04_trimming-sample.csv", row.names = FALSE)
write.csv(do.call(rbind, trim_estimates), "results/tables/04_trimming-estimates.csv", row.names = FALSE)
saveRDS(trim_ids, "data/processed/04_trimmed-samples.rds")

dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)

# Plot the main medical-debt balance, overlap, and weight diagnostics.
plot_balance <- subset(balance_table, outcome == "medical_debt" & specification == "X2")
plot_balance$method <- factor(plot_balance$method, levels = c("unadjusted", models),
                              labels = c("Survey weighted", "Logistic IPW", "CBPS exact", "CBPS over"))
plot_balance$variable <- factor(plot_balance$variable, levels = rev(unique(plot_balance$variable)))
labels <- c("factor(numhh_list)2" = "Household size: 2", "factor(numhh_list)3" = "Household size: 3",
  age_decade = "Age (10 years)", female_list = "Female", english_list = "English materials",
  self_list = "Self signup", have_phone_list = "Phone", pobox_list = "PO box", zip_msa_list = "Metro ZIP",
  "factor(week_list)2" = "Registration week: 2", "factor(week_list)3" = "Registration week: 3",
  "factor(week_list)4" = "Registration week: 4", "factor(week_list)5" = "Registration week: 5",
  "factor(week_list)6" = "Registration week: 6", snap_ever_presurvey12m = "Prior SNAP participation",
  tanf_ever_presurvey12m = "Prior TANF participation", log1p_snap_amount = "Prior SNAP amount (log)",
  log1p_tanf_amount = "Prior TANF amount (log)", age_squared = "Age squared *", age_female = "Age × female *",
  size2_snap = "Household size 2 × SNAP *", snap_tanf = "SNAP × TANF *",
  snap_tot_hh_presurvey12m = "Prior SNAP amount *", tanf_tot_hh_presurvey12m = "Prior TANF amount *")
love <- ggplot2::ggplot(plot_balance, ggplot2::aes(x = abs(smd_treated_control), y = variable, color = method)) +
  ggplot2::scale_y_discrete(labels = labels) +
  ggplot2::geom_vline(xintercept = c(.05, .1), linetype = "dashed", color = "grey65") +
  ggplot2::geom_point(size = 1.8, position = ggplot2::position_dodge(width = .5)) +
  ggplot2::labs(x = "Absolute standardized mean difference", y = NULL, color = NULL,
                title = "Covariate balance: medical debt sample, X2",
                subtitle = "Unadjusted survey-weighted pooled SD; * indicates X2 out-of-basis feature") +
  ggplot2::theme_minimal(base_size = 10) + ggplot2::theme(legend.position = "bottom")
save_figure("04_balance-love", love, 10, 8.5)
plot_scores <- do.call(rbind, plot_data)
plot_scores$model <- factor(plot_scores$model, levels = models, labels = c("Logistic", "CBPS exact", "CBPS over"))
overlap <- ggplot2::ggplot(plot_scores, ggplot2::aes(x = score, color = group, weight = survey_weight)) +
  ggplot2::geom_density(linewidth = .7) + ggplot2::facet_wrap(~model, ncol = 1) +
  ggplot2::labs(x = "Propensity score", y = "Survey-weighted density", color = NULL,
                title = "Propensity score distributions: medical debt sample, X2") +
  ggplot2::theme_minimal(base_size = 10) + ggplot2::theme(legend.position = "bottom")
save_figure("04_propensity-overlap", overlap, 8, 7)
weight_plot <- ggplot2::ggplot(plot_scores, ggplot2::aes(x = composite_weight, color = group)) +
  ggplot2::geom_density(linewidth = .7) + ggplot2::scale_x_log10() + ggplot2::facet_wrap(~model, ncol = 1) +
  ggplot2::labs(x = "Survey × inverse propensity weight (log scale)", y = "Density on log scale", color = NULL,
                title = "Composite weights: medical debt sample, X2") +
  ggplot2::theme_minimal(base_size = 10) + ggplot2::theme(legend.position = "bottom")
save_figure("04_composite-weights", weight_plot, 8, 7)

# Compare the pre-lottery socioeconomic covariate blocks.
p <- predictions$medical_debt_X2
index <- match(p$person_id, raw$person_id)
if (anyNA(index) || anyDuplicated(p$person_id) || anyDuplicated(raw$person_id)) stop("Invalid person_id merge")
d <- cbind(p, raw[index, setdiff(names(raw), names(p)), drop = FALSE])
d$age_decade <- (config$reference_year - d$birthyear_list) / 10
d$log1p_snap_amount <- log1p(d$snap_tot_hh_presurvey12m)
d$log1p_tanf_amount <- log1p(d$tanf_tot_hh_presurvey12m)
x0 <- unlist(config$covariate_sets$X0)
x1 <- c(x0, unlist(config$covariate_sets$X1)[-1])
specs <- list(participation_only = c(x1, "snap_ever_presurvey12m", "tanf_ever_presurvey12m"),
              amount_only = c(x1, "log1p_snap_amount", "log1p_tanf_amount"))
results <- list()
for (name in names(specs)) {
  cat("Socioeconomic comparison:", name, "\n")
  terms <- paste(specs[[name]], collapse = " + ")
  fit <- fit_diagnostic_models(d, terms)
  res <- restricted_estimates(d, fit, terms)
  res$specification <- name
  res$n <- nrow(d)
  results[[name]] <- res
}
write.csv(do.call(rbind, results), "results/tables/04_socioeconomic-comparison.csv", row.names = FALSE)

# Summarize methods and assess the common trimmed sample.
preds <- predictions
base <- read.csv("results/tables/04_balance-summary.csv")
weights <- read.csv("results/tables/04_weight-stability.csv")
estimates <- read.csv("results/tables/03_observational-estimates.csv")
models <- c("logistic", "cbps_exact", "cbps_over")
model_labels <- c(logistic = "Logistic", cbps_exact = "CBPS exact", cbps_over = "CBPS over")
method_est <- c(logistic = "logistic_hajek", cbps_exact = "cbps_exact_hajek", cbps_over = "cbps_over_hajek")
comparison <- list()
for (outcome in c("medical_debt", "borrowing", "primary_care_utilization")) {
  for (spec in c("X0", "X1", "X2")) for (model in models) {
    row <- data.frame(outcome = outcome, specification = spec, model = model)
    for (comp in c("treated_control", "treated_target", "control_target")) for (feature in c("all", "X2_basis", "out_of_basis")) {
      b <- base[base$outcome == outcome & base$specification == spec & base$method == model &
                  base$comparison == comp & base$feature_type == feature, ]
      for (metric in c("max_abs_smd", "mean_abs_smd", "n_above_0_1", "n_above_0_05"))
        row[[paste(comp, feature, metric, sep = "_")]] <- b[[metric]]
    }
    for (g in 0:1) {
      w <- weights[weights$outcome == outcome & weights$specification == spec & weights$model == model &
                     weights$group == g & weights$weight_type == "composite", ]
      for (metric in c("n", "ess", "p99", "max", "cv", "top1_share")) row[[paste0("group", g, "_", metric)]] <- w[[metric]]
    }
    r <- estimates[estimates$outcome == outcome & estimates$specification == spec & estimates$estimator == method_est[[model]], ]
    row$mu0 <- r$mu0; row$mu1 <- r$mu1; row$ate_hajek <- r$ate
    comparison[[length(comparison) + 1]] <- row
  }
}
comparison <- do.call(rbind, comparison)
write.csv(comparison, "results/tables/04_method-comparison.csv", row.names = FALSE)

# The original X2 logistic PS defines one retained population for all methods.
trim_ids <- readRDS("data/processed/04_trimmed-samples.rds")
x0 <- unlist(config$covariate_sets$X0); x1 <- c(x0, unlist(config$covariate_sets$X1)[-1]); x2 <- c(x1, unlist(config$covariate_sets$X2)[-1])
terms <- paste(x2, collapse = " + ")
extras <- c("age_squared", "age_female", "size2_snap", "snap_tanf", "snap_tot_hh_presurvey12m", "tanf_tot_hh_presurvey12m")
trim_comparison <- list()
for (outcome in c("medical_debt", "borrowing", "primary_care_utilization")) {
  p <- preds[[paste0(outcome, "_X2")]]
  ix <- match(p$person_id, raw$person_id)
  if (anyNA(ix) || anyDuplicated(p$person_id) || anyDuplicated(raw$person_id)) stop("Invalid person_id merge")
  d <- cbind(p, raw[ix, setdiff(names(raw), names(p)), drop = FALSE])
  d <- d[match(trim_ids[[paste0(outcome, "_0.05")]]$retained, d$person_id), ]
  d$age_decade <- (config$reference_year - d$birthyear_list) / 10
  d$log1p_snap_amount <- log1p(d$snap_tot_hh_presurvey12m); d$log1p_tanf_amount <- log1p(d$tanf_tot_hh_presurvey12m)
  d$age_squared <- d$age_decade^2; d$age_female <- d$age_decade * d$female_list
  d$size2_snap <- as.integer(d$numhh_list == 2) * d$snap_ever_presurvey12m
  d$snap_tanf <- d$snap_ever_presurvey12m * d$tanf_ever_presurvey12m
  x <- model.matrix(as.formula(paste("~", terms)), d)[, -1, drop = FALSE]
  x <- cbind(x, as.matrix(d[extras])); q <- d$survey_weight
  fit <- fit_diagnostic_models(d, terms)
  for (model in models) {
    if (!fit$status[[model]]) {
      trim_comparison[[length(trim_comparison) + 1]] <- data.frame(outcome = outcome, model = model, status = "failed", trimmed_n = nrow(d), trimmed_max_smd = NA, trimmed_mean_smd = NA, trimmed_n_above_0_1 = NA, trimmed_n_above_0_05 = NA, trimmed_ess_control = NA, trimmed_ess_treated = NA, full_max_smd = NA, full_mean_smd = NA, full_ess_control = NA, full_ess_treated = NA)
      next
    }
    e <- switch(model, logistic = fitted(fit$logistic), cbps_exact = fit$exact$fitted.values, cbps_over = fit$over$fitted.values)
    w <- q * ifelse(d$D == 1, 1/e, 1/(1-e))
    b <- balance_diagnostics(x, d$D, q, w)

    # Use the full-sample denominator for direct before/after comparison.
    original <- read.csv("results/tables/04_covariate-balance.csv")
    original <- original[original$outcome == outcome & original$specification == "X2" & original$method == model, ]
    scale <- b$sd_base / original$sd_base[match(b$variable, original$variable)]
    vals <- abs(b$smd_treated_control * scale); vals <- vals[is.finite(vals)]
    row <- data.frame(outcome = outcome, model = model, status = "ok", trimmed_n = nrow(d),
      trimmed_max_smd = max(vals), trimmed_mean_smd = mean(vals), trimmed_n_above_0_1 = sum(vals > .1),
      trimmed_n_above_0_05 = sum(vals > .05), trimmed_ess_control = weight_statistics(w[d$D == 0])$ess,
      trimmed_ess_treated = weight_statistics(w[d$D == 1])$ess)
    original_row <- comparison[comparison$outcome == outcome & comparison$specification == "X2" & comparison$model == model, ]
    row$full_max_smd <- original_row$treated_control_all_max_abs_smd
    row$full_mean_smd <- original_row$treated_control_all_mean_abs_smd
    row$full_ess_control <- original_row$group0_ess; row$full_ess_treated <- original_row$group1_ess
    trim_comparison[[length(trim_comparison) + 1]] <- row
  }
}
write.csv(do.call(rbind, trim_comparison), "results/tables/04_trimmed-balance-ess.csv", row.names = FALSE)

plot_est <- subset(estimates, outcome == "medical_debt" & estimator %in% c("outcome_regression", "logistic_hajek", "cbps_exact_hajek", "cbps_over_hajek", "logistic_aipw", "cbps_aipw"))
plot_est$estimator <- factor(plot_est$estimator, levels = c("outcome_regression", "logistic_hajek", "cbps_exact_hajek", "cbps_over_hajek", "logistic_aipw", "cbps_aipw"),
  labels = c("Outcome regression", "Logistic Hájek", "CBPS exact Hájek", "CBPS over Hájek", "Logistic AIPW", "CBPS AIPW"))
p1 <- ggplot2::ggplot(plot_est, ggplot2::aes(x = specification, y = 100 * ate, color = estimator, group = estimator)) +
  ggplot2::geom_line(linewidth = .6) + ggplot2::geom_point(size = 2) +
  ggplot2::labs(title = "Medical debt estimates by covariate specification", subtitle = "Same people and survey weights; point estimates only", x = "Covariate specification", y = "Estimated risk difference (percentage points)", color = NULL) +
  ggplot2::theme_minimal(base_size = 10) + ggplot2::theme(legend.position = "bottom")
save_figure("04_specification-estimates", p1, 9, 6)
pd <- do.call(rbind, lapply(c("X1", "X2"), function(spec) do.call(rbind, lapply(models, function(model) {
  d <- preds[[paste0("medical_debt_", spec)]]
  data.frame(specification = spec, model = model_labels[[model]], group = factor(d$D, labels = c("Not enrolled", "Enrolled")), score = d[[paste0(model, "_ps")]], q = d$survey_weight)
}))))
p2 <- ggplot2::ggplot(pd, ggplot2::aes(score, color = group, weight = q)) + ggplot2::geom_density(linewidth = .65) +
  ggplot2::facet_grid(model ~ specification) + ggplot2::coord_cartesian(xlim = c(0, 1)) +
  ggplot2::labs(title = "Propensity score overlap: X1 and X2", subtitle = "Medical debt sample; survey-weighted densities", x = "Propensity score", y = "Density", color = NULL) +
  ggplot2::theme_minimal(base_size = 10) + ggplot2::theme(legend.position = "bottom")
save_figure("04_x1-x2-overlap", p2, 9, 8)
td <- subset(comparison, outcome == "medical_debt")
td$model <- factor(td$model, levels = models, labels = unname(model_labels))
td$minimum_ess <- pmin(td$group0_ess, td$group1_ess)
p3 <- ggplot2::ggplot(td, ggplot2::aes(x = minimum_ess, y = treated_control_all_max_abs_smd, color = model, shape = specification)) +
  ggplot2::geom_point(size = 3) + ggplot2::geom_hline(yintercept = .1, linetype = "dashed", color = "grey60") +
  ggplot2::labs(title = "Balance and effective sample size", subtitle = "Medical debt sample; ESS is the smaller of treated and control groups", x = "Minimum group composite-weight ESS", y = "Maximum absolute SMD", color = NULL, shape = NULL) +
  ggplot2::theme_minimal(base_size = 10) + ggplot2::theme(legend.position = "bottom")
save_figure("04_balance-ess-tradeoff", p3, 8, 6)
