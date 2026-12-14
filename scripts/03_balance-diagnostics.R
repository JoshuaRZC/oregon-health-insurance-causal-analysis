source("scripts/observational-functions.R")
source("scripts/diagnostic-functions.R")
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
balance_table <- do.call(rbind, balance)
summary_table <- do.call(rbind, summaries)
score_table <- do.call(rbind, scores)
weight_table <- do.call(rbind, weights)
support_table <- do.call(rbind, support)
write.csv(balance_table, "results/tables/03_covariate-balance.csv", row.names = FALSE)
write.csv(summary_table, "results/tables/03_balance-summary.csv", row.names = FALSE)
write.csv(score_table, "results/tables/03_propensity-quantiles.csv", row.names = FALSE)
write.csv(support_table, "results/tables/03_common-support.csv", row.names = FALSE)
write.csv(do.call(rbind, tails), "results/tables/03_propensity-tails.csv", row.names = FALSE)
write.csv(weight_table, "results/tables/03_weight-stability.csv", row.names = FALSE)
write.csv(do.call(rbind, trim_flow), "results/tables/03_trimming-sample.csv", row.names = FALSE)
write.csv(do.call(rbind, trim_estimates), "results/tables/03_trimming-estimates.csv", row.names = FALSE)
saveRDS(trim_ids, "data/processed/03_trimmed-samples.rds")

dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)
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
ggplot2::ggsave("results/figures/03_balance-love.pdf", love, width = 10, height = 8.5)
plot_scores <- do.call(rbind, plot_data)
plot_scores$model <- factor(plot_scores$model, levels = models, labels = c("Logistic", "CBPS exact", "CBPS over"))
overlap <- ggplot2::ggplot(plot_scores, ggplot2::aes(x = score, color = group, weight = survey_weight)) +
  ggplot2::geom_density(linewidth = .7) + ggplot2::facet_wrap(~model, ncol = 1) +
  ggplot2::labs(x = "Propensity score", y = "Survey-weighted density", color = NULL,
                title = "Propensity score distributions: medical debt sample, X2") +
  ggplot2::theme_minimal(base_size = 10) + ggplot2::theme(legend.position = "bottom")
ggplot2::ggsave("results/figures/03_propensity-overlap.pdf", overlap, width = 8, height = 7)
weight_plot <- ggplot2::ggplot(plot_scores, ggplot2::aes(x = composite_weight, color = group)) +
  ggplot2::geom_density(linewidth = .7) + ggplot2::scale_x_log10() + ggplot2::facet_wrap(~model, ncol = 1) +
  ggplot2::labs(x = "Survey × inverse propensity weight (log scale)", y = "Density on log scale", color = NULL,
                title = "Composite weights: medical debt sample, X2") +
  ggplot2::theme_minimal(base_size = 10) + ggplot2::theme(legend.position = "bottom")
ggplot2::ggsave("results/figures/03_composite-weights.pdf", weight_plot, width = 8, height = 7)
