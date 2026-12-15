source("scripts/observational-functions.R")

# Load the candidate data and define the nested X0, X1, and X2 specifications.
raw <- as.data.frame(readRDS("data/processed/01_candidate-first-year.rds"))
config <- yaml::read_yaml("configs/analysis.yml")
outcomes <- c(medical_debt = config$primary_outcome, borrowing = config$secondary_outcomes[[1]],
              primary_care_utilization = config$secondary_outcomes[[2]])
x0 <- unlist(config$covariate_sets$X0)
x1 <- c(x0, unlist(config$covariate_sets$X1)[-1])
x2 <- c(x1, unlist(config$covariate_sets$X2)[-1])
specifications <- list(X0 = x0, X1 = x1, X2 = x2)
raw$age_decade <- (config$reference_year - raw$birthyear_list) / 10
raw$log1p_snap_amount <- log1p(raw$snap_tot_hh_presurvey12m)
raw$log1p_tanf_amount <- log1p(raw$tanf_tot_hh_presurvey12m)
x_required <- c("numhh_list", "birthyear_list", "female_list", "english_list", "self_list", "have_phone_list",
                "pobox_list", "zip_msa_list", "week_list", "snap_ever_presurvey12m", "tanf_ever_presurvey12m",
                "snap_tot_hh_presurvey12m", "tanf_tot_hh_presurvey12m")
if (any(raw$snap_tot_hh_presurvey12m < 0 | raw$tanf_tot_hh_presurvey12m < 0, na.rm = TRUE)) stop("Negative benefit amount")
results <- diagnostics <- moments <- flows <- benchmarks <- list()
predictions <- list()
benefit_distributions <- list()


# Build one complete-case sample per outcome for every estimator and specification.
for (outcome_id in names(outcomes)) {
  outcome <- outcomes[[outcome_id]]
  eligible <- raw$sample_12m_resp == 1 & !is.na(raw[[outcome]])
  d <- raw[eligible & complete.cases(raw[x_required]), ]
  d$y <- d[[outcome]]
  d$D <- d[[config$treatment]]
  d$q <- d[[config$survey_weight]] / mean(d[[config$survey_weight]])
  if (any(!is.finite(d$q) | d$q <= 0) || anyNA(d[c("D", "household_id")])) stop("Invalid analysis inputs")
  flows[[outcome_id]] <- data.frame(outcome = outcome_id, eligible = sum(eligible),
                                    complete_x2 = nrow(d), excluded_missing_x2 = sum(eligible) - nrow(d),
                                    households = length(unique(d$household_id)),
                                    female_missing = sum(is.na(raw$female_list[eligible])))

  # Recalculate the experimental benchmark on the same complete-case sample.
  benchmark_formula <- y ~ treatment + factor(numhh_list) * factor(wave_survey12m)
  itt <- fixest::feols(benchmark_formula, data = d, weights = ~q, cluster = ~household_id, notes = FALSE)
  fs <- fixest::feols(D ~ treatment + factor(numhh_list) * factor(wave_survey12m),
                      data = d, weights = ~q, cluster = ~household_id, notes = FALSE)
  iv <- fixest::feols(y ~ factor(numhh_list) * factor(wave_survey12m) | D ~ treatment,
                      data = d, weights = ~q, cluster = ~household_id, notes = FALSE)
  benchmarks[[outcome_id]] <- data.frame(outcome = outcome_id, n = nrow(d),
    control_mean = weighted.mean(d$y[d$treatment == 0], d$q[d$treatment == 0]),
    itt = unname(coef(itt)["treatment"]), itt_se = unname(fixest::se(itt)["treatment"]),
    first_stage = unname(coef(fs)["treatment"]), first_stage_se = unname(fixest::se(fs)["treatment"]),
    iv = unname(coef(iv)["fit_D"]), iv_se = unname(fixest::se(iv)["fit_D"]))

  # Describe the pre-lottery benefit amounts used in the expanded specification.
  for (variable in c("snap_tot_hh_presurvey12m", "tanf_tot_hh_presurvey12m")) {
    v <- d[[variable]]
    benefit_distributions[[length(benefit_distributions) + 1]] <- data.frame(
      outcome = outcome_id, variable = variable, n = length(v), zero = sum(v == 0),
      p50 = unname(quantile(v, 0.50)), p90 = unname(quantile(v, 0.90)),
      p99 = unname(quantile(v, 0.99)), maximum = max(v),
      correlation_log_amount_with_individual_participation = cor(
        log1p(v), d[[if (grepl("^snap", variable)) "snap_ever_presurvey12m" else "tanf_ever_presurvey12m"]]))
  }

  # Fit outcome and propensity models once for each outcome and specification.
  for (spec_id in names(specifications)) {
    cat("Estimating", outcome_id, spec_id, "\n")
    terms <- paste(specifications[[spec_id]], collapse = " + ")
    propensity_formula <- as.formula(paste("D ~", terms))
    outcome_formula <- as.formula(paste("y ~", terms))
    x <- model.matrix(propensity_formula, d)
    rank <- qr(x)$rank
    if (rank != ncol(x)) stop("Rank-deficient covariate matrix: ", outcome_id, " ", spec_id)
    formula_ols <- as.formula(paste("y ~ D +", terms))
    ols <- fixest::feols(formula_ols, data = d, weights = ~q, cluster = ~household_id, notes = FALSE)
    d0 <- d1 <- d; d0$D <- 0; d1$D <- 1
    ols_mu0 <- weighted.mean(predict(ols, newdata = d0), d$q)
    ols_mu1 <- weighted.mean(predict(ols, newdata = d1), d$q)

    # Predict both potential outcomes, then fit the three propensity models.
    fit0 <- glm(outcome_formula, data = d[d$D == 0, ], weights = q, family = quasibinomial())
    fit1 <- glm(outcome_formula, data = d[d$D == 1, ], weights = q, family = quasibinomial())
    m0 <- predict(fit0, newdata = d, type = "response")
    m1 <- predict(fit1, newdata = d, type = "response")
    logistic <- glm(propensity_formula, data = d, weights = q, family = quasibinomial())
    fits <- list(logistic = logistic)
    messages <- character()
    fits$cbps_exact <- tryCatch(fit_exact_cbps(x, d$D, d$q, coef(logistic)),
                                error = function(e) { messages["cbps_exact"] <<- conditionMessage(e); NULL })
    fits$cbps_over <- tryCatch(CBPS::CBPS(propensity_formula, data = d, ATT = 0, method = "over",
                                          twostep = TRUE, sample.weights = d$q),
                               error = function(e) { messages["cbps_over"] <<- conditionMessage(e); NULL })
    record <- function(estimator, value = NULL, se = NA_real_, inference = "unavailable", status = "ok", note = "") {
      results[[length(results) + 1]] <<- data.frame(outcome = outcome_id, specification = spec_id,
        estimator = estimator, n = nrow(d), households = length(unique(d$household_id)),
        mu0 = if (is.null(value)) NA_real_ else value$mu0, mu1 = if (is.null(value)) NA_real_ else value$mu1,
        ate = if (is.null(value)) NA_real_ else value$estimate, se = se, inference = inference,
        status = status, note = note)
    }

    # Compare unadjusted, outcome regression, IPW, and AIPW estimates.
    v <- potential_means(d$y, d$D, d$q, "naive")
    record("naive", v, cluster_se(v$influence, d$household_id), "household_cluster")
    record("additive_ols", list(mu0 = ols_mu0, mu1 = ols_mu1, estimate = ols_mu1 - ols_mu0),
           unname(fixest::se(ols)["D"]), "household_cluster")
    v <- potential_means(d$y, d$D, d$q, "or", m0 = m0, m1 = m1)
    or_ok <- fit0$converged && fit1$converged && !fit0$boundary && !fit1$boundary
    record("outcome_regression", v, cluster_se(v$influence, d$household_id), "conditional_nuisance_only",
           if (or_ok) "ok" else "model_warning")
    p <- data.frame(person_id = d$person_id, household_id = d$household_id, outcome = outcome_id,
                    specification = spec_id, D = d$D, y = d$y, survey_weight = d$weight_12m, m0 = m0, m1 = m1)

    # Combine survey and inverse-propensity weights once; retain model failures.
    for (name in c("logistic", "cbps_exact", "cbps_over")) {
      fit <- fits[[name]]
      methods <- if (name == "logistic") c("logistic_ht", "logistic_hajek", "logistic_aipw") else
        if (name == "cbps_exact") c("cbps_exact_hajek", "cbps_aipw") else "cbps_over_hajek"
      if (is.null(fit)) {
        for (method in methods) record(method, status = "failed", note = unname(messages[name]))
        diagnostics[[length(diagnostics) + 1]] <- data.frame(outcome = outcome_id, specification = spec_id,
          model = name, converged = FALSE, min_score = NA, max_score = NA, matrix_rank = rank,
          matrix_columns = ncol(x), condition_number = kappa(x, exact = TRUE), objective = NA, message = unname(messages[name]))
        next
      }
      e <- if (name == "logistic") fitted(fit) else fit$fitted.values
      converged <- if (name == "logistic") fit$converged && !fit$boundary else isTRUE(fit$converged == 0)
      valid <- all(is.finite(e) & e > 0 & e < 1)
      diagnostics[[length(diagnostics) + 1]] <- data.frame(outcome = outcome_id, specification = spec_id,
        model = name, converged = converged, min_score = min(e), max_score = max(e), matrix_rank = rank,
        matrix_columns = ncol(x), condition_number = kappa(x, exact = TRUE),
        objective = if (name == "logistic") NA_real_ else fit$J,
        message = if (!valid) "Propensity scores outside (0,1)" else if (!converged) "Model did not converge" else if (name == "cbps_exact") "Weighted balancing equations solved by Newton iteration" else "")
      if (!valid || !converged) {
        for (method in methods) record(method, status = "failed", note = "Invalid propensity scores or non-convergence")
        next
      }
      p[[paste0(name, "_ps")]] <- e
      p[[paste0(name, "_weight")]] <- d$weight_12m * ifelse(d$D == 1, 1 / e, 1 / (1 - e))
      moment <- colSums(x * (d$q * (d$D / e - (1 - d$D) / (1 - e)))) / sum(d$q)
      moments[[length(moments) + 1]] <- data.frame(outcome = outcome_id, specification = spec_id,
                                                  model = name, variable = colnames(x), balance_moment = moment)
      for (method in methods) {
        kind <- if (method == "logistic_ht") "ht" else if (grepl("aipw", method)) "aipw" else "hajek"
        v <- potential_means(d$y, d$D, d$q, kind, e = e, m0 = m0, m1 = m1)
        record(method, v, cluster_se(v$influence, d$household_id), "conditional_nuisance_only",
               if (kind == "aipw" && !or_ok) "model_warning" else "ok")
      }
    }
    predictions[[paste(outcome_id, spec_id, sep = "_")]] <- p
  }
}

# Save sample flow, estimates, model diagnostics, and person-level predictions.
write.csv(do.call(rbind, benefit_distributions), "results/tables/03_benefit-distributions.csv", row.names = FALSE)
write.csv(do.call(rbind, flows), "results/tables/03_sample-flow.csv", row.names = FALSE)
write.csv(do.call(rbind, benchmarks), "results/tables/03_common-sample-benchmark.csv", row.names = FALSE)
write.csv(do.call(rbind, results), "results/tables/03_observational-estimates.csv", row.names = FALSE)
write.csv(do.call(rbind, diagnostics), "results/tables/03_model-diagnostics.csv", row.names = FALSE)
write.csv(do.call(rbind, moments), "results/tables/03_balance-moments.csv", row.names = FALSE)
saveRDS(predictions, "data/processed/03_observational-diagnostics.rds")
