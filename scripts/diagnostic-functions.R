# All balance comparisons use the original survey-weighted pooled SD.
balance_diagnostics <- function(x, d, q, weights) {
  target <- colSums(x * q) / sum(q)
  means <- vars <- matrix(NA_real_, nrow = 2, ncol = ncol(x))
  adjusted <- means
  for (g in 0:1) {
    sel <- d == g
    means[g + 1, ] <- colSums(x[sel, , drop = FALSE] * q[sel]) / sum(q[sel])
    centered <- sweep(x[sel, , drop = FALSE], 2, means[g + 1, ])
    vars[g + 1, ] <- colSums(centered^2 * q[sel]) / sum(q[sel])
    adjusted[g + 1, ] <- colSums(x[sel, , drop = FALSE] * weights[sel]) / sum(weights[sel])
  }
  sd_base <- sqrt((vars[1, ] + vars[2, ]) / 2)
  sd_base[sd_base == 0] <- NA_real_
  data.frame(variable = colnames(x), sd_base = sd_base,
             smd_treated_control = (adjusted[2, ] - adjusted[1, ]) / sd_base,
             smd_treated_target = (adjusted[2, ] - target) / sd_base,
             smd_control_target = (adjusted[1, ] - target) / sd_base)
}

# Summarize weight concentration and effective sample size within each group.
weight_statistics <- function(w) {
  n <- length(w)
  data.frame(n = n, min = min(w), p50 = unname(quantile(w, .5)), p90 = unname(quantile(w, .9)),
             p95 = unname(quantile(w, .95)), p99 = unname(quantile(w, .99)), max = max(w),
             cv = sd(w) / mean(w), top1_share = sum(sort(w, decreasing = TRUE)[seq_len(ceiling(n * .01))]) / sum(w),
             ess = sum(w)^2 / sum(w^2))
}

# Use survey weights to describe propensity-score distributions.
weighted_quantile <- function(x, w, probs) {
  order <- order(x); x <- x[order]; w <- w[order]
  x[pmin(findInterval(probs * sum(w), cumsum(w), left.open = TRUE) + 1L, length(x))]
}

# Refit every nuisance model on the same sample; report component failures.
fit_diagnostic_models <- function(d, terms) {
  f <- as.formula(paste("D ~", terms))
  fy <- as.formula(paste("y ~", terms))
  d$q <- d$survey_weight / mean(d$survey_weight)
  capture <- function(expr) tryCatch({
    value <- force(expr)
    list(value = value, message = "")
  }, error = function(e) list(value = NULL, message = conditionMessage(e)))
  l <- capture(glm(f, data = d, weights = q, family = quasibinomial()))
  m0 <- capture(glm(fy, data = d[d$D == 0, ], weights = q, family = quasibinomial()))
  m1 <- capture(glm(fy, data = d[d$D == 1, ], weights = q, family = quasibinomial()))
  valid_glm <- function(z) !is.null(z$value) && isTRUE(z$value$converged) && !isTRUE(z$value$boundary)
  exact <- if (valid_glm(l)) capture(fit_exact_cbps(model.matrix(f, d), d$D, d$q, coef(l$value))) else
    list(value = NULL, message = "Logistic initialization failed")
  over <- capture(CBPS::CBPS(f, data = d, ATT = 0, method = "over", twostep = TRUE, sample.weights = d$q))
  valid_exact <- !is.null(exact$value) && isTRUE(exact$value$converged == 0)
  valid_over <- !is.null(over$value) && isTRUE(over$value$converged == 0)
  list(logistic = l$value, outcome0 = m0$value, outcome1 = m1$value, exact = exact$value, over = over$value,
       status = c(logistic = valid_glm(l), outcome0 = valid_glm(m0), outcome1 = valid_glm(m1),
                  cbps_exact = valid_exact, cbps_over = valid_over),
       message = c(logistic = l$message, outcome0 = m0$message, outcome1 = m1$message,
                   cbps_exact = exact$message, cbps_over = over$message))
}

# Restricted-sample estimators: no uncertainty is inferred from fixed selection.
restricted_estimates <- function(d, fit, terms, return_predictions = FALSE) {
  q <- d$survey_weight; D <- d$D; y <- d$y
  output <- list()
  add <- function(name, value = NULL, note = "") {
    output[[length(output) + 1]] <<- data.frame(estimator = name,
      mu0 = if (is.null(value)) NA_real_ else value$mu0,
      mu1 = if (is.null(value)) NA_real_ else value$mu1,
      ate = if (is.null(value)) NA_real_ else value$estimate,
      status = if (is.null(value)) "failed" else "ok", note = note)
  }
  add("naive", potential_means(y, D, q, "naive"))
  ols <- tryCatch(fixest::feols(as.formula(paste("y ~ D +", terms)), data = d,
                                weights = ~survey_weight, notes = FALSE), error = function(e) NULL)
  if (is.null(ols)) add("additive_ols", note = "OLS fit failed") else {
    d0 <- d1 <- d; d0$D <- 0; d1$D <- 1
    mu0 <- weighted.mean(predict(ols, newdata = d0), q); mu1 <- weighted.mean(predict(ols, newdata = d1), q)
    add("additive_ols", list(mu0 = mu0, mu1 = mu1, estimate = mu1 - mu0))
  }
  ok_outcome <- fit$status["outcome0"] && fit$status["outcome1"]
  m0 <- m1 <- NULL
  if (ok_outcome) {
    predictions <- tryCatch(list(m0 = predict(fit$outcome0, newdata = d, type = "response"),
                                 m1 = predict(fit$outcome1, newdata = d, type = "response")), error = function(e) NULL)
    ok_outcome <- !is.null(predictions) && all(is.finite(predictions$m0)) && all(is.finite(predictions$m1))
    if (ok_outcome) { m0 <- predictions$m0; m1 <- predictions$m1 }
  }
  if (ok_outcome) add("outcome_regression", potential_means(y, D, q, "or", m0 = m0, m1 = m1))
  else add("outcome_regression", note = "Outcome model or prediction failed")
  scores <- list()
  for (name in c("logistic", "cbps_exact", "cbps_over")) {
    methods <- switch(name, logistic = c("logistic_ht", "logistic_hajek", "logistic_aipw"),
                      cbps_exact = c("cbps_exact_hajek", "cbps_aipw"), cbps_over = "cbps_over_hajek")
    model <- switch(name, logistic = fit$logistic, cbps_exact = fit$exact, cbps_over = fit$over)
    e <- if (is.null(model)) NULL else if (name == "logistic") fitted(model) else model$fitted.values
    valid <- fit$status[name] && !is.null(e) && length(e) == nrow(d) && all(is.finite(e) & e > 0 & e < 1)
    if (valid) scores[[name]] <- e
    for (method in methods) {
      kind <- if (method == "logistic_ht") "ht" else if (grepl("aipw", method)) "aipw" else "hajek"
      if (!valid || (kind == "aipw" && !ok_outcome)) add(method, note = "Nuisance model failed") else
        add(method, potential_means(y, D, q, kind, e = e, m0 = m0, m1 = m1))
    }
  }
  out <- do.call(rbind, output)
  if (return_predictions) attr(out, "nuisance_predictions") <- list(m0 = m0, m1 = m1, scores = scores)
  out
}

# Assign a new cluster ID each time a household is sampled.
household_draw <- function(data) {
  members <- split(seq_len(nrow(data)), data$household_id)
  draws <- sample.int(length(members), length(members), replace = TRUE)
  indices <- unlist(members[draws], use.names = FALSE)
  out <- data[indices, , drop = FALSE]
  out$bootstrap_household_id <- rep(seq_along(draws), lengths(members[draws]))
  out
}
