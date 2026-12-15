source("scripts/plotting-functions.R")
source("scripts/sensitivity-functions.R")

# Calculate point-estimate E-values from the X2 potential outcome means.
results <- read.csv("results/tables/03_observational-estimates.csv")
predictions <- readRDS("data/processed/03_observational-diagnostics.rds")
ev <- subset(results, specification == "X2" & estimator %in% c("logistic_aipw", "cbps_aipw"))
evalues <- do.call(rbind, lapply(seq_len(nrow(ev)), function(i) {
  v <- e_value(ev$mu0[i], ev$mu1[i])
  data.frame(outcome = ev$outcome[i], estimator = ev$estimator[i], n = ev$n[i], mu0 = ev$mu0[i], mu1 = ev$mu1[i],
             rr = v["rr"], point_e_value = v["e_value"], status = if (is.na(v["rr"])) "invalid_risk" else "ok", row.names = NULL)
}))
write.csv(evalues, "results/tables/05_e-values.csv", row.names = FALSE)

# Use the saved nuisance predictions to evaluate a fixed epsilon grid.
p <- predictions$medical_debt_X2
q <- p$survey_weight; m0 <- p$m0; m1 <- p$m1
levels <- exp(seq(log(.5), log(2), length.out = 41))
scenarios <- data.frame(epsilon0 = c(1, .8, 1.25, 1.25, .8), epsilon1 = c(1, 1.25, .8, 1.25, .8))

# Find feasible plug-in null-effect curves and their nearest points to (1, 1).
all_grid <- selected <- curves <- nearest <- list()
for (model in c("logistic", "cbps_exact")) {
  e <- p[[paste0(model, "_ps")]]
  grid <- sensitivity_grid(m0, m1, e, q, levels); grid$model <- model
  all_grid[[model]] <- grid
  chosen <- do.call(rbind, lapply(seq_len(nrow(scenarios)), function(i)
    sensitivity_estimate(m0, m1, e, q, scenarios$epsilon0[i], scenarios$epsilon1[i])))
  chosen$model <- model; selected[[model]] <- chosen
  A <- weighted.mean(m1 * e, q); B <- weighted.mean(m1 * (1 - e), q)
  C <- weighted.mean(m0 * (1 - e), q); D <- weighted.mean(m0 * e, q)
  eps1 <- exp(seq(log(.5), log(2), length.out = 4001))
  eps0 <- (A + B / eps1 - C) / D
  feasible <- eps1 >= max(m1) & eps0 <= 1 / max(m0) & eps0 >= .5 & eps0 <= 2
  curve <- data.frame(model = model, epsilon1 = eps1, epsilon0 = eps0, feasible = feasible)
  curves[[model]] <- curve
  curve <- curve[curve$feasible, ]
  if (nrow(curve)) {
    distance <- pmax(abs(log(curve$epsilon0)), abs(log(curve$epsilon1)))
    j <- which.min(distance)
    nearest[[model]] <- data.frame(model = model, epsilon0 = curve$epsilon0[j], epsilon1 = curve$epsilon1[j],
                                    log_max_distance = distance[j], search = "4001-point log epsilon1 grid")
  } else nearest[[model]] <- data.frame(model = model, epsilon0 = NA, epsilon1 = NA, log_max_distance = NA, search = "no feasible null in examined range")
}
grid <- do.call(rbind, all_grid); selected <- do.call(rbind, selected); curve <- do.call(rbind, curves)
write.csv(grid, "results/tables/05_sensitivity-grid.csv", row.names = FALSE)
write.csv(selected, "results/tables/05_sensitivity-scenarios.csv", row.names = FALSE)
write.csv(curve, "results/tables/05_null-effect-curve.csv", row.names = FALSE)
write.csv(do.call(rbind, nearest), "results/tables/05_tipping-point.csv", row.names = FALSE)

# Reuse the same observed outcomes and nuisance predictions for DR sensitivity.
dr_grids <- dr_selected <- dr_curves <- dr_nearest <- null_checks <- list()
for (model in c("logistic", "cbps_exact")) {
  e <- p[[paste0(model, "_ps")]]
  dg <- dr_sensitivity_grid(p$y, p$D, m0, m1, e, q, levels); dg$model <- model
  dr_grids[[model]] <- dg
  ds <- do.call(rbind, lapply(seq_len(nrow(scenarios)), function(i)
    dr_sensitivity_estimate(p$y, p$D, m0, m1, e, q, scenarios$epsilon0[i], scenarios$epsilon1[i])))
  ds$model <- model; dr_selected[[model]] <- ds
  aipw_name <- if (model == "logistic") "logistic_aipw" else "cbps_aipw"
  expected <- results[results$outcome == "medical_debt" & results$specification == "X2" & results$estimator == aipw_name, ]
  null <- ds[ds$epsilon0 == 1 & ds$epsilon1 == 1, ]
  null_checks[[model]] <- data.frame(model = model, mu0_difference = null$mu0 - expected$mu0,
    mu1_difference = null$mu1 - expected$mu1, ate_difference = null$ate - expected$ate)
  if (max(abs(unlist(null_checks[[model]][-1]))) > 1e-10) stop("DR sensitivity does not match M2 AIPW")
  co <- dr_sensitivity_coefficients(p$y, p$D, m0, m1, e, q)
  eps1 <- exp(seq(log(.5), log(2), length.out = 4001))
  eps0 <- (co["a"] + co["b"] / eps1 - co["c"]) / co["d"]
  param_ok <- eps1 >= max(m1) & eps0 <= 1 / max(m0) & eps0 >= .5 & eps0 <= 2
  mu <- co["a"] + co["b"] / eps1
  means_ok <- mu >= 0 & mu <= 1
  dc <- data.frame(model = model, epsilon1 = eps1, epsilon0 = eps0, feasible = param_ok,
                   means_in_range = means_ok)
  dr_curves[[model]] <- dc
  eligible <- dc[dc$feasible & dc$means_in_range, ]
  if (nrow(eligible)) {
    distance <- pmax(abs(log(eligible$epsilon0)), abs(log(eligible$epsilon1)))
    j <- which.min(distance)
    dr_nearest[[model]] <- data.frame(model = model, epsilon0 = eligible$epsilon0[j], epsilon1 = eligible$epsilon1[j],
      log_max_distance = distance[j], search = "4001-point log epsilon1 grid")
  } else dr_nearest[[model]] <- data.frame(model = model, epsilon0 = NA, epsilon1 = NA,
      log_max_distance = NA, search = "no feasible null in examined range")
}
dr_grid <- do.call(rbind, dr_grids); dr_scenarios <- do.call(rbind, dr_selected)
dr_curve <- do.call(rbind, dr_curves); dr_tips <- do.call(rbind, dr_nearest)
write.csv(dr_grid, "results/tables/05_dr-sensitivity-grid.csv", row.names = FALSE)
write.csv(dr_scenarios, "results/tables/05_dr-sensitivity-scenarios.csv", row.names = FALSE)
write.csv(dr_curve, "results/tables/05_dr-null-effect-curve.csv", row.names = FALSE)
write.csv(dr_tips, "results/tables/05_dr-tipping-point.csv", row.names = FALSE)
write.csv(do.call(rbind, null_checks), "results/tables/05_dr-aipw-check.csv", row.names = FALSE)

# Put plug-in and doubly robust scenarios and tipping points in comparable tables.
plugin_comparison <- selected
plugin_comparison$means_in_range <- ifelse(plugin_comparison$feasible, TRUE, NA)
plugin_comparison$estimator <- "plug_in"
dr_comparison <- dr_scenarios
dr_comparison$estimator <- "doubly_robust"
scenario_columns <- c("estimator", "model", "epsilon0", "epsilon1", "feasible", "invalid_n",
                      "invalid_weight_share", "mu0", "mu1", "ate", "means_in_range")
write.csv(rbind(plugin_comparison[scenario_columns], dr_comparison[scenario_columns]),
          "results/tables/05_sensitivity-estimator-comparison.csv", row.names = FALSE)
plugin_tip_comparison <- do.call(rbind, nearest); plugin_tip_comparison$estimator <- "plug_in"
dr_tip_comparison <- dr_tips; dr_tip_comparison$estimator <- "doubly_robust"
write.csv(rbind(plugin_tip_comparison, dr_tip_comparison),
          "results/tables/05_sensitivity-tipping-comparison.csv", row.names = FALSE)



# Block omissions describe observed-covariate sensitivity; they are not epsilon or E-values.
base <- subset(results, outcome == "medical_debt" & specification %in% c("X1", "X2"))
alt <- read.csv("results/tables/04_socioeconomic-comparison.csv")
cal <- rbind(data.frame(specification = base$specification, estimator = base$estimator, mu0 = base$mu0, mu1 = base$mu1, ate = base$ate, status = base$status),
             data.frame(specification = alt$specification, estimator = alt$estimator, mu0 = alt$mu0, mu1 = alt$mu1, ate = alt$ate, status = alt$status))
cal <- cal[cal$estimator %in% c("outcome_regression", "logistic_aipw", "cbps_aipw", "logistic_hajek", "cbps_exact_hajek"), ]
baseline <- setNames(cal$ate[cal$specification == "X2"], cal$estimator[cal$specification == "X2"])
cal$delta_from_x2 <- cal$ate - unname(baseline[cal$estimator])
write.csv(cal, "results/tables/05_observed-block-comparison.csv", row.names = FALSE)

# The plotted masks use the exact empirical-support boundaries; the table remains unchanged.
g <- subset(grid, model == "logistic")
cn <- subset(curve, model == "logistic" & feasible)
tip <- do.call(rbind, nearest); tip <- subset(tip, model == "logistic")
e_plot <- p$logistic_ps
A <- weighted.mean(m1 * e_plot, q); B <- weighted.mean(m1 * (1 - e_plot), q)
C <- weighted.mean(m0 * (1 - e_plot), q); D <- weighted.mean(m0 * e_plot, q)
g$plot_ate <- A + B / g$epsilon1 - C - D * g$epsilon0
lower_eps1 <- max(m1); upper_eps0 <- 1 / max(m0)
ratio_breaks <- c(.5, .75, 1, 1.25, 1.5, 2)
feasibility_caption <- "Grey = infeasible: adjusted counterfactual probabilities fall outside [0, 1] for at least one individual."
p1 <- ggplot2::ggplot(g, ggplot2::aes(x = epsilon1, y = epsilon0, fill = 100 * plot_ate)) +
  ggplot2::geom_raster() +
  ggplot2::annotate("rect", xmin = .5, xmax = lower_eps1, ymin = .5, ymax = 2, fill = "grey80") +
  ggplot2::annotate("rect", xmin = .5, xmax = 2, ymin = upper_eps0, ymax = 2, fill = "grey80") +
  ggplot2::scale_x_log10(breaks = ratio_breaks) + ggplot2::scale_y_log10(breaks = ratio_breaks) +
  ggplot2::coord_cartesian(xlim = c(.5, 2), ylim = c(.5, 2), expand = FALSE) +
  ggplot2::scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", midpoint = 0,
    limits = range(100 * g$ate, na.rm = TRUE), oob = scales::squish) +
  ggplot2::geom_line(data = cn, ggplot2::aes(x = epsilon1, y = epsilon0), inherit.aes = FALSE, linewidth = .8) +
  ggplot2::geom_point(data = tip, ggplot2::aes(x = epsilon1, y = epsilon0), inherit.aes = FALSE, shape = 21, fill = "yellow", size = 3, stroke = .7) +
  ggplot2::annotate("point", x = 1, y = 1, shape = 4, size = 3, stroke = 1) +
  ggplot2::labs(title = "Sensitivity to unmeasured confounding", subtitle = "Plug-in, logistic propensity; cross: (1, 1); circle: nearest null", caption = feasibility_caption,
                x = expression(epsilon[1]), y = expression(epsilon[0]), fill = "Risk difference\n(pp)") + ggplot2::theme_minimal(base_size = 10)
save_figure("05_sensitivity-contour", p1, 9, 6)

plot_plugin <- subset(curve, feasible); plot_plugin$estimator <- "Plug-in"
plot_dr <- subset(dr_curve, feasible & means_in_range); plot_dr$estimator <- "Doubly robust"
plot_curves <- rbind(plot_plugin[c("model", "epsilon1", "epsilon0", "estimator")], plot_dr[c("model", "epsilon1", "epsilon0", "estimator")])
plot_curves$model <- factor(plot_curves$model, levels = c("logistic", "cbps_exact"), labels = c("Logistic", "CBPS exact"))
plugin_tips <- do.call(rbind, nearest); plugin_tips$estimator <- "Plug-in"
dr_tips$estimator <- "Doubly robust"
plot_tips <- rbind(plugin_tips, dr_tips)
plot_tips$model <- factor(plot_tips$model, levels = c("logistic", "cbps_exact"), labels = c("Logistic", "CBPS exact"))
plot_curves$estimator <- factor(plot_curves$estimator, levels = c("Plug-in", "Doubly robust"))
plot_tips$estimator <- factor(plot_tips$estimator, levels = c("Plug-in", "Doubly robust"))

# Lines and symbols identify estimators; colour identifies the propensity model.
p2 <- ggplot2::ggplot() +
  ggplot2::annotate("rect", xmin = .5, xmax = 2, ymin = .5, ymax = 2, fill = "grey88") +
  ggplot2::annotate("rect", xmin = max(.5, lower_eps1), xmax = 2, ymin = .5, ymax = min(2, upper_eps0), fill = "white") +
  ggplot2::geom_line(data = plot_curves, ggplot2::aes(epsilon1, epsilon0, color = model, linetype = estimator), linewidth = .8) +
  ggplot2::geom_point(data = plot_tips, ggplot2::aes(epsilon1, epsilon0, color = model, shape = estimator), size = 2.7, stroke = .9) +
  ggplot2::annotate("point", x = 1, y = 1, shape = 4, size = 3, stroke = 1) +
  ggplot2::scale_color_manual(values = c("Logistic" = "#0072B2", "CBPS exact" = "#D55E00")) +
  ggplot2::scale_linetype_manual(values = c("Plug-in" = "solid", "Doubly robust" = "dashed")) +
  ggplot2::scale_shape_manual(values = c("Plug-in" = 16, "Doubly robust" = 17)) +
  ggplot2::scale_x_log10(breaks = ratio_breaks, limits = c(.5, 2)) + ggplot2::scale_y_log10(breaks = ratio_breaks, limits = c(.5, 2)) +
  ggplot2::labs(title = "Feasible null-effect sensitivity curves", subtitle = "Cross: no confounding (1, 1); symbols: nearest tipping points", caption = feasibility_caption,
                x = expression(epsilon[1]), y = expression(epsilon[0]), color = "Propensity", linetype = "Estimator", shape = "Estimator") +
  ggplot2::theme_minimal(base_size = 10) + ggplot2::theme(legend.position = "bottom")
save_figure("05_tipping-curve", p2, 9, 6)

# Zoom panels separate propensity models and label the actual closest points.
tip_labels <- plot_tips
tip_labels$label <- sprintf("%s: (%.4f, %.4f)", tip_labels$estimator, tip_labels$epsilon1, tip_labels$epsilon0)
tip_labels$label_y <- ifelse(tip_labels$estimator == "Plug-in", .59, .54)
p2_zoom <- ggplot2::ggplot() +
  ggplot2::annotate("rect", xmin = .5, xmax = 2, ymin = .5, ymax = 2, fill = "grey88") +
  ggplot2::annotate("rect", xmin = max(.5, lower_eps1), xmax = 2, ymin = .5, ymax = min(2, upper_eps0), fill = "white") +
  ggplot2::geom_line(data = plot_curves, ggplot2::aes(epsilon1, epsilon0, color = estimator, linetype = estimator), linewidth = .8) +
  ggplot2::geom_point(data = plot_tips, ggplot2::aes(epsilon1, epsilon0, color = estimator, shape = estimator), size = 2.7, stroke = .9) +
  ggplot2::geom_text(data = tip_labels, ggplot2::aes(x = .745, y = label_y, label = label, color = estimator), hjust = 0, size = 3) +
  ggplot2::annotate("point", x = 1, y = 1, shape = 4, size = 3, stroke = 1) +
  ggplot2::facet_wrap(~model, nrow = 1) +
  ggplot2::scale_color_manual(values = c("Plug-in" = "#0072B2", "Doubly robust" = "#D55E00")) +
  ggplot2::scale_linetype_manual(values = c("Plug-in" = "solid", "Doubly robust" = "dashed")) +
  ggplot2::scale_shape_manual(values = c("Plug-in" = 16, "Doubly robust" = 17)) +
  ggplot2::scale_x_log10(breaks = c(.7, .75, .85, 1), limits = c(.5, 2)) +
  ggplot2::scale_y_log10(breaks = c(.5, .75, 1, 1.25), limits = c(.5, 2)) +
  ggplot2::coord_cartesian(xlim = c(.70, 1.05), ylim = c(.5, 1.3)) +
  ggplot2::labs(title = "Null-effect curves: zoomed view", subtitle = "Cross: no confounding (1, 1); tipping-point labels: (epsilon1, epsilon0)",
                caption = feasibility_caption, x = expression(epsilon[1]), y = expression(epsilon[0]),
                color = "Estimator", linetype = "Estimator", shape = "Estimator") +
  ggplot2::theme_minimal(base_size = 10) + ggplot2::theme(legend.position = "bottom")
save_figure("05_tipping-curve-zoom", p2_zoom, 10, 6)

# A diagonal slice shows both estimators without treating parameter-infeasible values as estimates.
diag_plugin <- subset(grid, abs(epsilon0 - epsilon1) < 1e-12); diag_plugin$estimator <- "Plug-in"
diag_dr <- subset(dr_grid, abs(epsilon0 - epsilon1) < 1e-12); diag_dr$estimator <- "Doubly robust"
diag_plugin$means_in_range <- ifelse(diag_plugin$feasible, TRUE, NA)
diagonal <- rbind(diag_plugin, diag_dr)
diagonal$model <- factor(diagonal$model, levels = c("logistic", "cbps_exact"), labels = c("Logistic", "CBPS exact"))
diagonal$plot_ate <- ifelse(diagonal$feasible & diagonal$means_in_range, 100 * diagonal$ate, NA_real_)
p3 <- ggplot2::ggplot(diagonal, ggplot2::aes(epsilon1, plot_ate, color = estimator, linetype = estimator)) +
  ggplot2::annotate("rect", xmin = .5, xmax = lower_eps1, ymin = -Inf, ymax = Inf, fill = "grey88") +
  ggplot2::annotate("rect", xmin = upper_eps0, xmax = 2, ymin = -Inf, ymax = Inf, fill = "grey88") +
  ggplot2::geom_hline(yintercept = 0, color = "grey50") + ggplot2::geom_line(linewidth = .8, na.rm = TRUE) +
  ggplot2::geom_vline(xintercept = 1, linetype = "dashed", color = "grey50") +
  ggplot2::facet_wrap(~model, nrow = 1) +
  ggplot2::scale_linetype_manual(values = c("Plug-in" = "solid", "Doubly robust" = "dashed")) +
  ggplot2::scale_x_log10(breaks = ratio_breaks, limits = c(.5, 2)) +
  ggplot2::labs(title = "Plug-in and doubly robust sensitivity", subtitle = "Diagonal slice: point estimates; out-of-range DR means omitted", caption = feasibility_caption,
                x = expression(epsilon[0] == epsilon[1]), y = "Risk difference (percentage points)", color = "Estimator", linetype = "Estimator") +
  ggplot2::theme_minimal(base_size = 10) + ggplot2::theme(legend.position = "bottom")
save_figure("05_sensitivity-method-comparison", p3, 10, 6)
