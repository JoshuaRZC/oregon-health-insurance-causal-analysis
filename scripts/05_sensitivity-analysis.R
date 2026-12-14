source("scripts/observational-functions.R")
source("scripts/diagnostic-functions.R")
source("scripts/sensitivity-functions.R")
results <- read.csv("results/tables/03_observational-estimates.csv")
predictions <- readRDS("data/processed/03_observational-diagnostics.rds")
ev <- subset(results, specification == "X2" & estimator %in% c("logistic_aipw", "cbps_aipw"))
evalues <- do.call(rbind, lapply(seq_len(nrow(ev)), function(i) {
  v <- e_value(ev$mu0[i], ev$mu1[i])
  data.frame(outcome = ev$outcome[i], estimator = ev$estimator[i], n = ev$n[i], mu0 = ev$mu0[i], mu1 = ev$mu1[i],
             rr = v["rr"], point_e_value = v["e_value"], status = if (is.na(v["rr"])) "invalid_risk" else "ok", row.names = NULL)
}))
write.csv(evalues, "results/tables/05_e-values.csv", row.names = FALSE)

p <- predictions$medical_debt_X2
q <- p$survey_weight; m0 <- p$m0; m1 <- p$m1
levels <- exp(seq(log(.5), log(2), length.out = 41))
scenarios <- data.frame(epsilon0 = c(1, .8, 1.25, 1.25, .8), epsilon1 = c(1, 1.25, .8, 1.25, .8))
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

# Block omissions describe observed-covariate sensitivity; they are not epsilon or E-values.
base <- subset(results, outcome == "medical_debt" & specification %in% c("X1", "X2"))
alt <- read.csv("results/tables/04_socioeconomic-comparison.csv")
cal <- rbind(data.frame(specification = base$specification, estimator = base$estimator, mu0 = base$mu0, mu1 = base$mu1, ate = base$ate, status = base$status),
             data.frame(specification = alt$specification, estimator = alt$estimator, mu0 = alt$mu0, mu1 = alt$mu1, ate = alt$ate, status = alt$status))
cal <- cal[cal$estimator %in% c("outcome_regression", "logistic_aipw", "cbps_aipw", "logistic_hajek", "cbps_exact_hajek"), ]
baseline <- setNames(cal$ate[cal$specification == "X2"], cal$estimator[cal$specification == "X2"])
cal$delta_from_x2 <- cal$ate - unname(baseline[cal$estimator])
write.csv(cal, "results/tables/05_observed-block-comparison.csv", row.names = FALSE)

save_figure <- function(name, plot, width, height) {
  ggplot2::ggsave(paste0("results/figures/", name, ".pdf"), plot, width = width, height = height, bg = "white")
  ggplot2::ggsave(paste0("results/figures/", name, ".png"), plot, device = ragg::agg_png, width = width, height = height, dpi = 300, bg = "white")
}
g <- subset(grid, model == "logistic")
cn <- subset(curve, model == "logistic" & feasible)
p1 <- ggplot2::ggplot(g, ggplot2::aes(x = log(epsilon1), y = log(epsilon0), fill = 100 * ate)) +
  ggplot2::geom_raster() + ggplot2::scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", midpoint = 0, na.value = "grey85") +
  ggplot2::geom_line(data = cn, ggplot2::aes(x = log(epsilon1), y = log(epsilon0)), inherit.aes = FALSE, linewidth = .8) +
  ggplot2::annotate("point", x = 0, y = 0, shape = 4, size = 3, stroke = 1) +
  ggplot2::labs(title = "Sensitivity to unmeasured confounding", subtitle = "Medical debt; X2 outcome models and logistic propensity; grey = infeasible", x = "log(epsilon 1)", y = "log(epsilon 0)", fill = "Risk difference\n(pp)") +
  ggplot2::theme_minimal(base_size = 10)
save_figure("05_sensitivity-contour", p1, 8, 6)
p2 <- ggplot2::ggplot(subset(curve, feasible), ggplot2::aes(epsilon1, epsilon0, color = model)) +
  ggplot2::geom_line(linewidth = .8) + ggplot2::geom_vline(xintercept = 1, linetype = "dashed", color = "grey65") + ggplot2::geom_hline(yintercept = 1, linetype = "dashed", color = "grey65") +
  ggplot2::labs(title = "Feasible null-effect sensitivity combinations", subtitle = "Constant ratios; medical debt, X2; examined range 0.5-2", x = "epsilon 1", y = "epsilon 0", color = "Propensity") + ggplot2::theme_minimal(base_size = 10)
save_figure("05_tipping-curve", p2, 8, 6)
