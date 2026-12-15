# Inputs are the same Z-specific joint probabilities used in M5.
principal_summary <- function(joint, threshold = 0.01) {
  fields <- c('z', 'd', 'y', 'probability')
  if (!all(fields %in% names(joint)) || nrow(joint) != 8 ||
      any(!vapply(joint[fields], is.numeric, logical(1))) ||
      any(!is.finite(as.matrix(joint[fields]))) ||
      any(!joint$z %in% 0:1 | !joint$d %in% 0:1 | !joint$y %in% 0:1) ||
      anyDuplicated(joint[c('z', 'd', 'y')]) ||
      any(joint$probability < 0 | joint$probability > 1) ||
      any(abs(tapply(joint$probability, joint$z, sum) - 1) > 1e-10))
    stop('Invalid joint probabilities')
  cell <- function(z, d, y) joint$probability[joint$z == z & joint$d == d & joint$y == y]
  a <- cell(0, 1, 0) + cell(0, 1, 1)
  n <- cell(1, 0, 0) + cell(1, 0, 1)
  c <- 1 - a - n
  mass <- c(always = a, complier = c, never = n)

  # Recover identified mixture numerators; retain invalid finite-sample means.
  numerator <- c(always_treated = cell(0, 1, 1),
                 complier_treated = cell(1, 1, 1) - cell(0, 1, 1),
                 complier_untreated = cell(0, 0, 1) - cell(1, 0, 1),
                 never_untreated = cell(1, 0, 1))
  denominator <- mass[c('always', 'complier', 'complier', 'never')]
  value <- ifelse(abs(denominator) < 1e-12, NA_real_, numerator / denominator)
  status <- ifelse(denominator < -1e-12, 'negative_mass',
            ifelse(abs(denominator) < 1e-12, 'zero_mass',
            ifelse(value < -1e-12 | value > 1 + 1e-12, 'invalid_probability',
            ifelse(denominator < threshold, 'small_mass', 'ok'))))
  proportions <- data.frame(type = names(mass), proportion = unname(mass),
    status = ifelse(mass < -1e-12 | mass > 1 + 1e-12, 'invalid', ifelse(abs(mass) < 1e-12, 'zero_mass', ifelse(mass < threshold, 'small_mass', 'ok'))), row.names = NULL)
  means <- data.frame(quantity = names(numerator), numerator = unname(numerator), denominator = unname(denominator),
                      mean = unname(value), status = unname(status))

  # Negative inequality slack signals empirical incompatibility with the IV model.
  slack <- c(DY = numerator['complier_treated'], D1minusY = c - numerator['complier_treated'],
             Dminus1Y = numerator['complier_untreated'], DplusYminusDY = c - numerator['complier_untreated'])
  inequalities <- data.frame(quantity = c('DY', 'D(1-Y)', '(D-1)Y', 'D+Y-DY'),
    slack = unname(slack), status = ifelse(slack < -1e-12, 'violation', 'satisfied'), row.names = NULL)
  checks <- data.frame(sum_proportions = sum(mass), first_stage = c,
    first_stage_treated_sum = sum(slack[1:2]), first_stage_untreated_sum = sum(slack[3:4]),
    reconstructed_DY_z1 = numerator[1] + numerator[2], observed_DY_z1 = cell(1,1,1),
    reconstructed_notD_Y_z0 = numerator[4] + numerator[3], observed_notD_Y_z0 = cell(0,0,1),
    complier_effect = unname(value[2] - value[3]),
    wald = if (abs(c) < 1e-12) NA_real_ else (cell(1,1,1)+cell(1,0,1)-cell(0,1,1)-cell(0,0,1))/c,
    row.names = NULL)
  list(proportions = proportions, means = means, inequalities = inequalities, checks = checks)
}

# Standardize D*X and (1-D)*X before taking any ratio.
profile_feature <- function(dat, x) {
  total <- sum(dat$q); d0 <- d1 <- u0 <- u1 <- 0
  for (s in sort(unique(dat$S))) {
    group <- dat$S == s; p <- sum(dat$q[group]) / total
    for (z in 0:1) {
      k <- group & dat$Z == z
      if (!any(k)) stop('Empty lottery arm in profile stratum')
      dx <- weighted.mean(dat$D[k] * x[k], dat$q[k])
      ux <- weighted.mean((1 - dat$D[k]) * x[k], dat$q[k])
      if (z == 0) { d0 <- d0 + p * dx; u0 <- u0 + p * ux }
      else { d1 <- d1 + p * dx; u1 <- u1 + p * ux }
    }
  }
  c(d0 = d0, d1 = d1, u0 = u0, u1 = u1, target = weighted.mean(x, dat$q))
}
