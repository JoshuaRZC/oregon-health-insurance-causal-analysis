source('scripts/principal-strata-functions.R')

# Standardize the fitted outcome contrast to the target and complier populations.
complier_contrasts <- function(dat, g, complier_mass, tolerance = 1e-8) {
  if (length(g) != nrow(dat) || any(!is.finite(g)) || length(complier_mass) != 1 ||
      !is.finite(complier_mass) || complier_mass <= tolerance) stop('Invalid contrast or near-zero complier mass')
  m <- profile_feature(dat, g)
  primary <- unname((m['d1'] - m['d0']) / complier_mass)
  alternative <- unname((m['u0'] - m['u1']) / complier_mass)
  data.frame(population = unname(m['target']), primary = primary, alternative = alternative,
    difference = primary - alternative,
    contrast_itt_over_first_stage = unname((m['d1'] + m['u1'] - m['d0'] - m['u0']) / complier_mass),
    always_numerator = unname(m['d0']), never_numerator = unname(m['u1']))
}

# Both components of the observed gap depend on the same unknown ATE.
gap_ranges <- function(obs, late, lower, upper) {
  if (any(!is.finite(c(obs,late,lower,upper))) || lower > upper) stop('Invalid gap inputs')
  data.frame(observed_gap = obs-late, bias_lower = obs-upper, bias_upper = obs-lower,
             estimand_lower = lower-late, estimand_upper = upper-late)
}

# Adjust the reduced form by an assumed direct effect of lottery assignment.
er_sensitivity <- function(itt, first_stage, gamma, tolerance = 1e-8) {
  if (length(itt) != 1 || length(first_stage) != 1 || !is.finite(itt) ||
      !is.finite(first_stage) || first_stage <= tolerance || !length(gamma) || any(!is.finite(gamma)))
    stop('Invalid ITT, gamma, or near-zero first stage')
  effect <- (itt-gamma)/first_stage
  data.frame(gamma = gamma, effect = effect,
    status = ifelse(effect < -1 | effect > 1, 'outside_binary_risk_difference', 'within_necessary_range'))
}
