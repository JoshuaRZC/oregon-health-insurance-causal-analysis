source('scripts/principal-strata-functions.R')

# Bound the population ATE using observed binary outcomes and treatment.
manski_bounds <- function(d, y, q) {
  if (!length(d) || length(d) != length(y) || length(y) != length(q) || (anyNA(d) || anyNA(y) || anyNA(q)) ||
      any(!d %in% 0:1) || any(!y %in% 0:1) || any(!is.finite(q) | q <= 0) ||
      !is.finite(sum(q)) || sum(q) <= 0) stop('Invalid Manski data')
  p <- function(dd, yy) sum(q[d == dd & y == yy]) / sum(q)
  r00 <- p(0,0); r01 <- p(0,1); r10 <- p(1,0); r11 <- p(1,1)
  pd <- r10 + r11; pn <- r00 + r01
  data.frame(r00 = r00, r01 = r01, r10 = r10, r11 = r11, edy = r11,
    enotdy = r01, ed = pd, enotd = pn, mu1_lower = r11, mu1_upper = r11 + pn,
    mu0_lower = r01, mu0_upper = r01 + pd,
    lower = r11 - r01 - pd, upper = r11 + pn - r01)
}

# Calculate marginal IV bounds and flag empirical incompatibility without clipping.
iv_bounds <- function(joint) {
  x <- principal_summary(joint)
  cell <- function(z,d,y) joint$probability[joint$z == z & joint$d == d & joint$y == y]
  masses <- setNames(x$proportions$proportion, x$proportions$type)
  values <- setNames(x$means$mean, x$means$quantity)
  weighted <- function(mass, value) if (abs(mass) < 1e-12) 0 else mass * value
  base <- weighted(masses['complier'], values['complier_treated']) -
          weighted(masses['complier'], values['complier_untreated']) +
          weighted(masses['always'], values['always_treated']) -
          weighted(masses['never'], values['never_untreated'])
  d0 <- cell(0,1,0) + cell(0,1,1); d1 <- cell(1,1,0) + cell(1,1,1)
  lower <- cell(1,1,1) - (d0 + cell(0,0,1))
  upper <- cell(1,1,1) + 1 - d1 - cell(0,0,1)
  feasible <- all(x$inequalities$slack >= -1e-10) && all(masses >= -1e-10) && all(masses <= 1+1e-10)
  data.frame(lower = lower, upper = upper, decomposition_lower = unname(base-masses['always']),
    decomposition_upper = unname(base+masses['never']), always = unname(masses['always']),
    complier = unname(masses['complier']), never = unname(masses['never']),
    first_stage = unname(masses['complier']), late = x$checks$wald,
    min_slack = min(x$inequalities$slack), feasible = feasible,
    status = if (feasible) 'feasible' else 'empirical_incompatibility')
}

# Intersect the heterogeneity restriction with binary-outcome support.
heterogeneity_bounds <- function(principal, kappa) {
  if (length(kappa) != 1 || !is.numeric(kappa) || !is.finite(kappa) || kappa < 0) stop('Invalid kappa')
  mass <- setNames(principal$proportions$proportion, principal$proportions$type)
  mu <- setNames(principal$means$mean, principal$means$quantity)
  if (any(mass < -1e-10) || any(principal$inequalities$slack < -1e-10) ||
      mass['complier'] <= 1e-12 || !is.finite(principal$checks$wald))
    return(data.frame(kappa = kappa, lower = NA_real_, upper = NA_real_, status = 'invalid_iv_inputs'))
  tau <- principal$checks$wald
  restriction <- function(m, lo, hi) {
    if (m <= 1e-12) return(c(0,0))
    c(max(lo, tau-kappa), min(hi, tau+kappa))
  }
  a <- restriction(mass['always'], mu['always_treated']-1, mu['always_treated'])
  n <- restriction(mass['never'], -mu['never_untreated'], 1-mu['never_untreated'])
  if (a[1] > a[2] + 1e-12 || n[1] > n[2] + 1e-12)
    return(data.frame(kappa = kappa, lower = NA_real_, upper = NA_real_, status = 'incompatible_heterogeneity'))
  data.frame(kappa = kappa, lower = unname(mass['complier']*tau + mass['always']*a[1] + mass['never']*n[1]),
    upper = unname(mass['complier']*tau + mass['always']*a[2] + mass['never']*n[2]), status = 'feasible')
}

# Feasibility and inclusion are nested as kappa increases. Binary effects lie in [-1, 1].
continuous_tipping <- function(principal, value) {
  contains <- function(k) {
    b <- heterogeneity_bounds(principal, k)
    b$status == 'feasible' && b$lower <= value && b$upper >= value
  }
  if (!contains(2)) return(NA_real_)
  if (contains(0)) return(0)
  lo <- 0; hi <- 2
  for (i in seq_len(60)) {
    mid <- (lo + hi) / 2
    if (contains(mid)) hi <- mid else lo <- mid
  }
  hi
}
