e_value <- function(mu0, mu1) {
  if (!is.finite(mu0) || !is.finite(mu1) || mu0 <= 0 || mu1 <= 0 || mu0 > 1 || mu1 > 1)
    return(c(rr = NA_real_, e_value = NA_real_))
  rr <- mu1 / mu0
  r <- max(rr, 1 / rr)
  c(rr = rr, e_value = r + sqrt(r * (r - 1)))
}

sensitivity_estimate <- function(m0, m1, e, q, epsilon0, epsilon1) {
  missing0 <- m0 * epsilon0; missing1 <- m1 / epsilon1
  invalid <- !is.finite(missing0) | !is.finite(missing1) | missing0 < 0 | missing0 > 1 | missing1 < 0 | missing1 > 1
  feasible <- !any(invalid)
  mu1 <- if (feasible) weighted.mean(m1 * (e + (1 - e) / epsilon1), q) else NA_real_
  mu0 <- if (feasible) weighted.mean(m0 * ((1 - e) + e * epsilon0), q) else NA_real_
  data.frame(epsilon0 = epsilon0, epsilon1 = epsilon1, feasible = feasible,
             invalid_n = sum(invalid), invalid_weight_share = sum(q[invalid]) / sum(q),
             mu0 = mu0, mu1 = mu1, ate = mu1 - mu0)
}

sensitivity_grid <- function(m0, m1, e, q, levels) {
  # Intersections of infeasible observations are counted once for each grid point.
  bad0 <- outer(m0, levels, function(x, z) x * z > 1)
  bad1 <- outer(m1, levels, function(x, z) x / z > 1)
  n_bad <- outer(colSums(bad0), colSums(bad1), "+") - crossprod(bad0, bad1)
  q_bad <- outer(colSums(bad0 * q), colSums(bad1 * q), "+") - crossprod(bad0 * q, bad1)
  grid <- expand.grid(epsilon0 = levels, epsilon1 = levels)
  grid$invalid_n <- as.integer(round(as.vector(n_bad)))
  grid$invalid_weight_share <- pmax(0, as.vector(q_bad) / sum(q))
  grid$feasible <- grid$invalid_n == 0
  a <- weighted.mean(m1 * e, q); b <- weighted.mean(m1 * (1 - e), q)
  c <- weighted.mean(m0 * (1 - e), q); d <- weighted.mean(m0 * e, q)
  grid$mu1 <- ifelse(grid$feasible, a + b / grid$epsilon1, NA_real_)
  grid$mu0 <- ifelse(grid$feasible, c + d * grid$epsilon0, NA_real_)
  grid$ate <- grid$mu1 - grid$mu0
  grid
}
