# Household-clustered variability of a fixed-nuisance estimating function.
cluster_se <- function(influence, household) {
  cluster_sums <- rowsum(influence, household, reorder = FALSE)[, 1]
  h <- length(cluster_sums)
  sqrt(h / (h - 1) * sum(cluster_sums^2)) / length(influence)
}

# Estimate the two potential outcome means under each weighting convention.
potential_means <- function(y, d, q, method, e = NULL, m0 = NULL, m1 = NULL) {
  q <- q / mean(q)
  if (method == "naive") {
    mu1 <- weighted.mean(y[d == 1], q[d == 1])
    mu0 <- weighted.mean(y[d == 0], q[d == 0])
    influence <- q * (d * (y - mu1) / mean(q * d) - (1 - d) * (y - mu0) / mean(q * (1 - d)))
  } else if (method == "or") {
    mu0 <- mean(q * m0); mu1 <- mean(q * m1)
    influence <- q * ((m1 - m0) - (mu1 - mu0))
  } else if (method == "ht") {
    mu1 <- mean(q * d * y / e); mu0 <- mean(q * (1 - d) * y / (1 - e))
    influence <- q * (d * y / e - (1 - d) * y / (1 - e) - (mu1 - mu0))
  } else if (method == "hajek") {
    w1 <- q * d / e; w0 <- q * (1 - d) / (1 - e)
    mu1 <- sum(w1 * y) / sum(w1); mu0 <- sum(w0 * y) / sum(w0)
    influence <- w1 * (y - mu1) / mean(w1) - w0 * (y - mu0) / mean(w0)
  } else if (method == "aipw") {
    y1 <- m1 + d * (y - m1) / e
    y0 <- m0 + (1 - d) * (y - m0) / (1 - e)
    mu1 <- mean(q * y1); mu0 <- mean(q * y0)
    influence <- q * (y1 - y0 - (mu1 - mu0))
  } else stop("Unknown method")
  list(mu0 = mu0, mu1 = mu1, estimate = mu1 - mu0, influence = influence)
}

# Solve the just-identified survey-weighted ATE balancing equations.
fit_exact_cbps <- function(x, d, q, initial, tolerance = 1e-8, max_iterations = 50) {
  beta <- initial
  for (iteration in seq_len(max_iterations)) {
    e <- as.vector(plogis(x %*% beta))
    if (any(e <= 0 | e >= 1 | !is.finite(e))) stop("Invalid propensity score during CBPS optimization")
    moment <- colSums(x * (q * (d / e - (1 - d) / (1 - e)))) / sum(q)
    if (max(abs(moment)) < tolerance) {
      return(list(fitted.values = e, coefficients = beta, converged = 0, J = NA_real_,
                  iterations = iteration, max_moment = max(abs(moment))))
    }
    derivative <- q * (d * (1 - e) / e + (1 - d) * e / (1 - e))
    information <- crossprod(x, x * derivative) / sum(q)
    step <- solve(information, moment)

    # Backtrack when a full Newton step increases the balance residual.
    step_size <- 1
    repeat {
      candidate <- beta + step_size * step
      candidate_e <- as.vector(plogis(x %*% candidate))
      if (all(is.finite(candidate_e) & candidate_e > 0 & candidate_e < 1)) {
        candidate_moment <- colSums(x * (q * (d / candidate_e - (1 - d) / (1 - candidate_e)))) / sum(q)
        if (sum(candidate_moment^2) < sum(moment^2)) break
      }
      step_size <- step_size / 2
      if (step_size < 2^-20) stop("CBPS balancing equations failed to improve")
    }
    beta <- candidate
  }
  stop("CBPS balancing equations did not converge")
}
