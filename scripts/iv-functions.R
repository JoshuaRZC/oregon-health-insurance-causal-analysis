# Standardize each lottery arm to the same survey-weighted stratum distribution.
standardized_iv <- function(data) {
  needed <- c("household_id", "S", "Z", "D", "Y", "q")
  if (!all(needed %in% names(data)) || anyNA(data[needed]) ||
      any(!is.finite(data$q) | data$q <= 0) ||
      any(!data$Z %in% 0:1) || any(!data$D %in% 0:1) || any(!data$Y %in% 0:1)) stop("Invalid IV input")
  total <- sum(data$q); n <- nrow(data); strata <- sort(unique(data$S))
  cells <- list(); stratum <- list(); moments <- list()
  for (s in strata) {
    in_s <- data$S == s
    ps <- sum(data$q[in_s]) / total
    row <- data.frame(stratum = s, target_weight = ps, n = sum(in_s),
                      households = length(unique(data$household_id[in_s])))
    for (z in 0:1) {
      take <- in_s & data$Z == z
      if (!any(take)) stop("Empty lottery arm in stratum ", s)
      q <- data$q[take]; y <- data$Y[take]; d <- data$D[take]
      vals <- c(D = weighted.mean(d, q), Y = weighted.mean(y, q),
                DY = weighted.mean(d * y, q), notD_Y = weighted.mean((1-d) * y, q))
      row[[paste0("n_z",z)]] <- sum(take)
      row[[paste0("households_z",z)]] <- length(unique(data$household_id[take]))
      row[[paste0("q_z",z)]] <- sum(q)
      row[[paste0("D_z",z)]] <- vals["D"]
      row[[paste0("Y_z",z)]] <- vals["Y"]
      moments[[length(moments)+1]] <- data.frame(stratum = s, z = z, variable = names(vals), value = unname(vals), target_weight = ps)
      for (dd in 0:1) for (yy in 0:1) {
        cells[[length(cells)+1]] <- data.frame(stratum = s, z = z, d = dd, y = yy,
          probability = sum(q[d == dd & y == yy]) / sum(q), target_weight = ps)
      }
    }
    row$first_stage <- row$D_z1 - row$D_z0
    row$reduced_form <- row$Y_z1 - row$Y_z0
    row$first_stage_contribution <- ps * row$first_stage
    row$reduced_form_contribution <- ps * row$reduced_form
    stratum[[length(stratum)+1]] <- row
  }
  stratum <- do.call(rbind, stratum); cells <- do.call(rbind, cells); moments <- do.call(rbind, moments)

  # Average each arm over the target household-size distribution.
  joint <- aggregate(I(probability * target_weight) ~ z + d + y, cells, sum)
  names(joint)[4] <- "probability"
  standardized <- aggregate(I(value * target_weight) ~ z + variable, moments, sum)
  names(standardized)[3] <- "value"
  get <- function(z, variable) standardized$value[standardized$z == z & standardized$variable == variable]
  first_stage <- get(1,"D") - get(0,"D"); reduced_form <- get(1,"Y") - get(0,"Y")
  wald <- if (abs(first_stage) > .Machine$double.eps) reduced_form / first_stage else NA_real_

  # The estimated q-weighted stratum shares are included in both influence functions.
  # Cluster the reduced-form and first-stage influence functions by household.
  influence <- matrix(NA_real_, nrow = n, ncol = 2, dimnames = list(NULL, c("Y", "D")))
  for (variable in c("Y", "D")) {
    delta <- if (variable == "Y") reduced_form else first_stage
    for (j in seq_len(nrow(stratum))) {
      s <- stratum$stratum[j]; ix <- data$S == s; ps <- stratum$target_weight[j]
      m1 <- stratum[[paste0(variable,"_z1")]][j]; m0 <- stratum[[paste0(variable,"_z0")]][j]
      r1 <- stratum$q_z1[j] / total; r0 <- stratum$q_z0[j] / total
      influence[ix,variable] <- (data$q[ix] / mean(data$q)) * (m1-m0-delta +
        ps * (data$Z[ix] * (data[[variable]][ix]-m1) / r1 -
                (1-data$Z[ix]) * (data[[variable]][ix]-m0) / r0))
    }
  }
  h <- length(unique(data$household_id))
  grouped <- rowsum(influence, data$household_id, reorder = FALSE)
  covariance <- crossprod(grouped) * (h / (h - 1)) / n^2
  ratio_var <- if (is.finite(wald)) drop(c(1,-wald) %*% covariance %*% c(1,-wald)) / first_stage^2 else NA_real_
  summary <- data.frame(n = n, households = h, M0_D = get(0,"D"), M1_D = get(1,"D"),
    M0_Y = get(0,"Y"), M1_Y = get(1,"Y"), reduced_form = reduced_form,
    reduced_form_se = sqrt(covariance["Y","Y"]), first_stage = first_stage,
    first_stage_se = sqrt(covariance["D","D"]), covariance = covariance["Y","D"],
    wald = wald, wald_se = sqrt(ratio_var), inference = "household_cluster_delta_estimated_stratum_weights")
  list(summary = summary, stratum = stratum, cells = cells, joint = joint, moments = standardized,
       stratum_moments = moments)
}

# Compare standardized joint probabilities with their corresponding moments.
check_joint_identities <- function(iv) {
  cells <- iv$joint
  do.call(rbind, lapply(0:1, function(z) {
    a <- cells[cells$z == z, ]
    target <- iv$moments[iv$moments$z == z, ]
    m <- setNames(target$value, target$variable)
    data.frame(z = z, min_probability = min(a$probability), sum_probability = sum(a$probability),
      D_difference = sum(a$probability[a$d == 1]) - m["D"],
      Y_difference = sum(a$probability[a$y == 1]) - m["Y"],
      DY_difference = a$probability[a$d == 1 & a$y == 1] - m["DY"],
      notD_Y_difference = a$probability[a$d == 0 & a$y == 1] - m["notD_Y"], row.names = NULL)
  }))
}


# Repeat the joint-probability checks within each household-size stratum.
check_stratum_joint <- function(iv) {
  do.call(rbind, lapply(unique(iv$cells$stratum), function(s) do.call(rbind, lapply(0:1, function(z) {
    a <- iv$cells[iv$cells$stratum == s & iv$cells$z == z, ]
    m <- iv$stratum_moments[iv$stratum_moments$stratum == s & iv$stratum_moments$z == z, ]
    m <- setNames(m$value, m$variable)
    data.frame(stratum = s, z = z, min_probability = min(a$probability), sum_probability = sum(a$probability),
      D_difference = sum(a$probability[a$d == 1]) - m["D"],
      Y_difference = sum(a$probability[a$y == 1]) - m["Y"],
      DY_difference = a$probability[a$d == 1 & a$y == 1] - m["DY"],
      notD_Y_difference = a$probability[a$d == 0 & a$y == 1] - m["notD_Y"], row.names = NULL)
  }))))
}
