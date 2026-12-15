source('scripts/partial-identification-functions.R')
source('scripts/plotting-functions.R')

# Combine the frozen samples with M5 and M6 results for population ATE bounds.
raw <- as.data.frame(readRDS('data/processed/01_candidate-first-year.rds'))
predictions <- readRDS('data/processed/03_observational-diagnostics.rds')
joint <- read.csv('results/tables/06_standardized-joint.csv')
stratum_joint <- read.csv('results/tables/06_stratum-joint.csv')
strata <- read.csv('results/tables/06_household-strata.csv')
inequalities <- read.csv('results/tables/07_iv-inequalities.csv')
old_means <- read.csv('results/tables/07_principal-outcome-means.csv')
old_prop <- read.csv('results/tables/07_compliance-proportions.csv')
observational <- read.csv('results/tables/03_observational-estimates.csv')
config <- yaml::read_yaml('configs/analysis.yml')
outcomes <- c(medical_debt = 'cost_any_owe_12m', borrowing = 'cost_borrow_12m',
              primary_care_utilization = 'doc_any_12m')
manski <- iv_results <- conditional <- consistency <- comparisons <- list()

# Compute Manski and IV bounds for the full and size-1/2 targets.
for (outcome in names(outcomes)) {
  p <- predictions[[paste0(outcome, '_X2')]]
  ix <- match(p$person_id, raw$person_id)
  if (anyNA(ix) || anyDuplicated(p$person_id) || anyDuplicated(raw$person_id)) stop('Invalid person_id merge')
  dat <- raw[ix, ]
  if (any(dat[[outcomes[[outcome]]]] != p$y) || any(dat[[config$treatment]] != p$D) ||
      any(dat$weight_12m != p$survey_weight)) stop('M2 sample mismatch')
  for (target in c('full','size_1_2')) {
    keep <- if (target == 'full') rep(TRUE, nrow(dat)) else dat$numhh_list %in% 1:2
    m <- manski_bounds(p$D[keep], p$y[keep], p$survey_weight[keep])
    j <- joint[joint$outcome == outcome & joint$target == target, ]
    b <- iv_bounds(j); principal <- principal_summary(j)
    prev <- old_prop[old_prop$outcome == outcome & old_prop$target == target & old_prop$scope == 'standardized', ]
    if (max(abs(prev$proportion - principal$proportions$proportion[match(prev$type, principal$proportions$type)])) > 1e-10) stop('M6 proportion mismatch')
    old <- old_means[old_means$outcome == outcome & old_means$target == target & old_means$scope == 'standardized', ]
    if (any(abs(old$numerator - principal$means$numerator[match(old$quantity, principal$means$quantity)]) > 1e-10)) stop('M6 numerator mismatch')
    ss <- strata[strata$outcome == outcome & strata$target == target, ]
    blocks <- list()
    for (s in ss$stratum) {
      js <- stratum_joint[stratum_joint$outcome == outcome & stratum_joint$target == target & stratum_joint$stratum == s, ]
      cnd <- iv_bounds(js)
      diag <- inequalities[inequalities$outcome == outcome & inequalities$target == 'full' & inequalities$scope == paste0('size_',s), ]
      if (nrow(diag) != 4 || abs(min(diag$slack) - cnd$min_slack) > 1e-10) stop('M6 inequality mismatch')
      cnd$outcome <- outcome; cnd$target <- target; cnd$stratum <- s
      cnd$target_weight <- ss$target_weight[ss$stratum == s]
      cnd$n_control <- ss$n_z0[ss$stratum == s]; cnd$households_control <- ss$households_z0[ss$stratum == s]
      blocks[[length(blocks)+1]] <- cnd
      conditional[[length(conditional)+1]] <- cnd
    }

    # Keep conditional infeasibility distinct from the marginal bound formulas.
    cc <- do.call(rbind, blocks)
    m$outcome <- outcome; m$target <- target; m$n <- sum(keep); m$width <- m$upper-m$lower; m$inference <- 'identification_bounds_not_ci'
    b$outcome <- outcome; b$target <- target; b$width <- b$upper-b$lower; b$inference <- 'identification_bounds_not_ci'
    b$conditional_status <- if (all(cc$feasible)) 'all_strata_feasible' else 'empirical_incompatibility'
    b$manski_lower <- m$lower; b$manski_upper <- m$upper
    b$width_reduction <- m$width-b$width
    b$inside_manski <- b$lower >= m$lower-1e-10 && b$upper <= m$upper+1e-10
    b$weighted_conditional_lower <- sum(cc$target_weight * cc$lower)
    b$weighted_conditional_upper <- sum(cc$target_weight * cc$upper)
    b$conditional_interpretation <- if (all(cc$feasible)) 'valid_under_assumptions' else 'formula_only_conditional_model_infeasible'
    ch <- data.frame(outcome = outcome, target = target, manski_width_error = m$width-1,
      iv_width_error = b$width-(1-b$complier), lower_decomposition_error = b$lower-b$decomposition_lower,
      upper_decomposition_error = b$upper-b$decomposition_upper,
      conditional_lower_error = b$lower-b$weighted_conditional_lower,
      conditional_upper_error = b$upper-b$weighted_conditional_upper,
      manski_ordered_in_range = m$lower <= m$upper && m$lower >= -1-1e-10 && m$upper <= 1+1e-10,
      iv_ordered_in_range = b$lower <= b$upper && b$lower >= -1-1e-10 && b$upper <= 1+1e-10,
      inside_manski = b$inside_manski, conditional_model_feasible = all(cc$feasible))
    manski[[length(manski)+1]] <- m; iv_results[[length(iv_results)+1]] <- b
    consistency[[length(consistency)+1]] <- ch
    if (target == 'full') {
      obs <- observational[observational$outcome == outcome & observational$specification == 'X2' & observational$estimator %in% c('naive','logistic_aipw'), ]
      comparisons[[length(comparisons)+1]] <- data.frame(outcome = outcome, target = target,
        naive = obs$ate[obs$estimator == 'naive'], observational_aipw = obs$ate[obs$estimator == 'logistic_aipw'],
        late = b$late, manski_lower = m$lower, manski_upper = m$upper, iv_lower = b$lower, iv_upper = b$upper,
        observational_in_iv_bounds = obs$ate[obs$estimator == 'logistic_aipw'] >= b$lower && obs$ate[obs$estimator == 'logistic_aipw'] <= b$upper,
        late_in_iv_bounds = b$late >= b$lower && b$late <= b$upper)
    }
  }
}
manski <- do.call(rbind,manski); iv_results <- do.call(rbind,iv_results)
conditional <- do.call(rbind,conditional); consistency <- do.call(rbind,consistency)
comparisons <- do.call(rbind,comparisons)
write.csv(manski, 'results/tables/08_manski-bounds.csv', row.names = FALSE)
write.csv(iv_results, 'results/tables/08_iv-bounds.csv', row.names = FALSE)
write.csv(conditional, 'results/tables/08_conditional-feasibility.csv', row.names = FALSE)
write.csv(consistency, 'results/tables/08_bounds-checks.csv', row.names = FALSE)
write.csv(comparisons, 'results/tables/08_estimand-comparison.csv', row.names = FALSE)

# Examine heterogeneity restrictions and continuous compatibility thresholds.
principal <- principal_summary(joint[joint$outcome == 'medical_debt' & joint$target == 'full', ])
heterogeneity <- do.call(rbind, lapply(seq(0,1,by=.01), function(k) heterogeneity_bounds(principal,k)))
obs <- comparisons$observational_aipw[comparisons$outcome == 'medical_debt']
first_grid <- function(value) {
  ok <- heterogeneity$status == 'feasible' & heterogeneity$lower <= value & heterogeneity$upper >= value
  if (any(ok, na.rm = TRUE)) min(heterogeneity$kappa[ok], na.rm = TRUE) else NA_real_
}
thresh <- data.frame(comparison = c('zero','observational_aipw'), value = c(0,obs),
  first_grid_kappa = c(first_grid(0),first_grid(obs)), grid_step = .01,
  continuous_kappa = c(continuous_tipping(principal, 0), continuous_tipping(principal, obs)),
  interpretation = 'compatibility_threshold_not_estimated_heterogeneity')
heterogeneity$scenario <- heterogeneity$kappa %in% c(0,.05,.1,.15,.2,.25,.5,1)
heterogeneity$inference <- 'identification_bounds_not_ci'
write.csv(heterogeneity, 'results/tables/08_heterogeneity-sensitivity.csv', row.names = FALSE)
valid <- heterogeneity[heterogeneity$status == 'feasible', ]
reference <- iv_results[iv_results$outcome == 'medical_debt' & iv_results$target == 'full', ]
zero <- heterogeneity[heterogeneity$kappa == 0, ]
last <- tail(heterogeneity,1)
hchecks <- data.frame(nested = all(diff(valid$lower) <= 1e-10) && all(diff(valid$upper) >= -1e-10),
  homogeneity_status = zero$status, homogeneity_lower_error = zero$lower - reference$late,
  homogeneity_upper_error = zero$upper - reference$late,
  kappa_1_status = last$status, kappa_1_lower_error = last$lower - reference$lower,
  kappa_1_upper_error = last$upper - reference$upper,
  infeasible_grid_points = sum(heterogeneity$status != 'feasible'))
write.csv(hchecks, 'results/tables/08_heterogeneity-checks.csv', row.names = FALSE)
write.csv(thresh, 'results/tables/08_heterogeneity-thresholds.csv', row.names = FALSE)

# Plot identification intervals separately from confidence intervals.
labels <- c(medical_debt='Medical debt', borrowing='Borrowing or late bills', primary_care_utilization='Primary care utilization')
intervals <- rbind(data.frame(outcome=manski$outcome[manski$target=='full'], method='Manski ATE bounds',
                             lower=manski$lower[manski$target=='full'],upper=manski$upper[manski$target=='full']),
                   data.frame(outcome=iv_results$outcome[iv_results$target=='full'],method='IV ATE bounds',
                              lower=iv_results$lower[iv_results$target=='full'],upper=iv_results$upper[iv_results$target=='full']))
intervals$outcome <- factor(intervals$outcome, levels=names(labels), labels=unname(labels))
fig <- ggplot2::ggplot(intervals, ggplot2::aes(y=outcome, xmin=lower*100, xmax=upper*100, color=method)) +
 ggplot2::geom_vline(xintercept=0, color='grey60') +
 ggplot2::geom_errorbar(width=.2, linewidth=.8, position=ggplot2::position_dodge(width=.5)) +
 ggplot2::labs(title='Estimated identification bounds for the population ATE', subtitle='Full target; bounds reflect different assumptions',
               x='ATE (percentage points)', y=NULL, color=NULL, caption='Marginal IV bounds; primary-care size-3 conditional model is incompatible.\nIdentification bounds are not confidence intervals.') +
 ggplot2::theme_minimal(base_size=10) + ggplot2::theme(legend.position='bottom')
save_figure('08_ate-bounds-comparison',fig,8,5)
valid <- heterogeneity[heterogeneity$status == 'feasible', ]
base <- iv_results[iv_results$outcome == 'medical_debt' & iv_results$target == 'full', ]
fig <- ggplot2::ggplot(valid, ggplot2::aes(x=kappa)) +
 ggplot2::geom_ribbon(ggplot2::aes(ymin=lower*100,ymax=upper*100), fill='#69a9cc', alpha=.35) +
 ggplot2::geom_line(ggplot2::aes(y=lower*100),color='#0072B2') + ggplot2::geom_line(ggplot2::aes(y=upper*100),color='#0072B2') +
 ggplot2::geom_hline(yintercept=0,color='grey45') +
 ggplot2::geom_hline(yintercept=obs*100, color='#9B4E9B', linetype='longdash') +
 ggplot2::annotate('text', x=.98, y=obs*100, label='X2 Logistic AIPW (observational ATE)',
                   hjust=1, vjust=-.6, size=3, color='#853B85') +
 ggplot2::geom_hline(yintercept=c(base$lower,base$upper)*100,linetype='dashed',color='grey50') +
 ggplot2::geom_vline(data=thresh[!is.na(thresh$continuous_kappa), ], ggplot2::aes(xintercept=continuous_kappa),
                     linetype='dotted', color='grey45') +
 ggplot2::annotate('text', x=thresh$continuous_kappa, y=c(23,16),
                   label=sprintf(c('Zero: %.4f', 'AIPW: %.4f'), thresh$continuous_kappa),
                   angle=90, hjust=1, size=3, color='grey30') +
 ggplot2::labs(title='Sensitivity to treatment-effect heterogeneity', subtitle='Medical debt; dashed lines: IV bounds without extra restrictions',
               x=expression(kappa), y='ATE identification bounds (percentage points)',
               caption='Dotted lines: continuous compatibility thresholds. Shading is not a confidence interval.') + ggplot2::theme_minimal(base_size=10)
save_figure('08_heterogeneity-sensitivity',fig,8,5)
print(manski[,c('outcome','target','lower','upper','width')],row.names=FALSE)
print(iv_results[,c('outcome','target','lower','upper','width','conditional_status','inside_manski')],row.names=FALSE)
print(thresh,row.names=FALSE)
