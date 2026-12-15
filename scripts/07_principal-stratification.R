source('scripts/principal-strata-functions.R')
source('scripts/plotting-functions.R')

# Use the M5 joint probabilities to identify compliance shares and outcome means.
joint <- read.csv('results/tables/06_standardized-joint.csv')
stratum_joint <- read.csv('results/tables/06_stratum-joint.csv')
iv <- read.csv('results/tables/06_standardized-iv.csv')
strata <- read.csv('results/tables/06_household-strata.csv')
proportions <- means <- inequalities <- checks <- list()

# Retain both standardized and stratum-specific inequality and mixture checks.
for (outcome in unique(joint$outcome)) for (target in c('full', 'size_1_2')) {
  pooled <- joint[joint$outcome == outcome & joint$target == target, ]
  groups <- list(standardized = pooled)
  if (target == 'full') for (s in 1:3) groups[[paste0('size_', s)]] <- stratum_joint[stratum_joint$outcome == outcome & stratum_joint$target == target & stratum_joint$stratum == s, ]
  for (scope in names(groups)) {
    ans <- principal_summary(groups[[scope]])
    if (scope == 'standardized') {
      ref <- iv[iv$outcome == outcome & iv$target == target, ]
      if (abs(ans$checks$first_stage - ref$first_stage) > 1e-10 || abs(ans$checks$wald - ref$wald) > 1e-10) stop('M5 mismatch')
    }
    for (item in c('proportions','means','inequalities','checks')) {
      x <- ans[[item]]; x$outcome <- outcome; x$target <- target; x$scope <- scope
      if (item == 'proportions') proportions[[length(proportions)+1]] <- x
      if (item == 'means') means[[length(means)+1]] <- x
      if (item == 'inequalities') inequalities[[length(inequalities)+1]] <- x
      if (item == 'checks') checks[[length(checks)+1]] <- x
    }
  }
}
proportions <- do.call(rbind, proportions); means <- do.call(rbind, means)
inequalities <- do.call(rbind, inequalities); checks <- do.call(rbind, checks)
proportions$inference <- 'pending'; means$inference <- 'pending'
checks$wald_difference <- checks$complier_effect - checks$wald
checks$dy_difference <- checks$reconstructed_DY_z1 - checks$observed_DY_z1
checks$notdy_difference <- checks$reconstructed_notD_Y_z0 - checks$observed_notD_Y_z0
checks$inference <- 'point_estimate_only'
inequalities$inference <- 'descriptive_only'
write.csv(proportions, 'results/tables/07_compliance-proportions.csv', row.names = FALSE)
write.csv(means, 'results/tables/07_principal-outcome-means.csv', row.names = FALSE)
write.csv(inequalities, 'results/tables/07_iv-inequalities.csv', row.names = FALSE)
write.csv(checks, 'results/tables/07_mixture-checks.csv', row.names = FALSE)

# Reconstruct the medical-debt sample for pre-lottery baseline profiles.
raw <- as.data.frame(readRDS('data/processed/01_candidate-first-year.rds'))
p <- readRDS('data/processed/03_observational-diagnostics.rds')$medical_debt_X2
ix <- match(p$person_id, raw$person_id)
if (anyNA(ix) || anyDuplicated(p$person_id) || anyDuplicated(raw$person_id)) stop('Invalid sample merge')
dat <- raw[ix, ]; dat$S <- dat$numhh_list; dat$Z <- dat$treatment; dat$D <- p$D; dat$q <- p$survey_weight
if (any(dat$weight_12m != p$survey_weight) || any(dat$ohp_all_ever_firstn_30sep2009 != p$D) || any(dat$cost_any_owe_12m != p$y)) stop('M2 sample mismatch')
config <- yaml::read_yaml('configs/analysis.yml')
features <- list(age = config$reference_year - dat$birthyear_list, female = dat$female_list,
 size_1 = as.numeric(dat$S == 1), size_2 = as.numeric(dat$S == 2), size_3 = as.numeric(dat$S == 3),
 snap_participation = dat$snap_ever_presurvey12m, snap_amount = dat$snap_tot_hh_presurvey12m,
 tanf_participation = dat$tanf_ever_presurvey12m, tanf_amount = dat$tanf_tot_hh_presurvey12m)
binary <- c('female','size_1','size_2','size_3','snap_participation','tanf_participation')
profiles <- list()

# Compare target and principal-stratum profiles using both complier expressions.
for (target in c('full','size_1_2')) {
  keep <- if (target == 'full') rep(TRUE, nrow(dat)) else dat$S %in% 1:2
  d <- dat[keep, ]; mass <- proportions[proportions$outcome == 'medical_debt' & proportions$target == target & proportions$scope == 'standardized', ]
  mass <- setNames(mass$proportion, mass$type)
  for (name in names(features)) {
    x <- features[[name]][keep]; m <- profile_feature(d, x)
    numerators <- c(always = m['d0'], complier = m['d1']-m['d0'], never = m['u1'], complier_alternative = m['u0']-m['u1'])
    denom <- mass[c('always','complier','never','complier')]
    values <- ifelse(abs(denom) < 1e-12, NA_real_, numerators / denom)
    invalid <- if (name %in% binary) values < -1e-12 | values > 1+1e-12 else values < -1e-12
    status <- ifelse(denom < -1e-12, 'negative_mass', ifelse(abs(denom) < 1e-12, 'zero_mass', ifelse(invalid, 'invalid_feature_mean', ifelse(denom < .01, 'small_mass', 'ok'))))
    reconstruction <- sum(numerators[1:3])
    profiles[[length(profiles)+1]] <- data.frame(target = target, feature = name,
      type = c('always','complier','never','complier_alternative'), numerator = unname(numerators),
      denominator = unname(denom), mean = unname(values), target_mean = unname(m['target']),
      reconstruction = unname(reconstruction), reconstruction_difference = unname(reconstruction-m['target']),
      alternative_difference = unname(values[2]-values[4]), status = unname(status), inference = 'pending')
  }
}
profiles <- do.call(rbind, profiles)
write.csv(profiles, 'results/tables/07_baseline-profiles.csv', row.names = FALSE)

# Plot medical-debt compliance shares, outcome means, and selected profiles.
plot <- subset(proportions, outcome == 'medical_debt' & target == 'full')
plot$scope <- factor(plot$scope, levels = c('standardized','size_1','size_2','size_3'), labels = c('Target','Size 1','Size 2','Size 3'))
fig <- ggplot2::ggplot(plot, ggplot2::aes(x = scope, y = proportion * 100, fill = type)) + ggplot2::geom_col() +
 ggplot2::labs(title = 'Estimated compliance composition', subtitle = 'Medical-debt sample; size-3 control: 3 households', x = NULL, y = 'Population share (%)', fill = NULL) +
 ggplot2::theme_minimal(base_size = 10) + ggplot2::theme(legend.position = 'bottom')
save_figure('07_compliance-composition', fig, 8, 5)
plot <- subset(means, outcome == 'medical_debt' & target == 'full' & scope == 'standardized')
plot$quantity <- factor(plot$quantity, levels = c('always_treated','complier_treated','complier_untreated','never_untreated'),
 labels = c('Always: treated','Complier: treated','Complier: untreated','Never: untreated'))
fig <- ggplot2::ggplot(plot, ggplot2::aes(x = mean * 100, y = quantity)) + ggplot2::geom_point(size = 3, color = '#0072B2') +
 ggplot2::labs(title = 'Identified medical-debt risks', subtitle = 'Other treatment-state means for always- and never-takers are unidentified', x = 'Estimated risk (%)', y = NULL) + ggplot2::theme_minimal(base_size = 10)
save_figure('07_principal-outcome-means', fig, 8, 5)
plot <- subset(profiles, target == 'full' & feature %in% c('snap_participation','tanf_participation') & type != 'complier_alternative')
targets <- unique(plot[, c('feature','target_mean')]); targets$type <- 'target'; targets$mean <- targets$target_mean
plot <- rbind(plot[,c('feature','type','mean')], targets[,c('feature','type','mean')])
plot$feature <- factor(plot$feature, levels = c('snap_participation','tanf_participation'), labels = c('Prior SNAP','Prior TANF'))
plot$type <- factor(plot$type, levels = c('never','complier','always','target'),
                    labels = c('Never-takers','Compliers','Always-takers','Target population'))
plot$label <- ifelse(plot$feature == 'Prior SNAP', sprintf('%.1f%%', plot$mean * 100),
                     sprintf('%.2f%%', plot$mean * 100))
fig <- ggplot2::ggplot(plot, ggplot2::aes(x = mean * 100, y = type)) +
 ggplot2::geom_vline(data = subset(plot, type == 'Target population'),
                     ggplot2::aes(xintercept = mean * 100), color = 'grey60', linetype = 'dashed') +
 ggplot2::geom_point(ggplot2::aes(color = type, shape = type), size = 3) +
 ggplot2::geom_text(ggplot2::aes(label = label), hjust = -.45, size = 3.2, color = 'grey20') +
 ggplot2::facet_wrap(~feature, scales = 'free_x', nrow = 1) +
 ggplot2::scale_color_manual(values = c('Target population' = '#777777', 'Always-takers' = '#B79D96',
                                        'Compliers' = '#0072B2', 'Never-takers' = '#8BA6A5')) +
 ggplot2::scale_shape_manual(values = c('Target population' = 18, 'Always-takers' = 15,
                                        'Compliers' = 17, 'Never-takers' = 16)) +
 ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(.08, .25))) +
 ggplot2::labs(title = 'Pre-lottery program participation', subtitle = 'Medical-debt sample; target and principal-stratum estimates',
               x = 'Estimated participation (%)', y = NULL, caption = 'Panels use different x-axis scales. Point estimates only.') +
 ggplot2::theme_minimal(base_size = 10) + ggplot2::theme(legend.position = 'none')
save_figure('07_baseline-profiles', fig, 8, 5)
print(subset(proportions, outcome == 'medical_debt' & scope == 'standardized'))
print(subset(means, outcome == 'medical_debt' & scope == 'standardized'))
print(subset(profiles, target == 'full' & feature %in% c('snap_participation','snap_amount','tanf_participation','tanf_amount'))[,c('feature','type','mean','target_mean','status')])
print(table(inequalities$scope, inequalities$status))
