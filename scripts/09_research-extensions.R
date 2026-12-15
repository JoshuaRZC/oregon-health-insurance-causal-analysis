source('scripts/extension-functions.R')
source('scripts/iv-functions.R')
source('scripts/plotting-functions.R')

# Reconstruct the medical-debt sample and retrieve the fitted M2 and M5 results.
raw <- as.data.frame(readRDS('data/processed/01_candidate-first-year.rds'))
pred <- readRDS('data/processed/03_observational-diagnostics.rds')$medical_debt_X2
ids <- match(pred$person_id, raw$person_id)
if (anyNA(ids) || anyDuplicated(pred$person_id) || anyDuplicated(raw$person_id)) stop('Invalid person_id merge')
d <- raw[ids, ]; d$S <- d$numhh_list; d$Z <- d$treatment; d$D <- pred$D; d$Y <- pred$y; d$q <- pred$survey_weight
if (any(d$weight_12m != pred$survey_weight) || any(d$ohp_all_ever_firstn_30sep2009 != pred$D) ||
    any(d$cost_any_owe_12m != pred$y)) stop('M2 sample mismatch')
iv <- subset(read.csv('results/tables/06_standardized-iv.csv'), outcome=='medical_debt' & target=='full')
ests <- read.csv('results/tables/03_observational-estimates.csv')
obs <- subset(ests, outcome=='medical_debt' & specification=='X2' & estimator=='logistic_aipw')$ate
or <- subset(ests, outcome=='medical_debt' & specification=='X2' & estimator=='outcome_regression')$ate
pops <- subset(read.csv('results/tables/07_compliance-proportions.csv'), outcome=='medical_debt' & target=='full' & scope=='standardized')
mass <- setNames(pops$proportion,pops$type)
if (abs(mass['complier']-iv$first_stage) > 1e-10) stop('M5/M6 first stage mismatch')

# Standardize the fitted outcome contrast to compliers using two expressions.
g <- pred$m1-pred$m0
contrast <- complier_contrasts(d,g,mass['complier'])
if (abs(contrast$population-or) > 1e-10 || abs(contrast$difference-contrast$contrast_itt_over_first_stage) > 1e-10) stop('OR standardization mismatch')
contrast$always <- if (mass['always'] > 1e-8) contrast$always_numerator/mass['always'] else NA_real_
contrast$never <- if (mass['never'] > 1e-8) contrast$never_numerator/mass['never'] else NA_real_
contrast$population_or_reference <- or
contrast$composition <- contrast$population-contrast$primary
contrast$remaining <- contrast$primary-iv$wald
contrast$population_minus_late <- contrast$population-iv$wald
contrast$alternative_composition <- contrast$population-contrast$alternative
contrast$composition_share <- if (abs(contrast$population_minus_late) > 1e-12) contrast$composition/contrast$population_minus_late else NA_real_
contrast$alternative_composition_share <- if (abs(contrast$population_minus_late) > 1e-12) contrast$alternative_composition/contrast$population_minus_late else NA_real_
contrast$gap_identity_error <- contrast$composition+contrast$remaining-contrast$population_minus_late
contrast$inference <- 'pending_paired_household_bootstrap'
write.csv(contrast,'results/tables/09_complier-standardized-or.csv',row.names=FALSE)

# Decompose the observational–IV gap over the same unknown population ATE.
bounds <- subset(read.csv('results/tables/08_iv-bounds.csv'),outcome=='medical_debt' & target=='full')
h <- read.csv('results/tables/08_heterogeneity-sensitivity.csv')
gap <- gap_ranges(obs,iv$wald,bounds$lower,bounds$upper); gap$scenario <- 'IV unrestricted'; gap$kappa <- NA_real_; gap$status <- bounds$status
for (k in c(0,.1,.2,.5,1)) {
 b <- h[abs(h$kappa-k)<1e-10, ]
 if (b$status == 'feasible') a <- gap_ranges(obs,iv$wald,b$lower,b$upper)
 else a <- data.frame(observed_gap=obs-iv$wald, bias_lower=NA_real_, bias_upper=NA_real_, estimand_lower=NA_real_, estimand_upper=NA_real_)
 a$scenario <- 'heterogeneity restricted'; a$kappa <- k; a$status <- b$status
 gap <- rbind(gap,a)
}
gap$note <- 'components share one unknown ATE; ranges cannot vary independently'
write.csv(gap,'results/tables/09_ate-late-gap.csv',row.names=FALSE)

# Evaluate exclusion-restriction scenarios and numerical equality thresholds.
gamma <- seq(-.08,.08,by=.001)
er <- er_sensitivity(iv$reduced_form,iv$first_stage,gamma)
er$scenario <- round(er$gamma,3) %in% c(-.08,-.06,-.04,-.02,0,.02,.04,.06,.08)
er$inference <- 'pending_paired_household_bootstrap'
thresholds <- data.frame(comparison=c('zero_effect','observational_aipw','complier_standardized_or'),
 target_effect=c(0,obs,contrast$primary),
 gamma=iv$reduced_form-iv$first_stage*c(0,obs,contrast$primary),
 note='scenario of numerical equality; not estimated ER violation')
if (abs(er_sensitivity(iv$reduced_form,iv$first_stage,0)$effect-iv$wald)>1e-10) stop('Gamma zero mismatch')
write.csv(er,'results/tables/09_er-sensitivity.csv',row.names=FALSE)
write.csv(thresholds,'results/tables/09_er-thresholds.csv',row.names=FALSE)

# The official codebook defines OHP Standard over the same notification-to-2009 window.
alt_d <- as.numeric(d$ohp_std_ever_firstn_30sep2009)
if (anyNA(alt_d) || any(!alt_d %in% 0:1)) stop('OHP Standard has missing or nonbinary values')
alt <- d; alt$D <- alt_d
alt_iv <- standardized_iv(alt)$summary
alternative <- rbind(data.frame(treatment='any_medicaid', n=iv$n, enrollment=weighted.mean(d$D,d$q),
 M0_D=iv$M0_D,M1_D=iv$M1_D,first_stage=iv$first_stage,wald=iv$wald),
 data.frame(treatment='ohp_standard',n=alt_iv$n,enrollment=weighted.mean(alt$D,alt$q),
 M0_D=alt_iv$M0_D,M1_D=alt_iv$M1_D,first_stage=alt_iv$first_stage,wald=alt_iv$wald))
alternative$window <- '2008-03-10 to 2009-09-30; may extend beyond survey outcome timing'
write.csv(alternative,'results/tables/09_alternative-treatment.csv',row.names=FALSE)

# Collect the main estimates and diagnostics for an integrated comparison.
comparison <- read.csv('results/tables/04_method-comparison.csv')
comparison <- subset(comparison,outcome=='medical_debt' & specification=='X2' & model=='logistic')
base_balance <- read.csv('results/tables/04_balance-summary.csv')
base_balance <- subset(base_balance,outcome=='medical_debt' & specification=='X2' & method=='unadjusted' & comparison=='treated_control' & feature_type=='all')
e <- subset(read.csv('results/tables/05_e-values.csv'),outcome=='medical_debt' & estimator=='logistic_aipw')
m7 <- read.csv('results/tables/08_heterogeneity-thresholds.csv')
profile <- subset(read.csv('results/tables/07_baseline-profiles.csv'),target=='full' & feature=='snap_participation')
naive <- subset(ests,outcome=='medical_debt' & specification=='X2' & estimator=='naive')$ate
x1 <- subset(ests,outcome=='medical_debt' & specification=='X1' & estimator=='logistic_aipw')$ate
manski <- subset(read.csv('results/tables/08_manski-bounds.csv'),outcome=='medical_debt' & target=='full')
selected <- h[abs(h$kappa-.2)<1e-10,]
integrated <- data.frame(section=c('Association','Observational','Observational','Balance','Balance','Weights','Weights','E-value',
 'IV','Principal strata','Principal strata','Principal strata','Manski ATE bounds','IV ATE bounds','Heterogeneity bounds',
 'M7 thresholds','M7 thresholds','Composition','Composition','ER sensitivity','ER sensitivity'),
 measure=c('Naive difference','X1 logistic AIPW','X2 logistic AIPW','Unadjusted max abs SMD','X2 logistic max abs SMD','X2 logistic control ESS','X2 logistic treated ESS','X2 AIPW point E-value',
 'Standardized IV LATE','Complier proportion','Complier prior SNAP participation','Target prior SNAP participation','Lower','Lower','kappa 0.20 lower',
 'kappa zero threshold','kappa AIPW threshold','Population OR','Complier-standardized OR','gamma zero threshold','gamma AIPW threshold'),
 estimate=c(naive,x1,obs,base_balance$max_abs_smd,comparison$treated_control_all_max_abs_smd,comparison$group0_ess,comparison$group1_ess,e$point_e_value,
 iv$wald,mass['complier'],profile$mean[profile$type=='complier'],profile$target_mean[1],manski$lower,bounds$lower,selected$lower,
 m7$continuous_kappa[m7$comparison=='zero'],m7$continuous_kappa[m7$comparison=='observational_aipw'],contrast$population,contrast$primary,thresholds$gamma[1],thresholds$gamma[2]),
 upper=c(rep(NA_real_,12),manski$upper,bounds$upper,selected$upper,rep(NA_real_,6)), row.names=NULL)
tip4 <- subset(read.csv('results/tables/05_sensitivity-tipping-comparison.csv'), model=='logistic' & estimator=='doubly_robust')
integrated <- rbind(integrated, data.frame(section='M4 sensitivity',
  measure=c('DR null tipping epsilon0','DR null tipping epsilon1'),
  estimate=c(tip4$epsilon0,tip4$epsilon1), upper=NA_real_))
write.csv(integrated,'results/tables/09_integrated-results.csv',row.names=FALSE)

# Plot the model-implied contrasts, exclusion scenarios, and identification results.
plot <- data.frame(method=factor(c('Population OR','Complier-standardized OR','Standardized IV LATE'),
 levels=c('Standardized IV LATE','Complier-standardized OR','Population OR')),
 estimate=c(contrast$population,contrast$primary,iv$wald))
fig <- ggplot2::ggplot(plot,ggplot2::aes(x=estimate*100,y=method,color=method,shape=method)) +
 ggplot2::geom_vline(xintercept=0,color='grey60') + ggplot2::geom_point(size=3) +
 ggplot2::geom_text(ggplot2::aes(label=sprintf('%.2f pp',estimate*100)),nudge_y=.18,size=3.2,show.legend=FALSE) +
 ggplot2::labs(title='Population composition and effect estimates',subtitle=sprintf('Model-implied composition difference: %.2f pp',contrast$composition*100),
 x='Estimate (percentage points)',y=NULL,caption='OR contrasts are model-implied; IV LATE uses different assumptions. Point estimates only.') +
 ggplot2::theme_minimal(base_size=10) + ggplot2::theme(legend.position='none')
save_figure('09_complier-standardization',fig,8,5)

fig <- ggplot2::ggplot(er,ggplot2::aes(x=gamma*100,y=effect*100)) +
 ggplot2::geom_hline(yintercept=0,color='grey60') + ggplot2::geom_vline(xintercept=0,color='grey60') +
 ggplot2::geom_hline(yintercept=obs*100,color='#9B4E9B',linetype='dashed') +
 ggplot2::geom_line(ggplot2::aes(linetype=status),color='#0072B2',linewidth=.8,show.legend=FALSE) +
 ggplot2::geom_vline(xintercept=thresholds$gamma[1:2]*100,linetype='dotted',color='grey35') +
 ggplot2::annotate('text',x=thresholds$gamma[1:2]*100,y=c(18,18),label=c('Zero effect','AIPW equality'),angle=90,hjust=1,size=3) +
 ggplot2::annotate('text',x=7.7,y=obs*100,label='X2 Logistic AIPW (observational ATE)',hjust=1,vjust=-.6,size=3,color='#853B85') +
 ggplot2::labs(title='Exclusion restriction sensitivity',subtitle='Medical debt; gamma is an assumed direct-assignment component',
 x=expression(gamma~'(percentage points)'),y='Complier effect scenario (percentage points)',linetype=NULL,
 caption='Scenarios, not confidence intervals; the binary range check is necessary but not sufficient.') +
 ggplot2::theme_minimal(base_size=10) + ggplot2::theme(legend.position='none')
save_figure('09_er-sensitivity',fig,8,5)

points <- data.frame(label=c('Naive association','X2 Logistic AIPW','Population OR','Complier-standardized OR','IV LATE'),
 estimate=c(naive,obs,contrast$population,contrast$primary,iv$wald))
intervals <- data.frame(label=c('Manski ATE bounds','IV ATE bounds','Heterogeneity bounds (kappa = 0.20)'),
 lower=c(manski$lower,bounds$lower,selected$lower),upper=c(manski$upper,bounds$upper,selected$upper))
order <- c(rev(intervals$label),rev(points$label))
points$label <- factor(points$label,levels=order); intervals$label <- factor(intervals$label,levels=order)
fig <- ggplot2::ggplot() + ggplot2::geom_vline(xintercept=0,color='grey60') +
 ggplot2::geom_errorbar(data=intervals,ggplot2::aes(y=label,xmin=lower*100,xmax=upper*100,color='Identification interval'),width=.15,linewidth=.8) +
 ggplot2::geom_point(data=points,ggplot2::aes(x=estimate*100,y=label,color='Point estimate'),size=2.8) +
 ggplot2::labs(title='Medical debt: identification results',subtitle='Population ATE bounds and point estimates use distinct assumptions and estimands',
 x='Risk difference (percentage points)',y=NULL,color=NULL,caption='Identification intervals are not confidence intervals.') +
 ggplot2::theme_minimal(base_size=10) + ggplot2::theme(legend.position='bottom')
save_figure('09_integrated-identification',fig,8,5)
print(contrast); print(gap); print(thresholds); print(alternative)
