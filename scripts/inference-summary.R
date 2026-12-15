# Use the confidence limit nearest the null when reporting an E-value.
confidence_limit_evalue <- function(lower, upper) {
  if (!is.finite(lower) || !is.finite(upper) || lower <= 0 || lower > upper) return(NA_real_)
  if (lower <= 1 && upper >= 1) return(1)
  r <- if (upper < 1) 1/upper else lower
  r + sqrt(r*(r-1))
}

# Test each inequality against its zero boundary using a one-sided normal approximation.
inequality_pvalue <- function(estimate, se) {
  ifelse(is.finite(estimate) & is.finite(se) & se > 0, pnorm(estimate/se), NA_real_)
}

# Construct a Bonferroni outer region for the two identification-bound endpoints.
outer_region <- function(lower, upper, lower_se, upper_se) {
  data.frame(lower=lower-qnorm(.975)*lower_se, upper=upper+qnorm(.975)*upper_se)
}

# Diagnostic bootstrap summaries remain available even when formal inference is withheld.
apply_inference_eligibility <- function(tab, completed, requested) {
  sensitivity <- tab$estimator %in% c('plugin_logistic','plugin_cbps_exact','dr_logistic','dr_cbps_exact')
  reason <- rep('eligible', nrow(tab))
  reason[!is.finite(tab$point)] <- 'original_point_unavailable'
  reason[tab$estimator=='complier_or' & tab$metric %in% c('composition_share_primary','composition_share_alternative')] <- 'ratio_nonregular_exploratory'
  reason[sensitivity & !tab$original_sensitivity_feasible] <- 'original_sensitivity_infeasible'
  reason[sensitivity & (tab$invalid > 0 | tab$n_dr_out_of_range > 0)] <- 'sensitivity_exploratory_conditional_or_out_of_range'
  reason[tab$valid < 100] <- 'insufficient_replicates'
  reason[tab$attempted > 0 & tab$valid / tab$attempted < .95] <- 'failure_rate_over_5pct'
  if (completed < requested) reason[] <- 'incomplete_run'
  reason[tab$estimator=='diagnostic'] <- 'descriptive_diagnostic'
  tab$inference_eligible <- reason == 'eligible'
  tab$eligibility_reason <- reason
  for (name in c('se','percentile_low','percentile_high','normal_low','normal_high')) {
    tab[[paste0('diagnostic_',name)]] <- tab[[name]]
    tab[[name]][!tab$inference_eligible] <- NA_real_
  }
  tab$inference[!tab$inference_eligible] <- 'bootstrap_diagnostic_only'
  tab$inference[tab$estimator=='diagnostic'] <- 'descriptive_diagnostic'
  tab
}

# Original estimates are read from the audited M0-M8 tables, never replaced by bootstrap means.
inference_points <- function() {
  rows <- list()
  add <- function(o,t,s,e,m,v) rows[[length(rows)+1L]] <<- data.frame(outcome=o,target=t,spec=s,estimator=e,metric=m,point=as.numeric(v))
  a <- read.csv('results/tables/03_observational-estimates.csv')
  for (i in seq_len(nrow(a))) for (m in c('ate','mu0','mu1')) add(a$outcome[i],'full',a$specification[i],a$estimator[i],m,a[[m]][i])
  a <- read.csv('results/tables/06_standardized-iv.csv')
  for (i in seq_len(nrow(a))) {
    for (m in c('reduced_form','first_stage','wald')) add(a$outcome[i],a$target[i],'design','standardized_iv',m,a[[m]][i])
    add(a$outcome[i],a$target[i],'design','principal','complier_effect',a$wald[i])
  }
  a <- read.csv('results/tables/07_compliance-proportions.csv'); a <- a[a$scope=='standardized',]
  for (i in seq_len(nrow(a))) add(a$outcome[i],a$target[i],'design','principal',paste0('proportion_',a$type[i]),a$proportion[i])
  a <- read.csv('results/tables/07_principal-outcome-means.csv'); a <- a[a$scope=='standardized',]
  for (i in seq_len(nrow(a))) add(a$outcome[i],a$target[i],'design','principal',a$quantity[i],a$mean[i])
  a <- read.csv('results/tables/07_iv-inequalities.csv'); a <- a[a$scope=='standardized',]
  for (i in seq_len(nrow(a))) add(a$outcome[i],a$target[i],'design','inequality',a$quantity[i],a$slack[i])
  for (kind in c('iv','manski')) {
    a <- read.csv(paste0('results/tables/08_',kind,'-bounds.csv'))
    for (i in seq_len(nrow(a))) for (m in c('lower','upper')) add(a$outcome[i],a$target[i],'design',paste0(kind,'_bounds'),m,a[[m]][i])
  }
  a <- read.csv('results/tables/05_e-values.csv')
  for (i in seq_len(nrow(a))) add(a$outcome[i],'full','X2',a$estimator[i],'rr',a$rr[i])
  a <- read.csv('results/tables/05_sensitivity-estimator-comparison.csv')
  for (i in seq_len(nrow(a))) add('medical_debt','full','X2',paste0(if (a$estimator[i]=='plug_in') 'plugin' else 'dr','_',a$model[i]),paste(a$epsilon0[i],a$epsilon1[i],sep='_'),a$ate[i])
  a <- read.csv('results/tables/09_complier-standardized-or.csv')
  mapping <- c(population='population',primary='primary',alternative='alternative',difference='difference',composition_primary='composition',composition_alternative='alternative_composition',composition_share_primary='composition_share',composition_share_alternative='alternative_composition_share',remaining='remaining')
  for (m in names(mapping)) add('medical_debt','full','X2','complier_or',m,a[[mapping[[m]]]])
  a <- read.csv('results/tables/09_er-thresholds.csv')
  for (i in seq_len(nrow(a))) add('medical_debt','full','X2','er',c(zero_effect='gamma_zero',observational_aipw='gamma_aipw',complier_standardized_or='gamma_complier_or')[[a$comparison[i]]],a$gamma[i])
  a <- read.csv('results/tables/09_er-sensitivity.csv'); a <- a[round(a$gamma,3) %in% c(-.04,0,.04),]
  for (i in seq_len(nrow(a))) add('medical_debt','full','X2','er',paste0('effect_',round(a$gamma[i],2)),a$effect[i])
  a <- read.csv('results/tables/09_alternative-treatment.csv'); a <- a[a$treatment=='ohp_standard',]
  for (m in c('first_stage','wald')) add('medical_debt','full','design','ohp_standard',m,a[[m]])
  a <- read.csv('results/tables/09_ate-late-gap.csv'); a <- a[a$scenario=='IV unrestricted',]
  for (m in c('bias_lower','bias_upper','estimand_lower','estimand_upper')) add('medical_debt','full','X2','gap',m,a[[m]])
  a <- read.csv('results/tables/08_estimand-comparison.csv')
  for (i in seq_len(nrow(a))) {
    add(a$outcome[i],'full','X2','paired','aipw_minus_iv',a$observational_aipw[i]-a$late[i])
    if (a$outcome[i]!='medical_debt') {
      add(a$outcome[i],'full','X2','gap','bias_lower',a$observational_aipw[i]-a$iv_upper[i])
      add(a$outcome[i],'full','X2','gap','bias_upper',a$observational_aipw[i]-a$iv_lower[i])
      add(a$outcome[i],'full','X2','gap','estimand_lower',a$iv_lower[i]-a$late[i])
      add(a$outcome[i],'full','X2','gap','estimand_upper',a$iv_upper[i]-a$late[i])
    }
  }
  alt <- read.csv('results/tables/09_alternative-treatment.csv')
  add('medical_debt','full','design','paired','ohp_minus_medicaid',alt$wald[alt$treatment=='ohp_standard']-alt$wald[alt$treatment=='any_medicaid'])
  checks <- read.csv('results/tables/08_iv-bounds.csv')
  for (i in seq_len(nrow(checks))) add(checks$outcome[i],checks$target[i],'design','diagnostic','conditional_feasible',as.numeric(checks$conditional_status[i]=='all_strata_feasible'))
  a <- read.csv('results/tables/07_baseline-profiles.csv'); a <- a[a$target=='full',]
  for (feature in unique(a$feature)) {
    z <- a[a$feature==feature,]; c1 <- z$mean[z$type=='complier']; c2 <- z$mean[z$type=='complier_alternative']; never <- z$mean[z$type=='never']; target <- z$target_mean[1]
    for (m in c('always','complier_alternative','complier','target','never','complier_minus_target','complier_minus_never','expression_difference')) {
      v <- switch(m,always=z$mean[z$type=='always'],complier_alternative=c2,complier=c1,target=target,never=never,complier_minus_target=c1-target,complier_minus_never=c1-never,expression_difference=c1-c2)
      add('medical_debt','full','design','profile',paste0(feature,'_',m),v)
    }
  }
  do.call(rbind,rows)
}

# Summarize saved draws without refitting nuisance models.
summarize_inference <- function(path,B) {
  checkpoints <- list.files(file.path(path,'checkpoints'),pattern='^replicate-[0-9]+[.]rds$',full.names=TRUE)
  if (!length(checkpoints)) stop('No completed checkpoints')
  records <- lapply(checkpoints,readRDS)
  ids <- vapply(records,function(r) r$replicate,0L)
  if (anyDuplicated(ids)) stop('Duplicate replicate IDs')
  records <- records[ids<=B]; if (!length(records)) stop('No checkpoints in requested range')
  fatal <- vapply(records,function(r) !is.null(r$fatal),logical(1))
  dat <- do.call(rbind,lapply(records[!fatal],`[[`,'statistics'))
  key <- c('outcome','target','spec','estimator','metric')
  points <- inference_points(); if (anyDuplicated(points[key])) stop('Duplicate point estimate key')

  # Preserve attempted and valid counts separately for each statistic.
  groups <- split(seq_len(nrow(dat)),interaction(dat[key],drop=TRUE,lex.order=TRUE))
  summaries <- lapply(groups,function(ix) {
    x <- dat[ix,]; finite <- is.finite(x$value) & !x$status %in% c('failed','invalid_denominator','negative_mass','zero_mass','invalid_risk','counterfactual_infeasible','near_zero_gap'); v <- x$value[finite]
    matched <- rep(TRUE,nrow(points)); for (k in key) matched <- matched & points[[k]]==x[[k]][1]
    point <- if (sum(matched)==1) points$point[matched] else NA_real_
    se <- if(length(v)>1) sd(v) else NA_real_; ci <- if(length(v)>1) quantile(v,c(.025,.975),names=FALSE) else c(NA_real_,NA_real_)
    data.frame(x[1,key],point=point,bootstrap_mean=if(length(v))mean(v) else NA_real_,
      bias=if(length(v))mean(v)-point else NA_real_,se=se,percentile_low=ci[1],percentile_high=ci[2],
      normal_low=point-qnorm(.975)*se,normal_high=point+qnorm(.975)*se,
      attempted=length(records),valid=length(v),invalid=length(records)-length(v),
      n_counterfactual_infeasible=sum(x$status=='counterfactual_infeasible'),
      n_dr_out_of_range=sum(x$status=='dr_mean_out_of_range'),
      status=if(length(v)<100) 'insufficient_replicates' else if(length(v)/length(records)<.95) 'failure_rate_over_5pct' else 'ok',
      inference='stratified_household_bootstrap_percentile', stringsAsFactors=FALSE)
  })
  tab <- do.call(rbind,summaries); rownames(tab)<-NULL
  key_string <- function(x) do.call(paste,c(x[key],sep='\034'))
  missing <- points[!key_string(points) %in% key_string(tab),]
  if (nrow(missing)) {
    extra <- missing[key]; extra$point <- missing$point
    for(nm in c('bootstrap_mean','bias','se','percentile_low','percentile_high','normal_low','normal_high')) extra[[nm]] <- NA_real_
    extra$attempted <- length(records); extra$valid <- 0L; extra$invalid <- length(records)
    extra$n_counterfactual_infeasible <- 0L; extra$n_dr_out_of_range <- 0L
    extra$status <- 'no_valid_replicates'; extra$inference <- 'stratified_household_bootstrap_percentile'
    tab <- rbind(tab,extra[names(tab)])
  }

  # Check original sensitivity feasibility before permitting formal inference.
  tab$original_sensitivity_feasible <- TRUE
  original <- read.csv('results/tables/05_sensitivity-estimator-comparison.csv')
  for (i in seq_len(nrow(original))) {
    est <- paste0(if (original$estimator[i]=='plug_in') 'plugin' else 'dr','_',original$model[i])
    metric <- paste(original$epsilon0[i],original$epsilon1[i],sep='_')
    idx <- tab$estimator==est & tab$metric==metric & tab$outcome=='medical_debt'
    tab$original_sensitivity_feasible[idx] <- isTRUE(original$feasible[i]) &&
      (original$estimator[i]!='dr' || isTRUE(original$means_in_range[i]))
  }
  tab <- apply_inference_eligibility(tab,length(records),B)
  tab$requested <- B; tab$completed <- length(records)
  tab$quantile_rank_mcse <- sqrt(tab$valid * .025 * .975)
  tab$mc_note <- 'Binomial standard deviation of 2.5% quantile rank; not endpoint-scale uncertainty'
  samples <- read.csv('results/tables/06_standardized-iv.csv')
  tab$n <- tab$households <- NA_integer_
  for (i in seq_len(nrow(tab))) {
    a <- samples[samples$outcome==tab$outcome[i] & samples$target==tab$target[i],]
    if(nrow(a)==1) {tab$n[i] <- a$n; tab$households[i] <- a$households}
  }
  if(length(records)<B) tab$status <- paste0('incomplete_run;',tab$status)

  dir.create(file.path(path,'tables'),showWarnings=FALSE)
  dir.create(file.path(path,'figures'),showWarnings=FALSE)

  # Add analytical comparisons and adjust the prespecified test families.
  p_eligible <- (tab$estimator=='logistic_aipw' & tab$spec=='X2' & tab$metric=='ate' & tab$target=='full') |
    (tab$estimator=='standardized_iv' & tab$metric=='wald' & tab$target=='full')
  tab$p_raw <- ifelse(p_eligible & is.finite(tab$se) & tab$se>0 & is.finite(tab$point),2*pnorm(-abs(tab$point/tab$se)),NA_real_)
  tab$analytic_se <- NA_real_
  analytic <- read.csv('results/tables/03_observational-estimates.csv')
  for (i in which(tab$estimator %in% c('naive','additive_ols') & tab$metric=='ate')) {
    a <- analytic[analytic$outcome==tab$outcome[i] & analytic$specification==tab$spec[i] & analytic$estimator==tab$estimator[i],]
    if(nrow(a)==1) tab$analytic_se[i] <- a$se
  }
  analytic_iv <- read.csv('results/tables/06_standardized-iv.csv')
  for (i in which(tab$estimator=='standardized_iv' & tab$metric %in% c('wald','first_stage','reduced_form'))) {
    a <- analytic_iv[analytic_iv$outcome==tab$outcome[i] & analytic_iv$target==tab$target[i],]
    if(nrow(a)==1) tab$analytic_se[i] <- a[[paste0(tab$metric[i],'_se')]]
  }
  tab$p_adjusted <- NA_real_
  for (estimator in c('logistic_aipw','standardized_iv')) {
    family <- tab$outcome %in% c('borrowing','primary_care_utilization') & tab$target=='full' & tab$estimator==estimator &
      tab$metric==(if (estimator=='standardized_iv') 'wald' else 'ate') & tab$spec==(if (estimator=='standardized_iv') 'design' else 'X2')
    tab$p_adjusted[family] <- p.adjust(tab$p_raw[family],method='holm')
  }
  inequality <- tab$estimator=='inequality' & tab$target=='full'
  tab$p_raw[inequality] <- inequality_pvalue(tab$point[inequality],tab$se[inequality])
  tab$p_adjusted[inequality] <- p.adjust(tab$p_raw[inequality],method='holm',n=sum(inequality))
  tab$p_method <- ifelse(inequality,'one-sided boundary normal; Holm across 12 inequalities',ifelse(p_eligible,'two-sided normal approximation; secondary Holm by estimator family','not tested'))
  selected <- list(observational=tab$metric=='ate' & tab$spec %in% c('X0','X1','X2') & tab$estimator %in% c('naive','additive_ols','outcome_regression','logistic_ht','logistic_hajek','cbps_exact_hajek','cbps_over_hajek','logistic_aipw','cbps_aipw'),
    risk_ratio=tab$metric=='rr',sensitivity=tab$estimator %in% c('plugin_logistic','plugin_cbps_exact','dr_logistic','dr_cbps_exact'),
    iv=tab$estimator %in% c('standardized_iv','ohp_standard'),principal=tab$estimator=='principal',profile=tab$estimator=='profile',
    inequality=tab$estimator=='inequality',bounds=tab$estimator %in% c('iv_bounds','manski_bounds'),paired=tab$estimator %in% c('paired','gap','complier_or'),er=tab$estimator=='er')
  for (name in names(selected)) write.csv(tab[selected[[name]],],file.path(path,'tables',paste0('10_',name,'-inference.csv')),row.names=FALSE)
  diagnostic <- aggregate(rep(1,nrow(dat)),dat[c(key,'status','reason')],sum); names(diagnostic)[ncol(diagnostic)] <- 'count'
  write.csv(diagnostic,file.path(path,'tables','10_bootstrap-diagnostics.csv'),row.names=FALSE)
  write.csv(data.frame(replicate=vapply(records,`[[`,0L,'replicate'),elapsed=vapply(records,`[[`,0.0,'elapsed'),
    fatal=vapply(records,function(x) if(is.null(x$fatal)) '' else x$fatal,''),
    rss_max_observed=vapply(records,function(x) if(is.null(x$rss_max_observed)) NA_real_ else x$rss_max_observed,0.0)),file.path(path,'tables','10_replicate-diagnostics.csv'),row.names=FALSE)

  # Form RR E-values and covariance estimates from paired bootstrap results.
  rr <- tab[tab$metric=='rr',]
  rr$point_e_value <- vapply(rr$point,function(x) if(is.finite(x) && x>0) {r<-max(x,1/x);r+sqrt(r*(r-1))} else NA_real_,0.0)
  rr$confidence_limit_e_value <- mapply(confidence_limit_evalue,rr$percentile_low,rr$percentile_high)
  write.csv(rr,file.path(path,'tables','10_risk-ratio-evalues.csv'),row.names=FALSE)
  covariances <- list()
  for (o in unique(dat$outcome)) for (t in c('full','size_1_2')) for (e in c('standardized_iv','manski_bounds','iv_bounds')) {
    x <- dat[dat$outcome==o & dat$target==t & dat$estimator==e,]
    pair <- if(e=='standardized_iv') c('reduced_form','first_stage') else c('lower','upper')
    a <- x[x$metric==pair[1],c('replicate','value')]; b <- x[x$metric==pair[2],c('replicate','value')]
    ab <- merge(a,b,by='replicate'); ab <- ab[is.finite(ab$value.x)&is.finite(ab$value.y),]
    covariances[[length(covariances)+1]] <- data.frame(outcome=o,target=t,estimator=e,n_paired=nrow(ab),covariance=if(nrow(ab)>1)cov(ab$value.x,ab$value.y) else NA_real_)
  }
  for (o in unique(dat$outcome)) {
    a <- dat[dat$outcome==o & dat$target=='full' & dat$spec=='X2' & dat$estimator=='logistic_aipw' & dat$metric=='ate' & dat$status=='ok',c('replicate','value')]
    b <- dat[dat$outcome==o & dat$target=='full' & dat$estimator=='standardized_iv' & dat$metric=='wald' & dat$status=='ok',c('replicate','value')]
    ab <- merge(a,b,by='replicate'); ab <- ab[is.finite(ab$value.x)&is.finite(ab$value.y),]
    covariances[[length(covariances)+1]] <- data.frame(outcome=o,target='full',estimator='aipw_vs_iv',n_paired=nrow(ab),covariance=if(nrow(ab)>1)cov(ab$value.x,ab$value.y) else NA_real_)
  }
  covariance <- do.call(rbind,covariances)
  covariance$inference_eligible <- length(records)==B & covariance$n_paired>=100 & covariance$n_paired/length(records)>=.95
  covariance$note <- 'Raw paired covariance; assess missing draws and Monte Carlo precision'
  write.csv(covariance,file.path(path,'tables','10_paired-covariance.csv'),row.names=FALSE)

  # Keep identification intervals and their outer confidence regions distinct.
  lo <- tab[tab$estimator %in% c('manski_bounds','iv_bounds') & tab$metric=='lower',]
  up <- tab[tab$estimator %in% c('manski_bounds','iv_bounds') & tab$metric=='upper',]
  outer <- merge(lo,up,by=c('outcome','target','spec','estimator'),suffixes=c('_lower','_upper'))
  region <- outer_region(outer$point_lower,outer$point_upper,outer$se_lower,outer$se_upper)
  outer$inference_eligible <- outer$inference_eligible_lower & outer$inference_eligible_upper
  outer$outer_low <- region$lower; outer$outer_high <- region$upper
  outer$outer_method <- 'Bonferroni normal asymptotic; no parameter-space truncation'
  write.csv(outer,file.path(path,'tables','10_partial-identification-outer.csv'),row.names=FALSE)
  write.csv(tab,file.path(path,'tables','10_integrated-inference.csv'),row.names=FALSE)

  # Draw report figures from the same eligibility-filtered results.
  source('scripts/plotting-functions.R')
  plotdir <- file.path(path,'figures')
  plot <- tab[tab$outcome=='medical_debt' & tab$target=='full' & tab$spec=='X2' & tab$metric=='ate' & tab$estimator %in% c('naive','additive_ols','outcome_regression','logistic_hajek','cbps_exact_hajek','cbps_over_hajek','logistic_aipw','cbps_aipw'),]
  fig <- ggplot2::ggplot(plot,ggplot2::aes(y=estimator,x=point*100,xmin=percentile_low*100,xmax=percentile_high*100)) + ggplot2::geom_vline(xintercept=0,color='grey60') + ggplot2::geom_errorbar(width=.15,na.rm=TRUE) + ggplot2::geom_point() + ggplot2::scale_y_discrete(labels=function(x) gsub('_',' ',x)) + ggplot2::labs(title='Medical debt observational estimates',x='Risk difference (percentage points)',y=NULL,caption='Bootstrap percentile intervals; inspect valid replicate counts.') + ggplot2::theme_minimal(base_size=10)
  save_figure('10_observational-inference',fig,8,5,directory=plotdir)
  plot <- tab[tab$estimator=='standardized_iv' & tab$metric=='wald' & tab$target=='full',]
  iv_plot <- rbind(data.frame(outcome=plot$outcome,method='Bootstrap percentile',point=plot$point,low=plot$percentile_low,high=plot$percentile_high),
                   data.frame(outcome=plot$outcome,method='Cluster delta normal',point=plot$point,low=ifelse(plot$inference_eligible,plot$point-qnorm(.975)*plot$analytic_se,NA_real_),high=ifelse(plot$inference_eligible,plot$point+qnorm(.975)*plot$analytic_se,NA_real_)))
  fig <- ggplot2::ggplot(iv_plot,ggplot2::aes(y=outcome,x=point*100,xmin=low*100,xmax=high*100,color=method)) + ggplot2::geom_vline(xintercept=0,color='grey60') + ggplot2::geom_errorbar(width=.15,na.rm=TRUE,position=ggplot2::position_dodge(width=.4)) + ggplot2::geom_point(position=ggplot2::position_dodge(width=.4)) + ggplot2::scale_y_discrete(labels=function(x) gsub('_',' ',x)) + ggplot2::labs(title='Standardized IV: bootstrap and analytical intervals',x='Risk difference (percentage points)',y=NULL,color=NULL) + ggplot2::theme_minimal(base_size=10) + ggplot2::theme(legend.position='bottom')
  save_figure('10_iv-inference',fig,8,5,directory=plotdir)
  plot <- tab[tab$outcome=='medical_debt' & tab$estimator=='principal' & tab$target=='full' & tab$metric %in% c('always_treated','complier_treated','complier_untreated','never_untreated'),]
  fig <- ggplot2::ggplot(plot,ggplot2::aes(y=metric,x=point*100,xmin=percentile_low*100,xmax=percentile_high*100)) + ggplot2::geom_errorbar(width=.15,na.rm=TRUE) + ggplot2::geom_point() + ggplot2::scale_y_discrete(labels=function(x) gsub('_',' ',x)) + ggplot2::labs(title='Principal-stratum outcome means',x='Risk (%)',y=NULL,caption='Bootstrap percentile intervals; estimates depend on IV assumptions.') + ggplot2::theme_minimal(base_size=10)
  save_figure('10_principal-inference',fig,8,5,directory=plotdir)
  plot <- outer[outer$target=='full',]
  fig <- ggplot2::ggplot(plot,ggplot2::aes(y=outcome,color=estimator)) + ggplot2::geom_vline(xintercept=0,color='grey60') + ggplot2::geom_errorbar(ggplot2::aes(xmin=outer_low*100,xmax=outer_high*100),width=.1,linetype='dashed',position=ggplot2::position_dodge(width=.5),na.rm=TRUE) + ggplot2::geom_errorbar(ggplot2::aes(xmin=point_lower*100,xmax=point_upper*100),width=.2,linewidth=.8,position=ggplot2::position_dodge(width=.5)) + ggplot2::scale_y_discrete(labels=function(x) gsub('_',' ',x)) + ggplot2::labs(title='Population ATE bounds and outer confidence regions',x='Risk difference (percentage points)',y=NULL,color=NULL,caption='Solid: estimated identification interval; dashed: Bonferroni outer region.') + ggplot2::theme_minimal(base_size=10) + ggplot2::theme(legend.position='bottom')
  save_figure('10_bounds-inference',fig,8,5,directory=plotdir)
  plot <- tab[tab$outcome=='medical_debt' & tab$estimator=='complier_or' & tab$metric %in% c('population','primary','alternative','composition_primary','composition_alternative','remaining'),]
  fig <- ggplot2::ggplot(plot,ggplot2::aes(y=metric,x=point*100,xmin=percentile_low*100,xmax=percentile_high*100)) + ggplot2::geom_vline(xintercept=0,color='grey60') + ggplot2::geom_errorbar(width=.15,na.rm=TRUE) + ggplot2::geom_point() + ggplot2::scale_y_discrete(labels=function(x) gsub('_',' ',x)) + ggplot2::labs(title='Complier-standardized contrasts and paired differences',x='Risk difference (percentage points)',y=NULL,caption='Model-implied contrasts; bootstrap percentile intervals.') + ggplot2::theme_minimal(base_size=10)
  save_figure('10_complier-inference',fig,8,5,directory=plotdir)
  plot <- tab[tab$estimator=='paired' & tab$metric=='aipw_minus_iv' & tab$target=='full',]
  plot$outcome <- factor(plot$outcome,levels=c('primary_care_utilization','borrowing','medical_debt'),
    labels=c('Primary care utilization','Borrowing / late bills','Medical debt'))
  fig <- ggplot2::ggplot(plot,ggplot2::aes(y=outcome,x=point*100,xmin=percentile_low*100,xmax=percentile_high*100)) +
    ggplot2::geom_vline(xintercept=0,color='grey60') + ggplot2::geom_errorbar(width=.15,na.rm=TRUE) +
    ggplot2::geom_point(size=2) + ggplot2::labs(title='Observational ATE minus IV LATE',
      subtitle='X2 Logistic AIPW and standardized IV use paired household draws',
      x='Difference (percentage points)',y=NULL,caption='95% paired bootstrap percentile intervals. ATE and LATE are different estimands.') +
    ggplot2::theme_minimal(base_size=10)
  save_figure('10_ate-late-gap-inference',fig,8,4.5,directory=plotdir)

  plot <- tab[tab$outcome=='medical_debt' & tab$estimator=='profile' & tab$metric %in% c('snap_participation_complier_minus_target','snap_participation_complier_minus_never','tanf_participation_complier_minus_target','tanf_participation_complier_minus_never'),]
  fig <- ggplot2::ggplot(plot,ggplot2::aes(y=metric,x=point*100,xmin=percentile_low*100,xmax=percentile_high*100)) + ggplot2::geom_vline(xintercept=0,color='grey60') + ggplot2::geom_errorbar(width=.15,na.rm=TRUE) + ggplot2::geom_point() + ggplot2::scale_y_discrete(labels=function(x) gsub('_',' ',x)) + ggplot2::labs(title='Paired baseline profile differences',x='Difference (percentage points)',y=NULL,caption='Bootstrap percentile intervals; IV mixture assumptions apply.') + ggplot2::theme_minimal(base_size=10)
  save_figure('10_profile-inference',fig,8,5,directory=plotdir)
  pts <- tab[tab$outcome=='medical_debt' & tab$target=='full' & ((tab$spec=='X2' & tab$estimator=='logistic_aipw' & tab$metric=='ate') | (tab$estimator=='standardized_iv' & tab$metric=='wald') | (tab$estimator=='complier_or' & tab$metric=='primary')),]
  pts$label <- ifelse(pts$estimator=='standardized_iv','IV LATE',ifelse(pts$estimator=='complier_or','Complier-standardized OR','X2 Logistic AIPW'))
  b <- outer[outer$outcome=='medical_debt' & outer$target=='full',]
  b$label <- ifelse(b$estimator=='iv_bounds','IV ATE bounds','Manski ATE bounds')
  levels <- c('Manski ATE bounds','IV ATE bounds','IV LATE','Complier-standardized OR','X2 Logistic AIPW')
  b$label <- factor(b$label,levels=levels); pts$label <- factor(pts$label,levels=levels)
  fig <- ggplot2::ggplot() + ggplot2::geom_vline(xintercept=0,color='grey60') +
   ggplot2::geom_errorbar(data=b,ggplot2::aes(y=label,xmin=outer_low*100,xmax=outer_high*100,color='Outer region'),width=.1,linetype='dashed',na.rm=TRUE) +
   ggplot2::geom_errorbar(data=b,ggplot2::aes(y=label,xmin=point_lower*100,xmax=point_upper*100,color='Identification interval'),width=.2,linewidth=.8) +
   ggplot2::geom_errorbar(data=pts,ggplot2::aes(y=label,xmin=percentile_low*100,xmax=percentile_high*100,color='Point estimate and CI'),width=.1,na.rm=TRUE) +
   ggplot2::geom_point(data=pts,ggplot2::aes(x=point*100,y=label,color='Point estimate and CI')) +
   ggplot2::labs(title='Medical debt: integrated inference',subtitle='ATE and LATE refer to different estimands',x='Risk difference (percentage points)',y=NULL,color=NULL,caption='Outer region is a Bonferroni normal approximation; intervals on points are bootstrap percentile.') +
   ggplot2::theme_minimal(base_size=10) + ggplot2::theme(legend.position='bottom')
  save_figure('10_integrated-inference',fig,8,5,directory=plotdir)
  tab
}
