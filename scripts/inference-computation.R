source('scripts/bootstrap-functions.R')
source('scripts/observational-functions.R')
source('scripts/diagnostic-functions.R')
source('scripts/sensitivity-functions.R')
source('scripts/iv-functions.R')
source('scripts/partial-identification-functions.R')
source('scripts/extension-functions.R')

# Form a common household frame while preserving outcome-specific samples.
inference_frame <- function() {
  raw <- as.data.frame(readRDS('data/processed/01_candidate-first-year.rds'))
  pred <- readRDS('data/processed/03_observational-diagnostics.rds')
  config <- yaml::read_yaml('configs/analysis.yml')
  outcomes <- c(medical_debt=config$primary_outcome,borrowing=config$secondary_outcomes[[1]],primary_care_utilization=config$secondary_outcomes[[2]])
  ids <- unique(unlist(lapply(names(outcomes),function(o) pred[[paste0(o,'_X2')]]$person_id)))
  if (anyDuplicated(raw$person_id) || anyNA(match(ids,raw$person_id))) stop('Invalid candidate person identifiers')
  d <- raw[match(ids,raw$person_id),]
  d$S <- d$numhh_list; d$Z <- d$treatment; d$D <- d[[config$treatment]]; d$survey_weight <- d[[config$survey_weight]]
  d$age_decade <- (config$reference_year-d$birthyear_list)/10
  d$log1p_snap_amount <- log1p(d$snap_tot_hh_presurvey12m); d$log1p_tanf_amount <- log1p(d$tanf_tot_hh_presurvey12m)
  for (o in names(outcomes)) {
    p <- pred[[paste0(o,'_X2')]]
    if (anyDuplicated(p$person_id)) stop('Duplicate outcome sample IDs')
    j <- match(p$person_id,d$person_id)
    if (any(d[[outcomes[[o]]]][j] != p$y) || any(d$D[j] != p$D) || any(d$survey_weight[j] != p$survey_weight)) stop('Frozen sample mismatch')
    d[[paste0('sample_',o)]] <- d$person_id %in% p$person_id
  }
  h <- unique(d[c('household_id','S','Z')]); if (anyDuplicated(h$household_id)) stop('Household design inconsistency')
  x0 <- unlist(config$covariate_sets$X0); x1 <- c(x0,unlist(config$covariate_sets$X1)[-1]); x2 <- c(x1,unlist(config$covariate_sets$X2)[-1])
  list(data=d,outcomes=outcomes,terms=list(X0=x0,X1=x1,X2=x2),households=h)
}

# Each row is a separately valid or failed statistic, sharing the replicate ID.
inference_replicate <- function(frame, stream, replicate_id, identity = FALSE) {
  old_kind <- RNGkind(); had_seed <- exists('.Random.seed', envir=.GlobalEnv, inherits=FALSE)
  if (had_seed) old_seed <- get('.Random.seed', envir=.GlobalEnv)
  on.exit({
    do.call(RNGkind,as.list(old_kind))
    if (had_seed) assign('.Random.seed',old_seed,envir=.GlobalEnv)
    else if (exists('.Random.seed',envir=.GlobalEnv,inherits=FALSE)) rm('.Random.seed',envir=.GlobalEnv)
  },add=TRUE)
  RNGkind("L'Ecuyer-CMRG")
  start <- proc.time()[['elapsed']]

  # The identity draw checks the pipeline against the original point estimates.
  if (identity) {
    d <- frame$data
    d$bootstrap_household_id <- match(d$household_id,unique(d$household_id))
  } else d <- stratified_household_draw(frame$data,stream)

  # Use a separate deterministic substream for any model fitting randomness.
  assign('.Random.seed',parallel::nextRNGSubStream(stream),envir=.GlobalEnv)
  results <- list(); warnings <- character(); nfits <- 0L
  rss <- if (requireNamespace('ps',quietly=TRUE)) as.numeric(ps::ps_memory_info()[['rss']]) else NA_real_
  add <- function(outcome,target,spec,estimator,metric,value=NA_real_,status='ok',reason='') {
    if (length(value)!=1 || !is.finite(value)) { value <- NA_real_; if (status=='ok') {status <- 'failed'; reason <- 'nonfinite estimate'} }
    results[[length(results)+1L]] <<- data.frame(replicate=replicate_id,outcome=outcome,target=target,spec=spec,
      estimator=estimator,metric=metric,value=value,status=status,reason=reason,stringsAsFactors=FALSE)
  }
  capture <- function(expr) tryCatch(withCallingHandlers(expr,warning=function(w) {warnings <<- c(warnings,conditionMessage(w)); invokeRestart('muffleWarning')}),error=function(e) e)

  # Reuse the same household draw across outcomes and estimators.
  for (o in names(frame$outcomes)) {
    v <- d[d[[paste0('sample_',o)]],]; v$y <- as.numeric(v[[frame$outcomes[[o]]]]); v$Y <- v$y
    v$D <- as.numeric(v$D); v$q <- v$survey_weight; v$household_id <- v$bootstrap_household_id
    iv_full <- NULL; aipw <- NA_real_; m0x <- m1x <- NULL

    # Recompute standardized IV moments, principal strata, and bounds per target.
    for (target in c('full','size_1_2')) {
      z <- if (target=='full') v else v[v$S %in% 1:2,]
      iv <- capture(standardized_iv(z))
      if (inherits(iv,'error')) {
        for (metric in c('reduced_form','first_stage','wald')) add(o,target,'design','standardized_iv',metric,status='failed',reason=conditionMessage(iv))
        next
      }
      if (target=='full') iv_full <- iv
      for (metric in c('reduced_form','first_stage','wald')) {
        value <- iv$summary[[metric]]; valid <- iv$summary$first_stage > 1e-8
        status <- if (valid || metric=='reduced_form') 'ok' else if (metric=='first_stage') 'nonpositive_first_stage' else 'invalid_denominator'
        add(o,target,'design','standardized_iv',metric,value,status,if (status=='ok') '' else 'nonpositive or near-zero first stage')
      }
      ps <- principal_summary(iv$joint); b <- iv_bounds(iv$joint); mb <- manski_bounds(z$D,z$Y,z$q)
      identity_error <- max(abs(c(ps$checks$first_stage_treated_sum-ps$checks$first_stage,
        ps$checks$first_stage_untreated_sum-ps$checks$first_stage,
        ps$checks$reconstructed_DY_z1-ps$checks$observed_DY_z1,
        ps$checks$reconstructed_notD_Y_z0-ps$checks$observed_notD_Y_z0)),na.rm=TRUE)
      add(o,target,'design','diagnostic','mixture_max_error',identity_error,
          if (identity_error<1e-8) 'ok' else 'identity_failure')
      if (is.finite(ps$checks$wald) && is.finite(ps$checks$complier_effect))
        add(o,target,'design','diagnostic','wald_identity_error',ps$checks$complier_effect-ps$checks$wald)
      add(o,target,'design','principal','complier_effect',iv$summary$wald,
          if (iv$summary$first_stage>1e-8) 'ok' else 'invalid_denominator')
      for (type in seq_len(nrow(ps$proportions))) add(o,target,'design','principal',paste0('proportion_',ps$proportions$type[type]),ps$proportions$proportion[type],ps$proportions$status[type])
      for (i in seq_len(nrow(ps$means))) add(o,target,'design','principal',ps$means$quantity[i],ps$means$mean[i],ps$means$status[i])
      for (i in seq_len(nrow(ps$inequalities))) add(o,target,'design','inequality',ps$inequalities$quantity[i],ps$inequalities$slack[i],ps$inequalities$status[i])
      for (metric in c('lower','upper')) {
        add(o,target,'design','iv_bounds',metric,b[[metric]],'ok',b$status)
        add(o,target,'design','manski_bounds',metric,mb[[metric]])
      }
      cond <- vapply(unique(iv$cells$stratum),function(s) iv_bounds(iv$cells[iv$cells$stratum==s,])$feasible,logical(1))
      add(o,target,'design','diagnostic','conditional_feasible',as.numeric(all(cond)))
    }

    # Refit each nuisance model once per outcome and specification.
    for (spec in names(frame$terms)) {
      terms <- paste(frame$terms[[spec]],collapse=' + ')
      fit <- capture(fit_diagnostic_models(v,terms)); nfits <- nfits+1L
      if (requireNamespace('ps',quietly=TRUE)) rss <- max(rss,as.numeric(ps::ps_memory_info()[['rss']]),na.rm=TRUE)
      if (inherits(fit,'error')) {
        naive <- capture(potential_means(v$y,v$D,v$survey_weight,'naive'))
        if (!inherits(naive,'error')) for (metric in c('ate','mu0','mu1'))
          add(o,'full',spec,'naive',metric,if(metric=='ate') naive$estimate else naive[[metric]])
        ols <- capture(fixest::feols(as.formula(paste('y ~ D +',terms)),data=v,weights=~survey_weight,notes=FALSE))
        if (!inherits(ols,'error')) {
          d0 <- d1 <- v; d0$D <- 0; d1$D <- 1
          means <- capture(c(mu0=weighted.mean(predict(ols,newdata=d0),v$survey_weight),mu1=weighted.mean(predict(ols,newdata=d1),v$survey_weight)))
          if (!inherits(means,'error')) {
            add(o,'full',spec,'additive_ols','mu0',unname(means['mu0'])); add(o,'full',spec,'additive_ols','mu1',unname(means['mu1']))
            add(o,'full',spec,'additive_ols','ate',unname(means['mu1']-means['mu0']))
          }
        }
        for (method in c('outcome_regression','logistic_ht','logistic_hajek','cbps_exact_hajek','cbps_over_hajek','logistic_aipw','cbps_aipw'))
          add(o,'full',spec,method,'ate',status='failed',reason=conditionMessage(fit))
        next
      }
      for (nm in names(fit$status)) {
        why <- unname(fit$message[nm]); if (is.na(why) || (!fit$status[nm] && !nzchar(why))) why <- 'nonconvergence or boundary fit'
        add(o,'full',spec,'nuisance',nm,as.numeric(fit$status[nm]),if (fit$status[nm]) 'ok' else 'failed',why)
      }
      est <- capture(restricted_estimates(v,fit,terms,return_predictions=TRUE))
      if (inherits(est,'error')) {
        add(o,'full',spec,'model_block','ate',status='failed',reason=conditionMessage(est)); next
      }
      for (i in seq_len(nrow(est))) for (metric in c('ate','mu0','mu1'))
        add(o,'full',spec,est$estimator[i],metric,est[[metric]][i],est$status[i],est$note[i])
      if (spec!='X2') next
      rr_methods <- c('logistic_aipw','cbps_aipw')
      for (method in rr_methods) {
        a <- est[est$estimator==method,]; rr <- e_value(a$mu0,a$mu1)
        add(o,'full',spec,method,'rr',unname(rr['rr']),if (is.finite(rr['rr'])) 'ok' else 'invalid_risk','RR requires valid positive potential outcome means')
      }
      nuisance <- attr(est,'nuisance_predictions')
      m0x <- nuisance$m0; m1x <- nuisance$m1
      a <- est[est$estimator=='logistic_aipw',]; if (nrow(a) && a$status=='ok') aipw <- a$ate
      if (o=='medical_debt' && !is.null(m0x)) for (model in c('logistic','cbps_exact')) {
        e <- nuisance$scores[[model]]
        if (!fit$status[model] || is.null(e) || any(!is.finite(e) | e<=0 | e>=1)) {
          for (eps in c('1_1','0.8_1.25','1.25_0.8','1.25_1.25','0.8_0.8')) for (kind in c('plugin','dr'))
            add(o,'full','X2',paste0(kind,'_',model),eps,status='failed',reason='propensity fit failed')
          next
        }
        scenarios <- data.frame(e0=c(1,.8,1.25,1.25,.8),e1=c(1,1.25,.8,1.25,.8))
        for (i in seq_len(nrow(scenarios))) for (kind in c('plugin','dr')) {
          a <- if (kind=='plugin') sensitivity_estimate(m0x,m1x,e,v$q,scenarios$e0[i],scenarios$e1[i]) else
            dr_sensitivity_estimate(v$y,v$D,m0x,m1x,e,v$q,scenarios$e0[i],scenarios$e1[i])
          status <- if (!a$feasible) 'counterfactual_infeasible' else if (kind=='dr' && !isTRUE(a$means_in_range)) 'dr_mean_out_of_range' else 'ok'
          add(o,'full','X2',paste0(kind,'_',model),paste(scenarios$e0[i],scenarios$e1[i],sep='_'),a$ate,status)
        }
      }
    }
    if (!is.null(iv_full)) {
      iv <- iv_full$summary; pc <- iv$first_stage
      if (is.finite(aipw) && pc>1e-8) {
        add(o,'full','X2','paired','aipw_minus_iv',aipw-iv$wald)
        b <- iv_bounds(iv_full$joint)
        add(o,'full','X2','gap','bias_lower',aipw-b$upper); add(o,'full','X2','gap','bias_upper',aipw-b$lower)
        add(o,'full','X2','gap','estimand_lower',b$lower-iv$wald); add(o,'full','X2','gap','estimand_upper',b$upper-iv$wald)
      }
      if (o=='medical_debt') {
        alt <- v; alt$D <- as.numeric(v$ohp_std_ever_firstn_30sep2009)
        a <- capture(standardized_iv(alt))
        if (!inherits(a,'error')) {
          add(o,'full','design','ohp_standard','first_stage',a$summary$first_stage)
          add(o,'full','design','ohp_standard','wald',a$summary$wald,if (a$summary$first_stage>1e-8) 'ok' else 'invalid_denominator')
          if (a$summary$first_stage>1e-8 && pc>1e-8) add(o,'full','design','paired','ohp_minus_medicaid',a$summary$wald-iv$wald)
        } else add(o,'full','design','ohp_standard','wald',status='failed',reason=conditionMessage(a))
        if (pc > 1e-8) {
          add(o,'full','X2','er','gamma_zero',iv$reduced_form)
          if (is.finite(aipw)) add(o,'full','X2','er','gamma_aipw',iv$reduced_form-pc*aipw)
          if (!is.null(m0x)) {
            c <- capture(complier_contrasts(v,m1x-m0x,pc))
            if (!inherits(c,'error')) {
              for (metric in c('population','primary','alternative','difference')) add(o,'full','X2','complier_or',metric,c[[metric]])
              add(o,'full','X2','complier_or','composition_primary',c$population-c$primary)
              add(o,'full','X2','complier_or','composition_alternative',c$population-c$alternative)
              add(o,'full','X2','complier_or','remaining',c$primary-iv$wald)
              denom <- c$population-iv$wald
              for (item in c('primary','alternative')) {
                value <- if (abs(denom)>1e-8) (c$population-c[[item]])/denom else NA_real_
                small <- abs(denom)<.01
                add(o,'full','X2','complier_or',paste0('composition_share_',item),value,
                    if (small) 'near_zero_gap' else 'ok',if (small) 'absolute OR-IV gap below 0.01 risk difference' else '')
              }
              add(o,'full','X2','er','gamma_complier_or',iv$reduced_form-pc*c$primary)
              for (gamma in c(-.04,0,.04)) add(o,'full','X2','er',paste0('effect_',gamma),er_sensitivity(iv$reduced_form,pc,gamma)$effect)
            }
          }
          features <- list(age=2008-v$birthyear_list,female=v$female_list,size_1=as.numeric(v$S==1),size_2=as.numeric(v$S==2),size_3=as.numeric(v$S==3),snap_participation=v$snap_ever_presurvey12m,snap_amount=v$snap_tot_hh_presurvey12m,tanf_participation=v$tanf_ever_presurvey12m,tanf_amount=v$tanf_tot_hh_presurvey12m)
          mass <- setNames(principal_summary(iv_full$joint)$proportions$proportion,c('always','complier','never'))
          for (name in names(features)) {
            m <- profile_feature(v,features[[name]]); c1 <- unname((m['d1']-m['d0'])/pc); c2 <- unname((m['u0']-m['u1'])/pc)
            never <- if (mass['never']>1e-8) unname(m['u1']/mass['never']) else NA_real_
            always <- if (mass['always']>1e-8) unname(m['d0']/mass['always']) else NA_real_
            binary <- name %in% c('female','size_1','size_2','size_3','snap_participation','tanf_participation')
            profile_status <- function(x) if (!is.finite(x)) 'zero_mass' else if (x<0 || (binary && x>1)) 'invalid_feature_mean' else 'ok'
            add(o,'full','design','profile',paste0(name,'_always'),always,profile_status(always))
            add(o,'full','design','profile',paste0(name,'_complier_alternative'),c2,profile_status(c2))
            add(o,'full','design','profile',paste0(name,'_complier'),c1,profile_status(c1))
            add(o,'full','design','profile',paste0(name,'_target'),unname(m['target']))
            add(o,'full','design','profile',paste0(name,'_never'),never,profile_status(never))
            add(o,'full','design','profile',paste0(name,'_complier_minus_target'),c1-unname(m['target']))
            add(o,'full','design','profile',paste0(name,'_complier_minus_never'),c1-never)
            add(o,'full','design','profile',paste0(name,'_expression_difference'),c1-c2)
          }
        }
      }
    }
  }
  list(replicate=replicate_id,statistics=do.call(rbind,results),elapsed=proc.time()[['elapsed']]-start,
       warnings=unique(warnings),nuisance_blocks=nfits,rss_max_observed=rss,people=nrow(d),households=length(unique(d$bootstrap_household_id)))
}
