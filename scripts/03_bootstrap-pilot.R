source("scripts/observational-functions.R")
source("scripts/diagnostic-functions.R")
config <- yaml::read_yaml("configs/analysis.yml")
raw <- as.data.frame(readRDS("data/processed/01_candidate-first-year.rds"))
p <- readRDS("data/processed/03_observational-diagnostics.rds")$medical_debt_X2
indices <- match(p$person_id, raw$person_id)
if (anyNA(indices) || anyDuplicated(p$person_id) || anyDuplicated(raw$person_id)) stop("Invalid person_id merge")
d <- cbind(p, raw[indices, setdiff(names(raw), names(p)), drop = FALSE])
d$age_decade <- (config$reference_year - d$birthyear_list) / 10
d$log1p_snap_amount <- log1p(d$snap_tot_hh_presurvey12m)
d$log1p_tanf_amount <- log1p(d$tanf_tot_hh_presurvey12m)
x0 <- unlist(config$covariate_sets$X0)
x1 <- c(x0, unlist(config$covariate_sets$X1)[-1])
x2 <- c(x1, unlist(config$covariate_sets$X2)[-1])
terms <- paste(x2, collapse = " + ")
set.seed(20261214)
results <- estimates <- list()
for (i in seq_len(5)) {
  sample <- household_draw(d)
  warnings <- character()
  start <- proc.time()[["elapsed"]]
  fit <- withCallingHandlers(fit_diagnostic_models(sample, terms), warning = function(w) {
    warnings <<- c(warnings, conditionMessage(w)); invokeRestart("muffleWarning")
  })
  seconds <- proc.time()[["elapsed"]] - start
  relevant <- sample$numhh_list == 3 & sample$treatment == 0
  results[[i]] <- data.frame(replicate = i, seed = 20261214, households_drawn = length(unique(sample$bootstrap_household_id)),
    distinct_source_households = length(unique(sample$household_id)), people = nrow(sample),
    size3_lottery_control_households = length(unique(sample$bootstrap_household_id[relevant])),
    elapsed_seconds = seconds, logistic = fit$status["logistic"], outcome0 = fit$status["outcome0"],
    outcome1 = fit$status["outcome1"], cbps_exact = fit$status["cbps_exact"], cbps_over = fit$status["cbps_over"],
    failures = paste(paste(names(fit$message)[nzchar(fit$message)], fit$message[nzchar(fit$message)], sep = ": "), collapse = "; "),
    warnings = paste(unique(warnings), collapse = "; "), row.names = NULL)
  est <- restricted_estimates(sample, fit, terms)
  est$replicate <- i
  estimates[[i]] <- est
  cat("Bootstrap pilot", i, "elapsed", round(seconds, 1), "seconds\n")
}
write.csv(do.call(rbind, results), "results/tables/03_bootstrap-pilot.csv", row.names = FALSE)
write.csv(do.call(rbind, estimates), "results/tables/03_bootstrap-pilot-estimates.csv", row.names = FALSE)
