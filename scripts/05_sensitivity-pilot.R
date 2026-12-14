source("scripts/observational-functions.R")
source("scripts/diagnostic-functions.R")
source("scripts/sensitivity-functions.R")
config <- yaml::read_yaml("configs/analysis.yml")
raw <- as.data.frame(readRDS("data/processed/01_candidate-first-year.rds"))
p <- readRDS("data/processed/03_observational-diagnostics.rds")$medical_debt_X2
idx <- match(p$person_id, raw$person_id)
if (anyNA(idx) || anyDuplicated(p$person_id) || anyDuplicated(raw$person_id)) stop("Invalid person_id merge")
d <- cbind(p, raw[idx, setdiff(names(raw), names(p)), drop = FALSE])
d$age_decade <- (config$reference_year - d$birthyear_list) / 10
d$log1p_snap_amount <- log1p(d$snap_tot_hh_presurvey12m); d$log1p_tanf_amount <- log1p(d$tanf_tot_hh_presurvey12m)
x0 <- unlist(config$covariate_sets$X0); x1 <- c(x0, unlist(config$covariate_sets$X1)[-1]); x2 <- c(x1, unlist(config$covariate_sets$X2)[-1])
f <- as.formula(paste("D ~", paste(x2, collapse = " + ")))
fy <- as.formula(paste("y ~", paste(x2, collapse = " + ")))
scenarios <- data.frame(epsilon0 = c(1, .8, 1.25, 1.25, .8), epsilon1 = c(1, 1.25, .8, 1.25, .8))
set.seed(20261214)
res <- list()
for (i in 1:5) {
  b <- household_draw(d); b$q <- b$survey_weight / mean(b$survey_weight)
  start <- proc.time()[["elapsed"]]
  row <- tryCatch({
    ps <- glm(f, data = b, weights = q, family = quasibinomial())
    f0 <- glm(fy, data = b[b$D == 0, ], weights = q, family = quasibinomial())
    f1 <- glm(fy, data = b[b$D == 1, ], weights = q, family = quasibinomial())
    if (!all(c(ps$converged, f0$converged, f1$converged)) || any(c(ps$boundary, f0$boundary, f1$boundary))) stop("Nuisance model did not converge")
    e <- predict(ps, type = "response"); m0 <- predict(f0, newdata = b, type = "response"); m1 <- predict(f1, newdata = b, type = "response")
    out <- do.call(rbind, lapply(seq_len(nrow(scenarios)), function(j)
      sensitivity_estimate(m0, m1, e, b$q, scenarios$epsilon0[j], scenarios$epsilon1[j])))
    out$status <- "ok"; out$message <- ""; out
  }, error = function(e) data.frame(scenarios, feasible = NA, invalid_n = NA, invalid_weight_share = NA,
                                   mu0 = NA, mu1 = NA, ate = NA, status = "failed", message = conditionMessage(e)))
  row$replicate <- i; row$elapsed_seconds <- proc.time()[["elapsed"]] - start
  res[[i]] <- row
}
write.csv(do.call(rbind, res), "results/tables/05_sensitivity-bootstrap-pilot.csv", row.names = FALSE)
