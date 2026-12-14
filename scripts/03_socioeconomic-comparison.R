source("scripts/observational-functions.R")
source("scripts/diagnostic-functions.R")
config <- yaml::read_yaml("configs/analysis.yml")
raw <- as.data.frame(readRDS("data/processed/01_candidate-first-year.rds"))
p <- readRDS("data/processed/03_observational-diagnostics.rds")$medical_debt_X2
index <- match(p$person_id, raw$person_id)
if (anyNA(index) || anyDuplicated(p$person_id) || anyDuplicated(raw$person_id)) stop("Invalid person_id merge")
d <- cbind(p, raw[index, setdiff(names(raw), names(p)), drop = FALSE])
d$age_decade <- (config$reference_year - d$birthyear_list) / 10
d$log1p_snap_amount <- log1p(d$snap_tot_hh_presurvey12m)
d$log1p_tanf_amount <- log1p(d$tanf_tot_hh_presurvey12m)
x0 <- unlist(config$covariate_sets$X0)
x1 <- c(x0, unlist(config$covariate_sets$X1)[-1])
specs <- list(participation_only = c(x1, "snap_ever_presurvey12m", "tanf_ever_presurvey12m"),
              amount_only = c(x1, "log1p_snap_amount", "log1p_tanf_amount"))
results <- list()
for (name in names(specs)) {
  cat("Socioeconomic comparison:", name, "\n")
  terms <- paste(specs[[name]], collapse = " + ")
  fit <- fit_diagnostic_models(d, terms)
  res <- restricted_estimates(d, fit, terms)
  res$specification <- name
  res$n <- nrow(d)
  results[[name]] <- res
}
write.csv(do.call(rbind, results), "results/tables/03_socioeconomic-comparison.csv", row.names = FALSE)
