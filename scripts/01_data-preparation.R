# Find the extracted Stata files under data/raw.
data_files <- list.files("data/raw", pattern = "\\.dta$", recursive = TRUE, full.names = TRUE)

# The official guide and QJE code use person_id to join these files.
needed <- c(descriptive = "oregonhie_descriptive_vars.dta",
            stateprograms = "oregonhie_stateprograms_vars.dta",
            survey12m = "oregonhie_survey12m_vars.dta")
paths <- vapply(needed, function(name) {
  found <- data_files[basename(data_files) == name]
  if (length(found) != 1) stop("Expected exactly one extracted file named ", name, "; found ", length(found))
  found
}, character(1))
tables <- lapply(paths, haven::read_dta)
keys <- lapply(tables, function(x) x$person_id)
join_audit <- data.frame(
  dataset = names(tables), rows = vapply(tables, nrow, integer(1)),
  columns = vapply(tables, ncol, integer(1)),
  missing_id = vapply(keys, function(x) sum(is.na(x)), integer(1)),
  duplicate_id = vapply(keys, function(x) sum(duplicated(x)), integer(1)),
  missing_from_descriptive = vapply(keys, function(x) sum(!x %in% keys$descriptive), integer(1)),
  descriptive_not_matched = vapply(keys, function(x) sum(!keys$descriptive %in% x), integer(1))
)
join_audit
stopifnot(all(join_audit$missing_id == 0), all(join_audit$duplicate_id == 0),
          all(join_audit$missing_from_descriptive == 0), all(join_audit$descriptive_not_matched == 0))

# Keep the candidate dataset separate from the unchanged raw files.
common_names <- intersect(names(tables$descriptive), names(tables$stateprograms))
stopifnot(identical(common_names, "person_id"))
candidate <- merge(tables$descriptive, tables$stateprograms, by = "person_id", all.x = TRUE, sort = FALSE)
stopifnot(identical(intersect(names(candidate), names(tables$survey12m)), "person_id"))
candidate <- merge(candidate, tables$survey12m, by = "person_id", all.x = TRUE, sort = FALSE)

# Ever Medicaid is measured from March 10, 2008 through September 30, 2009.
# Enrollment duration and its timing relative to outcomes require further review.
binary_names <- c("treatment", "ohp_all_ever_firstn_30sep2009", "sample_12m",
                  "returned_12m", "sample_12m_resp", "cost_any_owe_12m", "cost_borrow_12m", "doc_any_12m")
stopifnot(all(vapply(candidate[binary_names], function(x) all(is.na(x) | x %in% c(0, 1)), logical(1))))
stopifnot(all(is.na(candidate$weight_12m) | candidate$weight_12m >= 0))
household_assignments <- aggregate(treatment ~ household_id, candidate, function(x) length(unique(x)))
household_check <- data.frame(households = nrow(household_assignments),
                              inconsistent_lottery = sum(household_assignments$treatment > 1))
household_check

# The state-program codebook overview reports 58,405 nonmissing values for
# ohp_all_ever_firstn_30sep2009, but its detailed table and data show 74,922.
variable_audit <- do.call(rbind, lapply(names(tables), function(name) {
  data <- tables[[name]]
  data.frame(dataset = name, variable = names(data),
             type = vapply(data, function(x) paste(class(x), collapse = ", "), character(1)),
             label = vapply(data, function(x) { label <- attr(x, "label"); if (is.null(label)) "" else as.character(label) }, character(1)),
             missing = vapply(data, function(x) sum(is.na(x)), integer(1)),
             tagged_missing = vapply(data, function(x) sum(haven::is_tagged_na(x)), integer(1)),
             nonmissing = vapply(data, function(x) sum(!is.na(x)), integer(1)),
             distinct_nonmissing = vapply(data, function(x) length(unique(x[!is.na(x)])), integer(1)))
}))
conditions <- list(all = rep(TRUE, nrow(candidate)), invited = candidate$sample_12m == 1,
                   returned = !is.na(candidate$returned_12m) & candidate$returned_12m == 1,
                   analysis_responders = candidate$sample_12m_resp == 1,
                   debt_observed = candidate$sample_12m_resp == 1 & !is.na(candidate$cost_any_owe_12m),
                   borrow_observed = candidate$sample_12m_resp == 1 & !is.na(candidate$cost_borrow_12m),
                   primary_care_observed = candidate$sample_12m_resp == 1 & !is.na(candidate$doc_any_12m))
sample_flow <- do.call(rbind, lapply(names(conditions), function(name) {
  keep <- conditions[[name]]
  data.frame(sample = name, n = sum(keep), lottery_0 = sum(keep & candidate$treatment == 0),
             lottery_1 = sum(keep & candidate$treatment == 1), households = length(unique(candidate$household_id[keep])))
}))
sample_flow
core_values <- do.call(rbind, lapply(binary_names, function(name) {
  counts <- table(candidate[[name]], useNA = "always")
  data.frame(variable = name, value = names(counts), n = as.integer(counts))
}))
core_values

# These audit results do not define the final analysis sample.
dir.create("results/tables", recursive = TRUE, showWarnings = FALSE)
dir.create("data/processed", recursive = TRUE, showWarnings = FALSE)
write.csv(join_audit, "results/tables/01_join-audit.csv", row.names = FALSE)
write.csv(variable_audit, "results/tables/01_variable-audit.csv", row.names = FALSE)
write.csv(sample_flow, "results/tables/01_sample-flow.csv", row.names = FALSE)
write.csv(core_values, "results/tables/01_core-variable-values.csv", row.names = FALSE)
saveRDS(candidate, "data/processed/01_candidate-first-year.rds")
