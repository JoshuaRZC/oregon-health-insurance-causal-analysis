# Streams depend on the master seed and replicate ID, not scheduling or worker count.
bootstrap_streams <- function(master_seed, n) {
  if (length(master_seed) != 1 || !is.finite(master_seed) || master_seed != floor(master_seed) ||
      master_seed < 0 || master_seed > .Machine$integer.max ||
      length(n) != 1 || !is.finite(n) || n != floor(n) || n < 1) stop('Invalid seed or replicate count')
  old_kind <- RNGkind()
  had_seed <- exists('.Random.seed', envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) old_seed <- get('.Random.seed', envir = .GlobalEnv)
  on.exit({
    do.call(RNGkind, as.list(old_kind))
    if (had_seed) assign('.Random.seed', old_seed, envir = .GlobalEnv)
    else if (exists('.Random.seed', envir = .GlobalEnv, inherits = FALSE)) rm('.Random.seed', envir = .GlobalEnv)
  }, add = TRUE)
  RNGkind("L'Ecuyer-CMRG")
  set.seed(as.integer(master_seed))
  streams <- vector('list', n)
  streams[[1]] <- .Random.seed
  if (n > 1) for (i in 2:n) streams[[i]] <- parallel::nextRNGStream(streams[[i-1]])
  streams
}

# Draw from the union of households once; apply outcome eligibility after resampling.
paired_household_draw <- function(data, stream) {
  if (!nrow(data) || !'household_id' %in% names(data) || anyNA(data$household_id)) stop('Invalid household data')
  old_kind <- RNGkind()
  had_seed <- exists('.Random.seed', envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) old_seed <- get('.Random.seed', envir = .GlobalEnv)
  on.exit({
    do.call(RNGkind, as.list(old_kind))
    if (had_seed) assign('.Random.seed', old_seed, envir = .GlobalEnv)
    else if (exists('.Random.seed', envir = .GlobalEnv, inherits = FALSE)) rm('.Random.seed', envir = .GlobalEnv)
  }, add = TRUE)
  RNGkind("L'Ecuyer-CMRG")
  assign('.Random.seed', stream, envir = .GlobalEnv)
  members <- split(seq_len(nrow(data)), data$household_id)
  draws <- sample.int(length(members), length(members), replace = TRUE)
  out <- data[unlist(members[draws], use.names = FALSE), , drop = FALSE]
  out$bootstrap_household_id <- rep(seq_along(draws), lengths(members[draws]))
  out
}

# The design conditions on observed household counts in each lottery-by-size cell.
stratified_household_draw <- function(data, stream) {
  if (!all(c('household_id','S','Z') %in% names(data)) || anyNA(data[c('household_id','S','Z')])) stop('Invalid household design')
  h <- unique(data[c('household_id','S','Z')])
  if (anyDuplicated(h$household_id)) stop('Household assignment or size is inconsistent')
  h$cell <- interaction(h$S,h$Z,drop=TRUE)
  old_kind <- RNGkind(); had_seed <- exists('.Random.seed',envir=.GlobalEnv,inherits=FALSE)
  if (had_seed) old_seed <- get('.Random.seed',envir=.GlobalEnv)
  on.exit({
    do.call(RNGkind,as.list(old_kind))
    if (had_seed) assign('.Random.seed',old_seed,envir=.GlobalEnv)
    else if (exists('.Random.seed',envir=.GlobalEnv,inherits=FALSE)) rm('.Random.seed',envir=.GlobalEnv)
  }, add=TRUE)
  RNGkind("L'Ecuyer-CMRG"); assign('.Random.seed',stream,envir=.GlobalEnv)
  groups <- split(seq_len(nrow(h)),h$cell)
  draws <- unlist(lapply(groups,function(idx) idx[sample.int(length(idx),length(idx),replace=TRUE)]),use.names=FALSE)
  members <- split(seq_len(nrow(data)),as.character(data$household_id))
  selected <- members[as.character(h$household_id[draws])]
  out <- data[unlist(selected,use.names=FALSE),,drop=FALSE]
  out$bootstrap_household_id <- rep(seq_along(draws),lengths(selected))
  out
}

# Measure missing or failed core estimates across the completed replicates.
core_failure_rates <- function(records) {
  outcomes <- c('medical_debt','borrowing','primary_care_utilization')
  keys <- expand.grid(outcome=outcomes,estimator=c('logistic_aipw','cbps_aipw','standardized_iv'),stringsAsFactors=FALSE)
  keys$failure_rate <- vapply(seq_len(nrow(keys)),function(i) {
    mean(vapply(records,function(r) {
      x <- r$statistics
      if (is.null(x)) return(TRUE)
      metric <- if (keys$estimator[i]=='standardized_iv') 'wald' else 'ate'
      spec <- if (keys$estimator[i]=='standardized_iv') 'design' else 'X2'
      z <- x[x$outcome==keys$outcome[i] & x$target=='full' & x$spec==spec & x$estimator==keys$estimator[i] & x$metric==metric,]
      nrow(z)!=1 || z$status[1]!='ok' || !is.finite(z$value[1])
    },logical(1)))
  },0.0)
  keys
}

# Trigger monitoring when a batch crosses a completed-count threshold.
monitor_threshold_crossed <- function(before, after, start=100L, interval=20L) {
  if (before < 0 || after < before || start < 1 || interval < 1) stop('Invalid monitoring counts')
  count <- function(n) if (n < start) 0L else 1L + (n-start) %/% interval
  count(after) > count(before)
}
