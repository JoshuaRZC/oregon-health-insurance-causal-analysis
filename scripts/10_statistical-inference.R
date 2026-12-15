source('scripts/inference-computation.R')

# Parse the requested run, resume, or summary configuration.
args <- commandArgs(trailingOnly=TRUE)
allowed <- c('mode','replicates','workers','seed','output','resume')
if (any(!grepl('^--[a-z-]+=',args)) || any(!sub('^--([^=]+)=.*$','\\1',args) %in% allowed)) stop('Unknown or malformed argument')
parse_arg <- function(name, default) {
  found <- grep(paste0('^--',name,'='),args,value=TRUE)
  if (length(found)>1) stop('Duplicate argument: ',name)
  if (!length(found)) return(default)
  substring(found,nchar(name)+4)
}
mode <- parse_arg('mode','run'); B <- as.integer(parse_arg('replicates','999'))
workers <- as.integer(parse_arg('workers','2')); seed <- as.integer(parse_arg('seed','20261214'))
out <- parse_arg('output','results/cache/m9-bootstrap'); resume_arg <- parse_arg('resume','false')
if (!resume_arg %in% c('true','false')) stop('resume must be true or false')
resume <- resume_arg=='true'
if (!mode %in% c('run','summary') || is.na(B) || B<1 || is.na(workers) || workers<1 || is.na(seed) || seed<0) stop('Invalid arguments')
if (!dir.exists(out) && mode=='summary') stop('No existing checkpoint directory')
dir.create(out,recursive=TRUE,showWarnings=FALSE)
dir.create(file.path(out,'checkpoints'),showWarnings=FALSE)

# Fingerprint the computation inputs and environment before reading checkpoints.
files <- c('configs/analysis.yml','renv.lock','data/processed/01_candidate-first-year.rds',
 'data/processed/03_observational-diagnostics.rds',list.files('scripts',pattern='[.]R$',full.names=TRUE),
 list.files('results/tables',pattern='^(03|05|06|07|08|09)_.*[.]csv$',full.names=TRUE))
files <- sort(unique(files))
fingerprints <- vapply(files,function(f) digest::digest(file=f,algo='sha256',serialize=FALSE),'')
manifest <- list(schema=1L, master_seed=seed, rng="L'Ecuyer-CMRG", scheme='union household size x lottery assignment',
  fingerprints=fingerprints, R=R.version.string, thread_environment=Sys.getenv(c('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','VECLIB_MAXIMUM_THREADS','MKL_NUM_THREADS')), packages=vapply(c('renv','CBPS','fixest','ggplot2','ragg','yaml','digest','ps'),function(x) as.character(packageVersion(x)),''))
manifest_path <- file.path(out,'manifest.rds')
atomic_rds <- function(x,path) {
  tmp <- tempfile(pattern='.checkpoint-',tmpdir=dirname(path)); on.exit(unlink(tmp),add=TRUE)
  saveRDS(x,tmp); if (!file.rename(tmp,path)) stop('Atomic checkpoint rename failed')
}

# Verify original computation files separately from later reporting code.
if (file.exists(manifest_path)) {
  previous <- readRDS(manifest_path)
  if (mode=='summary' && dir.exists(file.path(out,'provenance/computation'))) {
    original_files <- names(previous$fingerprints)
    original_paths <- vapply(original_files,function(f) {
      archived <- file.path(out,'provenance/computation',f)
      if (file.exists(archived)) archived else f
    },'')
    manifest$fingerprints <- setNames(vapply(original_paths,function(f) digest::digest(file=f,algo='sha256',serialize=FALSE),''),original_files)
  }
  if (!identical(previous,manifest)) stop('Checkpoint manifest mismatch: input, code, environment or seed changed')
  if (mode=='run' && !resume) stop('Existing run: use --resume=true or choose an empty output directory')
} else {
  if (mode=='summary') stop('Missing manifest')
  if (length(list.files(file.path(out,'checkpoints'),all.files=FALSE))) stop('Existing checkpoints without manifest; choose a clean directory')
  atomic_rds(manifest,manifest_path)
}

# Check each saved replicate against its deterministic stream before resuming.
streams <- bootstrap_streams(seed,B)
paths <- file.path(out,'checkpoints',sprintf('replicate-%06d.rds',seq_len(B)))
valid_checkpoint <- function(i) {
 if (!file.exists(paths[i])) return(FALSE)
 x <- tryCatch(readRDS(paths[i]),error=function(e) stop('Corrupt checkpoint: ',paths[i]))
 if (!identical(x$replicate,as.integer(i)) || !identical(x$seed,streams[[i]])) stop('Checkpoint replicate or seed mismatch')
 if (!is.null(x$fatal)) stop('Fatal checkpoint found; inspect before continuing: ',paths[i])
 TRUE
}
completed <- vapply(seq_len(B),valid_checkpoint,logical(1)); todo <- which(!completed)

# Summarize existing checkpoints without rerunning the bootstrap.
if (mode=='summary') {
  source('scripts/inference-summary.R')
  tab <- summarize_inference(out,B)
  report_files <- c('scripts/10_statistical-inference.R','scripts/inference-summary.R','scripts/plotting-functions.R')
  report_manifest <- list(computation_manifest_sha256=digest::digest(file=manifest_path,algo='sha256',serialize=FALSE),
    reporting_files=setNames(vapply(report_files,function(f) digest::digest(file=f,algo='sha256',serialize=FALSE),''),report_files),
    requested=B, completed=sum(completed), generated=as.character(Sys.time()))
  atomic_rds(report_manifest,file.path(out,'reporting-manifest.rds'))
  cat('Summarized',sum(completed),'completed replicates; output:',out,'\n')
  if (any(!tab$inference_eligible)) cat('Some rows are not eligible for formal inference; inspect eligibility reasons and diagnostics.\n')
  quit(save='no',status=0)
}

# Load the common household frame once for all replicate workers.
frame <- inference_frame()
cat('Requested:',B,'Already completed:',sum(completed),'Remaining:',length(todo),'Workers:',workers,'\n')
log_path <- file.path(out,'progress.log')
log_line <- function(...) {line <- paste(format(Sys.time(),'%Y-%m-%d %H:%M:%S'),paste(...,collapse=' '));cat(line,'\n');cat(line,'\n',file=log_path,append=TRUE)}
log_line('run start; requested',B,'already completed',sum(completed),'workers',workers,'master seed',seed)
worker <- function(i) {
 started <- proc.time()[['elapsed']]
 r <- tryCatch(inference_replicate(frame,streams[[i]],as.integer(i)),error=function(e) list(replicate=as.integer(i),fatal=conditionMessage(e),elapsed=proc.time()[['elapsed']]-started))
 r$seed <- streams[[i]]; r
}

# Pause for sustained core failures; completed draws are never replaced.
check_core <- function(completed, final=FALSE) {
  n <- sum(completed)
  if (!n) return(invisible(NULL))
  rates <- core_failure_rates(lapply(paths[completed],readRDS)); bad <- rates[rates$failure_rate>.05,]
  log_line(if(final) 'final core check:' else 'core check:',n,'completed; maximum failure rate',max(rates$failure_rate))
  if (n>=100 && nrow(bad)) {
    for (j in seq_len(nrow(bad))) log_line('ALERT:',bad$outcome[j],bad$estimator[j],'failure rate',bad$failure_rate[j])
    stop('Core failure rate exceeds 5%; inspect diagnostics before continuing')
  }
}
if (sum(completed)>=100) check_core(completed)

# Save each completed replicate before starting the next batch.
while (length(todo)) {
 before <- sum(completed); batch <- head(todo,workers)
 results <- if (workers==1) lapply(batch,worker) else parallel::mclapply(batch,worker,mc.cores=workers,mc.set.seed=FALSE)
 for (j in seq_along(batch)) {
  i <- batch[j]; r <- results[[j]]
  if (inherits(r,'try-error') || !is.list(r)) stop('Worker process failed before checkpoint; retry with --resume=true')
  atomic_rds(r,paths[i]); completed[i] <- TRUE
  log_line('replicate',i,'/',B,'elapsed',round(r$elapsed,2),'fatal',if (is.null(r$fatal)) 'none' else r$fatal)
 }
 if (any(vapply(results,function(x) !is.null(x$fatal),logical(1)))) stop('Fatal replicate implementation error; inspect checkpoints before resuming')
 if (monitor_threshold_crossed(before,sum(completed))) check_core(completed)
 todo <- todo[-seq_along(batch)]
}
check_core(completed,final=TRUE)
log_line('bootstrap run complete; run --mode=summary separately')
