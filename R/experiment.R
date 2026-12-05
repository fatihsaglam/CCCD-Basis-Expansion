# Experiment driver: out-of-fold predictions per (data set, method), saved one file per pair so an
# interrupted run resumes where it stopped, and the summaries computed from those files.

dataset_seed <- function(name, seed) seed + sum(utf8ToInt(name))

prediction_file <- function(out_dir, dataset, method) {
  file.path(out_dir, "predictions", sprintf("%s__%s.rds", dataset, method))
}

# Progress of the whole run: share of (data set, method) jobs whose prediction file exists, plain
# and weighted by data set size n * p. The plan is written by run_experiment, so forked and PSOCK
# workers read the same plan and see each other's finished files.
progress_plan_file <- function(out_dir) file.path(out_dir, "progress_plan.rds")

write_progress_plan <- function(sets, methods, out_dir) {
  size <- vapply(sets, function(s) as.numeric(nrow(s$x)) * ncol(s$x), numeric(1))
  plan <- expand.grid(method = methods, dataset = names(sets), stringsAsFactors = FALSE)
  plan$weight <- size[plan$dataset]
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  saveRDS(plan, progress_plan_file(out_dir))
  invisible(plan)
}

progress_text <- function(out_dir) {
  f <- progress_plan_file(out_dir)
  if (!file.exists(f)) return("")
  plan <- tryCatch(readRDS(f), error = function(e) NULL)
  if (is.null(plan) || !nrow(plan)) return("")
  done <- file.exists(prediction_file(out_dir, plan$dataset, plan$method))
  sprintf("| %d/%d jobs %5.1f%% | size-weighted (n*p) %5.1f%%", sum(done), nrow(plan),
          100 * mean(done), 100 * sum(plan$weight[done]) / sum(plan$weight))
}

# All repeats x folds of one method on one data set. Every method sees the same folds because the
# folds depend only on the data set name and the global seed.
run_dataset_method <- function(dataset, set, method, k, repeats, seed, out_dir, verbose = TRUE) {
  file <- prediction_file(out_dir, dataset, method)
  if (file.exists(file)) return(invisible(file))
  folds <- make_folds(set$y, k, repeats, dataset_seed(dataset, seed))
  n <- nrow(set$x)
  prob <- matrix(NA_real_, n, repeats)
  log <- list()
  for (r in seq_len(repeats)) for (f in sort(unique(folds[, r]))) {
    te <- folds[, r] == f
    fit_seed <- dataset_seed(dataset, seed) + 100 * r + f
    seed_rng(fit_seed)   # methods drawing random numbers (e.g. RW-CCCD) are reproducible per fit
    res <- run_method(method, set$x[!te, , drop = FALSE], set$y[!te], set$x[te, , drop = FALSE],
                      set$minority, seed = fit_seed)
    prob[te, r] <- res$prob
    log[[length(log) + 1]] <- data.frame(rep = r, fold = f, seconds = res$seconds,
                                         size = res$size, error = res$error)
  }
  log <- do.call(rbind, log)
  out <- list(dataset = dataset, method = method, y = as_y01(set$y, set$minority),
              folds = folds, prob = prob, log = log,
              session = list(time = Sys.time(), R = R.version.string, host = Sys.info()[["nodename"]]))
  dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
  saveRDS(out, file, compress = "xz")
  if (verbose) message(sprintf("[%s] %-28s %-14s %7.1fs  errors: %d %s", format(Sys.time(), "%H:%M:%S"),
                               dataset, method, sum(log$seconds), sum(!is.na(log$error)),
                               progress_text(out_dir)))
  invisible(file)
}

# Set up a PSOCK worker: project root as working directory, packages and project functions.
worker_init <- function(root) {
  setwd(root)
  suppressPackageStartupMessages({ library(rcccd); library(earth); library(polspline) })
  for (f in list.files("R", pattern = "\\.R$", full.names = TRUE)) source(f)
  TRUE
}

# Run a set of methods on a set of data sets. R methods are parallelised over data sets: forked
# workers on macOS/Linux ("fork"), a PSOCK cluster on Windows ("psock"); backend = "auto" picks by
# platform. Python methods (reticulate) always run serially in this process, because the embedded
# Python cannot be shared with forked or socket workers.
run_experiment <- function(sets, methods, k = 5, repeats = 3, seed = 2026, out_dir = "results",
                           n_cores = 1, big_n = 5000, backend = c("auto", "fork", "psock")) {
  backend <- match.arg(backend)
  if (backend == "auto") backend <- if (.Platform$OS.type == "unix") "fork" else "psock"
  write_progress_plan(sets, methods, out_dir)
  message("Start ", progress_text(out_dir))
  r_methods <- setdiff(methods, python_methods)
  py_methods <- intersect(methods, python_methods)
  todo <- function(ds, ms) ms[!file.exists(vapply(ms, function(m) prediction_file(out_dir, ds, m), ""))]
  run_r <- function(ds) {
    for (m in todo(ds, r_methods)) run_dataset_method(ds, sets[[ds]], m, k, repeats, seed, out_dir)
    ds
  }
  run_py <- function(dss) for (ds in dss) for (m in todo(ds, py_methods))
    run_dataset_method(ds, sets[[ds]], m, k, repeats, seed, out_dir)
  n_obs <- vapply(sets, function(s) nrow(s$x), numeric(1))
  small <- names(sets)[n_obs <= big_n]
  large <- names(sets)[order(n_obs)][sort(n_obs) > big_n]   # one at a time (memory), smallest first
  small_todo <- small[vapply(small, function(ds) length(todo(ds, r_methods)) > 0, logical(1))]

  # Order: small data sets (R in parallel, then Python), then large ones (R, then Python), so the
  # quick part of the comparison is complete before the slow data sets start.
  if (length(r_methods) && length(small_todo)) {
    if (n_cores > 1 && backend == "fork") {
      parallel::mclapply(small_todo, run_r, mc.cores = n_cores, mc.preschedule = FALSE)
    } else if (n_cores > 1 && backend == "psock") {
      cl <- parallel::makeCluster(min(n_cores, length(small_todo)), outfile = "")
      on.exit(parallel::stopCluster(cl), add = TRUE)
      parallel::clusterCall(cl, worker_init, normalizePath("."))
      job <- list(sets = sets[small_todo], methods = r_methods, k = k, repeats = repeats,
                  seed = seed, out_dir = out_dir)
      parallel::clusterExport(cl, "job", envir = environment())
      worker <- function(ds) {
        for (m in job$methods) run_dataset_method(ds, job$sets[[ds]], m, job$k, job$repeats,
                                                  job$seed, job$out_dir)
        ds
      }
      environment(worker) <- globalenv()   # do not ship this function's environment to the workers
      parallel::parLapplyLB(cl, small_todo, worker)
    } else lapply(small_todo, run_r)
  }
  run_py(small)
  for (ds in large) { if (length(r_methods)) run_r(ds); run_py(ds) }
  invisible(TRUE)
}

# Metrics per (data set, method, repeat) on the pooled out-of-fold predictions of that repeat, plus
# run time, model size and error counts. Pooling over folds keeps the metrics defined when a test
# fold holds only a few minority cases.
summarize_predictions <- function(out_dir = "results") {
  metric_names <- names(compute_metrics(c(0, 1, 0, 1), c(0.2, 0.7, 0.4, 0.9)))
  files <- list.files(file.path(out_dir, "predictions"), pattern = "\\.rds$", full.names = TRUE)
  rows <- lapply(files, function(f) {
    o <- readRDS(f)
    lapply(seq_len(ncol(o$prob)), function(r) {
      p <- o$prob[, r]
      # A failed fit leaves NA predictions: all metrics of that repeat are then NA
      m <- if (anyNA(p)) stats::setNames(rep(NA_real_, length(metric_names)), metric_names) else
        compute_metrics(o$y, p)[metric_names]
      lg <- o$log[o$log$rep == r, , drop = FALSE]
      size <- if ("size" %in% names(lg)) suppressWarnings(mean(as.numeric(lg$size))) else NA_real_
      err <- if ("error" %in% names(lg)) sum(!is.na(lg$error)) else 0
      data.frame(dataset = o$dataset, method = o$method, rep = r, as.list(m),
                 seconds = sum(as.numeric(lg$seconds)), size = size, n_errors = err,
                 check.names = FALSE, stringsAsFactors = FALSE)
    })
  })
  do.call(rbind, unlist(rows, recursive = FALSE))
}

# Mean over repeats (one row per data set x method).
average_over_repeats <- function(per_rep) {
  num <- setdiff(names(per_rep)[vapply(per_rep, is.numeric, logical(1))], "rep")
  stats::aggregate(per_rep[num], by = per_rep[c("dataset", "method")], FUN = mean)
}

# Errors logged during the run, one row per failed fit.
collect_errors <- function(out_dir = "results") {
  files <- list.files(file.path(out_dir, "predictions"), pattern = "\\.rds$", full.names = TRUE)
  out <- lapply(files, function(f) {
    o <- readRDS(f)
    if (!"error" %in% names(o$log)) return(NULL)
    e <- o$log[!is.na(o$log$error), , drop = FALSE]
    if (!nrow(e)) return(NULL)
    data.frame(dataset = o$dataset, method = o$method, rep = e$rep, fold = e$fold,
               seconds = as.numeric(e$seconds), error = as.character(e$error), stringsAsFactors = FALSE)
  })
  out <- out[!vapply(out, is.null, logical(1))]
  if (length(out)) do.call(rbind, out) else NULL
}

# Pilot selection: data sets spread over the size range n * p, always including the largest n.
pick_pilot_sets <- function(screen, n_sets = 12) {
  o <- screen[order(screen$n * screen$p), ]
  idx <- unique(round(seq(1, nrow(o), length.out = n_sets - 1)))
  unique(c(o$dataset[idx], screen$dataset[which.max(screen$n)]))
}
