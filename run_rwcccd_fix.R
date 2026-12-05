# Rerun of RW-CCCD (default and balanced) on the data sets where rcccd returned 0/0 probabilities
# (all selected balls of every class with radius 0). predict.rwcccd_fit now uses the zero-radius
# limit of rcccd's formula (R/competitor_rwcccd.R). The fits are unchanged, so predictions that were
# valid before are reproduced; the old files are kept in predictions_nan_backup/.

library(rcccd)
library(parallel)
for (f in list.files("R", pattern = "\\.R$", full.names = TRUE)) source(f)

seed <- 2026; k <- 5; repeats <- 3
out_dir <- file.path("results", "full")
pred_dir <- file.path(out_dir, "predictions")
bak_dir <- file.path(out_dir, "predictions_nan_backup")
dir.create(bak_dir, showWarnings = FALSE)

# Pairs with any missing prediction (found from the saved files, not chosen by hand)
files <- list.files(pred_dir, "__rwcccd(_bal)?\\.rds$", full.names = TRUE)
has_na <- vapply(files, function(f) anyNA(readRDS(f)$prob), logical(1))
todo <- files[has_na]
pairs <- data.frame(dataset = sub("__.*$", "", basename(todo)),
                    method = sub("^.*__(.*)\\.rds$", "\\1", basename(todo)), stringsAsFactors = FALSE)
print(pairs)
file.copy(todo, bak_dir, overwrite = TRUE)
file.remove(todo)

sets <- load_benchmark("data/datasets_binary.rds")[unique(pairs$dataset)]
t0 <- Sys.time()
cl <- makeCluster(min(nrow(pairs), max(1, detectCores() - 1)), outfile = "")
clusterCall(cl, worker_init, normalizePath("."))
job <- list(sets = sets, pairs = pairs, k = k, repeats = repeats, seed = seed, out_dir = out_dir)
clusterExport(cl, "job")
worker <- function(i) {
  run_dataset_method(job$pairs$dataset[i], job$sets[[job$pairs$dataset[i]]], job$pairs$method[i],
                     job$k, job$repeats, job$seed, job$out_dir)
  i
}
environment(worker) <- globalenv()
invisible(parLapplyLB(cl, seq_len(nrow(pairs)), worker))
stopCluster(cl)
message("Total time: ", format(round(difftime(Sys.time(), t0, units = "mins"), 2)))

# Check: no missing predictions left, and the valid old predictions are reproduced
for (i in seq_len(nrow(pairs))) {
  new <- readRDS(prediction_file(out_dir, pairs$dataset[i], pairs$method[i]))
  old <- readRDS(file.path(bak_dir, basename(prediction_file(out_dir, pairs$dataset[i], pairs$method[i]))))
  ok <- !is.na(old$prob)
  message(sprintf("%-32s %-11s NA left: %d | fallback points: %d | max change on valid points: %.2g",
                  pairs$dataset[i], pairs$method[i], sum(is.na(new$prob)), sum(!ok),
                  if (any(ok)) max(abs(new$prob[ok] - old$prob[ok])) else 0))
}
