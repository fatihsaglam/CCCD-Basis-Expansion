# Main experiment: proposed CCCD basis expansion variants vs competitors on the benchmark collection.
#
#   mode = "pilot": a dozen data sets of different sizes, 1 repeat, to measure run times first.
#   mode = "full" : all retained data sets, `repeats` x stratified `k`-fold CV.
#
# Out-of-fold predictions are saved per (data set, method) under results/<mode>/predictions/, so the
# run can be stopped and restarted; all metrics are computed afterwards from these files.
# One-off setup of the Python competitors on a new machine: source("R/python_env.R");
# setup_python_competitors().

# ---- Packages ---------------------------------------------------------------------
library(rcccd)       # CCCD balls and classifiers
library(earth)       # MARS
library(polspline)   # POLYCLASS
library(reticulate)  # ModernNCA, ProtoNAM, KAN (Python)
library(parallel)
for (f in list.files("R", pattern = "\\.R$", full.names = TRUE)) source(f)

# ---- Parameters ---------------------------------------------------------------------
mode        <- "pilot"                 # "pilot" or "full"
seed        <- 2026
k           <- 5                       # folds (reduced to the minority size when smaller)
repeats     <- if (mode == "pilot") 1 else 3
n_cores     <- max(1, parallel::detectCores() - 1)
big_n       <- 5000                    # data sets above this size run one at a time (memory)
methods     <- names(all_methods)      # proposed variants + competitors (R/method_registry.R)
out_dir     <- file.path("results", mode)

# Data set filter (decided before seeing any result of the compared methods):
max_lr_bacc <- 0.95                    # drop data sets that plain logistic regression already solves
min_ir      <- 1.5                     # drop (nearly) balanced data sets

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
seed_rng(seed)   # every fold assignment and every fit is also seeded explicitly (R/cv.R)

# ---- Data sets and screening ------------------------------------------------------------
sets <- load_benchmark("data/datasets_binary.rds")
screen_file <- "results/lr_screen.csv"
if (file.exists(screen_file)) {
  screen <- read.csv(screen_file)
} else {
  screen <- lr_screen(sets, k = 5, seed = seed)
  write.csv(screen, screen_file, row.names = FALSE)
}
screen$keep <- screen$lr_bacc <= max_lr_bacc & screen$IR >= min_ir
message(sprintf("Data sets: %d | dropped (LR BACC > %.2f): %d | dropped (IR < %.1f): %d | kept: %d",
                nrow(screen), max_lr_bacc, sum(screen$lr_bacc > max_lr_bacc), min_ir,
                sum(screen$IR < min_ir), sum(screen$keep)))
kept <- screen[screen$keep, ]
use <- if (mode == "pilot") pick_pilot_sets(kept) else kept$dataset
write.csv(screen[screen$dataset %in% use, ], file.path(out_dir, "datasets_used.csv"), row.names = FALSE)

# ---- Run ------------------------------------------------------------------------------
t0 <- Sys.time()
run_experiment(sets[use], methods, k = k, repeats = repeats, seed = seed, out_dir = out_dir,
               n_cores = n_cores, big_n = big_n)
message("Total time: ", format(round(difftime(Sys.time(), t0, units = "hours"), 2)))

# ---- Summaries -------------------------------------------------------------------------
per_rep <- summarize_predictions(out_dir)
write.csv(per_rep, file.path(out_dir, "metrics_per_repeat.csv"), row.names = FALSE)
avg <- average_over_repeats(per_rep)
write.csv(avg, file.path(out_dir, "metrics.csv"), row.names = FALSE)
errs <- collect_errors(out_dir)
if (!is.null(errs)) write.csv(errs, file.path(out_dir, "errors.csv"), row.names = FALSE)

# Mean over data sets: run time (seconds per repeat = all k folds), model size, errors, and a few
# metrics, for a first look
mean_by_method <- function(cols, digits) {
  a <- aggregate(avg[cols], by = avg["method"], FUN = function(v) round(mean(v, na.rm = TRUE), digits))
  a[order(a[[cols[1]]], decreasing = TRUE), ]
}
print(mean_by_method(c("seconds", "size", "n_errors"), 2))
print(mean_by_method(c("AUC", "BACC", "Gmean", "MCC", "Brier"), 3))
