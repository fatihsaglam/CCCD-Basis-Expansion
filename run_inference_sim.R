# Simulation checks of Theorem 1 (sample-split inference); see R/simulation_inference.R and
# submissions/Journal of Machine Learning Research/manuscript/theory_notes.md.
# Each task is saved to results/inference_sim/tasks/, so an interrupted run resumes where it stopped.

library(rcccd)
library(parallel)
for (f in list.files("R", "\\.R$", full.names = TRUE)) source(f)

seed    <- 2026
n_cores <- max(1, detectCores() - 1)
out_dir <- file.path("results", "inference_sim")
task_dir <- file.path(out_dir, "tasks")
dir.create(task_dir, recursive = TRUE, showWarnings = FALSE)

# Check 1: size under the global null (reps per cell)
size_grid <- expand.grid(n = c(500, 2000), p = c(2, 5), pi = c(0.1, 0.3), rep = 1:500)
# Check 2: coverage of beta* under a non-logistic truth (two different part-A draws per cell)
cov_grid <- expand.grid(n_b = c(500, 1000, 4000), p = c(2, 5), ir = c(5, 20), a_draw = 1:2)

tasks <- c(
  lapply(seq_len(nrow(size_grid)), function(i) list(type = "size", id = sprintf("size_%05d", i),
                                                     args = size_grid[i, ])),
  lapply(seq_len(nrow(cov_grid)), function(i) list(type = "coverage", id = sprintf("cov_%03d", i),
                                                    args = cov_grid[i, ]))
)
todo <- Filter(function(t) !file.exists(file.path(task_dir, paste0(t$id, ".rds"))), tasks)
message(sprintf("Tasks: %d | done: %d | to run: %d | cores: %d",
                length(tasks), length(tasks) - length(todo), length(todo), n_cores))

run_task <- function(t) {
  a <- t$args
  res <- tryCatch(
    if (t$type == "size") {
      sim_size_once(a$n, a$p, a$pi, seed = seed + as.integer(sub("size_", "", t$id)))
    } else {
      sim_coverage_setting(n_a = 1000, n_b = a$n_b, p = a$p, ir = a$ir, reps = 300,
                           seed = seed + 100000 + as.integer(sub("cov_", "", t$id)))
    },
    error = function(e) data.frame(error = conditionMessage(e)))
  saveRDS(res, file.path(task_dir, paste0(t$id, ".rds")))
  t$id
}

t0 <- Sys.time()
if (length(todo)) {
  # coverage tasks are long: start them first
  todo <- todo[order(vapply(todo, function(t) t$type != "coverage", logical(1)))]
  cl <- makeCluster(n_cores)
  clusterEvalQ(cl, { library(rcccd); for (f in list.files("R", "\\.R$", full.names = TRUE)) source(f); NULL })
  clusterExport(cl, c("seed", "task_dir"))
  # Rough relative cost of a task (a coverage task = 300 part-B refits), for the weighted progress.
  cost <- function(t) if (t$type == "coverage") 300 else 1
  total_cost <- sum(vapply(tasks, cost, numeric(1)))
  done_cost <- total_cost - sum(vapply(todo, cost, numeric(1)))
  n_done <- length(tasks) - length(todo)
  # Workers print nothing to this console, so tasks are sent in chunks and progress is printed
  # after each chunk.
  chunks <- split(todo, ceiling(seq_along(todo) / (4 * n_cores)))
  for (ch in chunks) {
    invisible(parLapplyLB(cl, ch, run_task))
    n_done <- n_done + length(ch)
    done_cost <- done_cost + sum(vapply(ch, cost, numeric(1)))
    el <- as.numeric(difftime(Sys.time(), t0, units = "hours"))
    frac_run <- (done_cost - (total_cost - sum(vapply(todo, cost, numeric(1))))) /
      sum(vapply(todo, cost, numeric(1)))
    eta <- if (frac_run > 0) el * (1 - frac_run) / frac_run else NA
    message(sprintf("[%s] %d/%d tasks %5.1f%% | cost-weighted %5.1f%% | elapsed %.2f h | ETA %.2f h",
                    format(Sys.time(), "%H:%M:%S"), n_done, length(tasks), 100 * n_done / length(tasks),
                    100 * done_cost / total_cost, el, eta))
  }
  stopCluster(cl)
}
message(sprintf("Total time: %.2f hours", as.numeric(difftime(Sys.time(), t0, units = "hours"))))

# Summaries
read_tasks <- function(prefix) {
  f <- list.files(task_dir, paste0("^", prefix), full.names = TRUE)
  do.call(rbind, Filter(function(d) is.data.frame(d) && !"error" %in% names(d), lapply(f, readRDS)))
}
size <- read_tasks("size_")
cov  <- read_tasks("cov_")
write.csv(size, file.path(out_dir, "size_raw.csv"), row.names = FALSE)
write.csv(cov,  file.path(out_dir, "coverage_raw.csv"), row.names = FALSE)

size_sum <- aggregate(cbind(terms, rejected, fwer) ~ n + p + pi + test, data = size, FUN = sum)
size_sum$reps <- aggregate(fwer ~ n + p + pi + test, data = size, FUN = length)$fwer
size_sum$per_term_rate <- size_sum$rejected / size_sum$terms
size_sum$fwer_rate <- size_sum$fwer / size_sum$reps
write.csv(size_sum, file.path(out_dir, "size_summary.csv"), row.names = FALSE)

cov_sum <- aggregate(cbind(cover_sandwich, cover_hc3, cover_model) ~ n_b + p + ir + seed + n_terms,
                     data = cov, FUN = mean)
write.csv(cov_sum, file.path(out_dir, "coverage_summary.csv"), row.names = FALSE)

print(size_sum[order(size_sum$test, size_sum$n, size_sum$p, size_sum$pi),
               c("test", "n", "p", "pi", "reps", "per_term_rate", "fwer_rate")], digits = 3, row.names = FALSE)
print(cov_sum, digits = 3, row.names = FALSE)

# Manuscript tables
tab_dir <- file.path("submissions", "Journal of Machine Learning Research", "manuscript", "tables")
# The run without the information-count rule on A (archived in tasks/old_version_no_a_rule/, summary
# size_summary_no_a_rule.csv) tests many more terms and therefore checks the tests themselves.
f_norule <- file.path(out_dir, "size_summary_no_a_rule.csv")
inference_sim_tables(size_sum, cov, tab_dir,
                     size_sum_norule = if (file.exists(f_norule)) read.csv(f_norule) else NULL)
