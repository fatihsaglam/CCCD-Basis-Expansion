# Second simulation study of the inference procedure (see R/simulation_inference2.R):
#   S1 correct model (A3 holds): 4 fixed balls of interest, two with effect b, two null;
#      size, family-wise error (Holm), power and coverage.
#   S2 near-duplicate balls (A4): a ball with effect 1 and a null copy shifted by delta.
#   S3 small balls (A6): a ball with effect 1 and a null ball, both of radius r.
#   S4 the full split procedure (selection on A, tests on B) under the S1 truth: family-wise error
#      at b = 0, probability of at least one rejection for b > 0.
# Each task is saved to results/inference_sim2/tasks/, so an interrupted run resumes where it stopped.

library(rcccd)
library(parallel)
for (f in list.files("R", "\\.R$", full.names = TRUE)) source(f)

seed     <- 2027
n_cores  <- max(1, detectCores() - 1)
out_dir  <- file.path("results", "inference_sim2")
task_dir <- file.path(out_dir, "tasks")
dir.create(task_dir, recursive = TRUE, showWarnings = FALSE)
reps_fixed <- 1000; block <- 50          # S1-S3: replicates per cell, replicates per task
reps_sel   <- 200                        # S4: replicates per cell (one task each)

s1_centers <- rbind(c(1, 0), c(-1, 0), c(0, 1.3), c(0, -1.3)); s1_radii <- c(0.8, 0.8, 0.5, 1.0)
cells <- list()
for (b in c(0, 0.5, 1, 2)) for (n in c(500, 1000, 4000)) for (pi in c(0.1, 0.3))
  cells[[length(cells) + 1]] <- list(scen = "S1", n = n, p = 2, pi = pi, b = b, par = NA,
                                     centers = s1_centers, radii = s1_radii, beta = c(b, 0, b, 0))
for (delta in c(1, 0.3, 0.1, 0.03)) for (n in c(1000, 4000))
  cells[[length(cells) + 1]] <- list(scen = "S2", n = n, p = 2, pi = 0.2, b = 1, par = delta,
                                     centers = rbind(c(0.5, 0), c(0.5 + delta, 0)), radii = c(0.8, 0.8),
                                     beta = c(1, 0))
for (r in c(1, 0.5, 0.25, 0.1)) for (n in c(500, 2000))
  cells[[length(cells) + 1]] <- list(scen = "S3", n = n, p = 2, pi = 0.1, b = 1, par = r,
                                     centers = rbind(c(1, 0), c(-1, 0)), radii = c(r, r), beta = c(1, 0))
for (src in c("rwcccd", "pcccd")) for (b in c(0, 1, 2)) for (n in c(1000, 4000))
  cells[[length(cells) + 1]] <- list(scen = "S4", n = n, p = 2, pi = 0.1, b = b, par = src,
                                     centers = s1_centers, radii = s1_radii, beta = c(b, 0, b, 0))
# S5 (added later, appended so that the seeds of S1-S4 do not change): S4 with the effective-count
# rule on part A (candidates with sum_i psi_k(x_i)^2 < min_eff_a on A are not offered to the selection).
for (m in c(5, 10)) for (src in c("rwcccd", "pcccd")) for (b in c(0, 1, 2)) for (n in c(1000, 4000))
  cells[[length(cells) + 1]] <- list(scen = "S5", n = n, p = 2, pi = 0.1, b = b, par = src, min_eff_a = m,
                                     centers = s1_centers, radii = s1_radii, beta = c(b, 0, b, 0))
for (i in seq_along(cells)) {
  cl <- cells[[i]]
  if (is.null(cl$min_eff_a)) cells[[i]]$min_eff_a <- 0
  cells[[i]]$b0 <- intercept_for_rate(cl$pi, cl$p, cl$centers, cl$radii, cl$beta, seed = seed + i)
}

tasks <- list()
for (i in seq_along(cells)) {
  cl <- cells[[i]]
  if (cl$scen %in% c("S4", "S5")) {
    # S5 reuses the data (seeds) of the matching S4 cell: a paired comparison of the rule on A
    j <- if (cl$scen == "S4") i else which(vapply(cells, function(c0)
      c0$scen == "S4" && c0$n == cl$n && c0$b == cl$b && identical(c0$par, cl$par), logical(1)))
    for (r in seq_len(reps_sel)) tasks[[length(tasks) + 1]] <- list(
      id = sprintf("c%02d_r%04d", i, r), cell = i, seeds = seed * 1000 + j * 10000 + r)
  } else {
    for (k in seq_len(reps_fixed / block)) tasks[[length(tasks) + 1]] <- list(
      id = sprintf("c%02d_b%03d", i, k), cell = i,
      seeds = seed * 1000 + i * 10000 + (k - 1) * block + seq_len(block))
  }
}
todo <- Filter(function(t) !file.exists(file.path(task_dir, paste0(t$id, ".rds"))), tasks)
message(sprintf("Cells: %d | tasks: %d | done: %d | to run: %d | cores: %d", length(cells),
                length(tasks), length(tasks) - length(todo), length(todo), n_cores))

run_task <- function(t) {
  cl <- cells[[t$cell]]
  res <- tryCatch(
    if (cl$scen %in% c("S4", "S5")) {
      sim_selected_once(cl$n, cl$p, cl$centers, cl$radii, cl$beta, cl$b0, cl$par, t$seeds, cl$min_eff_a)
    } else {
      sim_fixed_balls_block(cl$n, cl$p, cl$centers, cl$radii, cl$beta, cl$b0, t$seeds)
    },
    error = function(e) data.frame(error = conditionMessage(e)))
  if (!is.null(res) && is.data.frame(res) && !"error" %in% names(res)) res$cell <- t$cell
  saveRDS(res, file.path(task_dir, paste0(t$id, ".rds")))
  t$id
}

t0 <- Sys.time()
if (length(todo)) {
  # slow tasks (S4, large n) first
  slow <- vapply(todo, function(t) (cells[[t$cell]]$scen %in% c("S4", "S5")) * cells[[t$cell]]$n, numeric(1))
  todo <- todo[order(-slow)]
  cl <- makeCluster(n_cores)
  clusterEvalQ(cl, { library(rcccd); for (f in list.files("R", "\\.R$", full.names = TRUE)) source(f); NULL })
  clusterExport(cl, c("cells", "task_dir"))
  n_done <- length(tasks) - length(todo)
  chunks <- split(todo, ceiling(seq_along(todo) / (4 * n_cores)))
  for (ch in chunks) {
    invisible(parLapplyLB(cl, ch, run_task))
    n_done <- n_done + length(ch)
    el <- as.numeric(difftime(Sys.time(), t0, units = "hours"))
    frac <- (n_done - (length(tasks) - length(todo))) / length(todo)
    message(sprintf("[%s] %d/%d tasks %5.1f%% | elapsed %.2f h | ETA %.2f h (rough: slow tasks run first)",
                    format(Sys.time(), "%H:%M:%S"), n_done, length(tasks), 100 * n_done / length(tasks),
                    el, if (frac > 0) el * (1 - frac) / frac else NA))
  }
  stopCluster(cl)
}
message(sprintf("Total time: %.2f hours", as.numeric(difftime(Sys.time(), t0, units = "hours"))))

# ---- Summaries ----------------------------------------------------------------------------
f <- list.files(task_dir, "\\.rds$", full.names = TRUE)
res <- lapply(f, readRDS)
n_err <- sum(vapply(res, function(d) is.data.frame(d) && "error" %in% names(d), logical(1)))
if (n_err) warning(n_err, " tasks failed")
res <- Filter(function(d) is.data.frame(d) && !"error" %in% names(d), res)
cell_info <- do.call(rbind, lapply(seq_along(cells), function(i) {
  cl <- cells[[i]]
  data.frame(cell = i, scen = cl$scen, n = cl$n, pi = cl$pi, b = cl$b, par = as.character(cl$par),
             min_eff_a = cl$min_eff_a, b0 = cl$b0)
}))
write.csv(cell_info, file.path(out_dir, "cells.csv"), row.names = FALSE)

fixed <- do.call(rbind, Filter(function(d) "ball" %in% names(d), res))
sel   <- do.call(rbind, Filter(function(d) "any_rejected" %in% names(d), res))
write.csv(fixed, file.path(out_dir, "fixed_raw.csv"), row.names = FALSE)
write.csv(sel, file.path(out_dir, "selected_raw.csv"), row.names = FALSE)

sum_fixed <- do.call(rbind, lapply(split(fixed, fixed$cell), function(d) {
  e <- d[d$estimable, ]
  nul <- e[e$beta_true == 0, ]; alt <- e[e$beta_true != 0, ]
  data.frame(cell = d$cell[1], reps = length(unique(d$seed)),
             estimable = mean(d$estimable),
             size_lrt = mean(nul$p_lrt < 0.05), size_wald = mean(nul$p_wald < 0.05),
             fwer_lrt = holm_null_fwer(d, "p_lrt"), fwer_wald = holm_null_fwer(d, "p_wald"),
             power_lrt = if (nrow(alt)) mean(alt$p_lrt < 0.05) else NA,
             power_wald = if (nrow(alt)) mean(alt$p_wald < 0.05) else NA,
             cover_model = mean(e$cover_model, na.rm = TRUE), cover_hc2 = mean(e$cover_hc2, na.rm = TRUE),
             cover_model_null = mean(nul$cover_model, na.rm = TRUE),
             cover_model_alt = if (nrow(alt)) mean(alt$cover_model, na.rm = TRUE) else NA,
             eff_min_alt = mean(d$eff_minority[d$beta_true != 0]), vif_mean = mean(e$vif, na.rm = TRUE),
             se_alt_median = if (nrow(alt)) stats::median(alt$se) else NA)
}))
sum_fixed <- merge(cell_info, sum_fixed, by = "cell")
write.csv(sum_fixed, file.path(out_dir, "fixed_summary.csv"), row.names = FALSE)

sum_sel <- aggregate(cbind(terms, estimable, rejected, any_rejected) ~ cell, data = sel, FUN = mean)
sum_sel$reps <- aggregate(seed ~ cell, data = sel, FUN = length)$seed
sum_sel <- merge(cell_info, sum_sel, by = "cell")
write.csv(sum_sel, file.path(out_dir, "selected_summary.csv"), row.names = FALSE)

tab_dir <- file.path("submissions", "Journal of Machine Learning Research", "manuscript", "tables")
inference_sim2_tables(sum_fixed, sum_sel, tab_dir)

print(sum_fixed[, setdiff(names(sum_fixed), c("b0", "cell"))], digits = 3, row.names = FALSE)
print(sum_sel[, setdiff(names(sum_sel), c("b0", "cell"))], digits = 3, row.names = FALSE)
