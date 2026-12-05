# Cross-check of the part-B inference (Firth refit + profile penalised LRT with the full-model
# penalty, refit_terms() in R/inference.R) against the reference implementation logistf
# (Heinze and Schemper 2002; pl = TRUE gives the same penalised LRT per coefficient).
# Uses the cached case-study fits and the banana fits. Writes results/logistf_check.csv.

library(logistf)
for (f in list.files("R", "[.]R$", full.names = TRUE)) source(f)

check_one <- function(inf, x, y, label) {
  z_b <- standardize_apply(as.matrix(x)[inf$idx_b, , drop = FALSE], inf$fit_a$standardization)
  B <- build_basis(z_b, inf$fit_a$balls, inf$basis)[, inf$fit_a$selected, drop = FALSE]
  y01 <- as_y01(factor(y)[inf$idx_b], inf$minority)
  ok <- !is.na(inf$table$beta)                       # terms estimable on B
  d <- data.frame(y = y01, B[, ok, drop = FALSE]); names(d) <- c("y", paste0("t", which(ok)))
  t0 <- Sys.time()
  lf <- logistf(y ~ ., data = d, firth = TRUE, pl = TRUE,
                control = logistf.control(maxit = 500, maxstep = 5),
                plcontrol = logistpl.control(maxit = 500))
  cat(sprintf("%-22s %3d terms, n_B = %5d, logistf %.1f s\n", label, sum(ok), nrow(d),
              as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  data.frame(fit = label, term = inf$table$term[ok],
             beta_ours = inf$table$beta[ok], beta_logistf = unname(coef(lf)[-1]),
             p_ours = inf$table$p_lrt[ok], p_logistf = unname(lf$prob[-1]))
}

sets <- load_benchmark()
res <- list()
for (nm in c("SAheart", "pulsar_stars")) {
  inf <- readRDS(file.path("results", "case_study", paste0(nm, "_inference.rds")))
  res[[nm]] <- check_one(inf, sets[[nm]]$x, sets[[nm]]$y, nm)
}
d <- load_banana()
for (src in c("pcccd", "rwcccd")) {
  inf <- cccd_split_inference(d$x, d$y, src, "rbf", minority = d$minority, seed = 2026,
                              min_eff_a = if (src == "pcccd") 10 else 0)
  res[[src]] <- check_one(inf, d$x, d$y, paste0("banana_", src))
}
res <- do.call(rbind, res); rownames(res) <- NULL
res$abs_diff_beta <- abs(res$beta_ours - res$beta_logistf)
res$abs_diff_p <- abs(res$p_ours - res$p_logistf)
write.csv(res, file.path("results", "logistf_check.csv"), row.names = FALSE)
summ <- do.call(rbind, lapply(split(res, res$fit), function(r) data.frame(
  fit = r$fit[1], terms = nrow(r), max_abs_diff_beta = max(r$abs_diff_beta),
  max_abs_diff_p = max(r$abs_diff_p),
  same_decision_005 = mean((r$p_ours < 0.05) == (r$p_logistf < 0.05)))))
print(summ, digits = 3)
write.csv(summ, file.path("results", "logistf_check_summary.csv"), row.names = FALSE)
cat("Done.\n")
