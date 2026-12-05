# Simulation checks of Theorem 1 (sample-split inference; theory_notes.md).
#
# Main procedure: Firth + penalized LRT (+ model-based Wald intervals). Sandwich HC0/HC2/HC3 are
# reported as a sensitivity analysis only.
# Check 1 (size): global null, P(y = 1 | x) = pi constant, so every projection coefficient of a
#   selected term is 0. Per-term rejection rate (target 5%) and family-wise error after Holm
#   (target <= 5%) for the sandwich Wald, model-based Wald and likelihood-ratio tests.
# Check 2 (coverage): a non-logistic truth (minority class = three Gaussian clusters). For a fixed
#   part A, the projection parameter beta* of the selected features is computed on a very large
#   independent sample; the coverage of 95% intervals for beta* is then estimated over repeated
#   part-B samples, for sandwich and model-based standard errors.

# Global-null data: x ~ N(0, I_p), y ~ Bernoulli(pi) independent of x.
sim_null_data <- function(n, p, pi) {
  x <- matrix(stats::rnorm(n * p), n, p, dimnames = list(NULL, paste0("V", seq_len(p))))
  y <- factor(ifelse(stats::runif(n) < pi, "min", "maj"), levels = c("maj", "min"))
  list(x = x, y = y)
}

# Clustered minority: the minority class is an equal mixture of three Gaussian clusters in the
# first two coordinates (sd 0.6, other coordinates N(0, 1)); the majority class is N(0, I_p).
# ir = majority / minority ratio. The true log-odds is not a logistic model in any basis we use.
sim_cluster_data <- function(n, p, ir) {
  n_min <- stats::rbinom(1, n, 1 / (1 + ir))
  x <- matrix(stats::rnorm(n * p), n, p, dimnames = list(NULL, paste0("V", seq_len(p))))
  if (n_min > 0) {
    ctr <- rbind(c(2, 0), c(-1, 1.7), c(-1, -1.7))
    cl <- sample.int(3, n_min, replace = TRUE)
    x[seq_len(n_min), 1:2] <- ctr[cl, ] + matrix(stats::rnorm(2 * n_min, sd = 0.6), n_min, 2)
  }
  y <- factor(c(rep("min", n_min), rep("maj", n - n_min)), levels = c("maj", "min"))
  list(x = x, y = y)
}

# One replicate of check 1: rejections of each test, per term and family-wise (Holm).
sim_size_once <- function(n, p, pi, seed, alpha = 0.05) {
  seed_rng(seed)
  d <- sim_null_data(n, p, pi)
  inf <- tryCatch(cccd_split_inference(d$x, d$y, "pcccd", "rbf", minority = "min", seed = seed),
                  error = function(e) NULL)
  tests <- c(sandwich = "p_sandwich", wald = "p_wald", lrt = "p_lrt")
  if (is.null(inf))   # no term selected on part A: nothing to test, nothing rejected
    return(data.frame(n = n, p = p, pi = pi, seed = seed, test = names(tests),
                      terms = 0, rejected = 0, fwer = 0, row.names = NULL))
  tb <- inf$table
  res <- lapply(tests, function(col) {
    p <- tb[[col]]
    c(terms = sum(!is.na(p)), rejected = sum(p < alpha, na.rm = TRUE),
      fwer = as.numeric(any(stats::p.adjust(p, "holm") < alpha, na.rm = TRUE)))
  })
  data.frame(n = n, p = p, pi = pi, seed = seed, test = names(res), do.call(rbind, res),
             row.names = NULL)
}

# Features of a part-A fit evaluated on new x (intercept + selected bases).
split_features <- function(fit_a, x) {
  z <- standardize_apply(x, fit_a$standardization)
  cbind(1, build_basis(z, fit_a$balls, fit_a$basis)[, fit_a$selected, drop = FALSE])
}

# Manuscript tables for checks 1 and 2 (rates in percent). size_sum: output of the size summary in
# run_inference_sim.R; cov: raw coverage rows (one per part-B replicate and term).
# size_sum_norule: optional size summary of the same check without the information-count rule on A
# (more terms are tested, so it checks the tests themselves); its rates fill the main columns and
# the run with the rule is added as two columns.
inference_sim_tables <- function(size_sum, cov, tab_dir, size_sum_norule = NULL) {
  size_rule <- size_sum
  if (!is.null(size_sum_norule)) size_sum <- size_sum_norule
  src <- "run_inference_sim.R from results/inference_sim"
  pct <- function(x) sprintf("%.1f", 100 * x)
  cells <- unique(size_sum[, c("n", "p", "pi")])
  cells <- cells[order(cells$n, cells$p, cells$pi), ]
  get <- function(cl, test, col, s = size_sum) {
    r <- s[s$n == cl$n & s$p == cl$p & s$pi == cl$pi & s$test == test, ]
    r[[col]]
  }
  two <- !is.null(size_sum_norule)
  rows <- lapply(seq_len(nrow(cells)), function(i) {
    cl <- cells[i, ]
    r <- data.frame(`$n$` = cl$n, `$p$` = cl$p, `$\\pi$` = sprintf("%.1f", cl$pi),
               Terms = sprintf("%.1f", get(cl, "lrt", "terms") / get(cl, "lrt", "reps")),
               `LRT term` = pct(get(cl, "lrt", "per_term_rate")), `LRT FWER` = pct(get(cl, "lrt", "fwer_rate")),
               `Wald term` = pct(get(cl, "wald", "per_term_rate")), `Wald FWER` = pct(get(cl, "wald", "fwer_rate")),
               `HC0 term` = pct(get(cl, "sandwich", "per_term_rate")),
               `HC0 FWER` = pct(get(cl, "sandwich", "fwer_rate")), check.names = FALSE)
    if (two) r[c("Wald term", "HC0 term")] <- NULL          # width: per-term rates for the LRT only
    if (two) {
      r[["Terms "]] <- sprintf("%.1f", get(cl, "lrt", "terms", size_rule) / get(cl, "lrt", "reps", size_rule))
      r[["LRT FWER "]] <- pct(get(cl, "lrt", "fwer_rate", size_rule))
    }
    r
  })
  reps <- unique(size_sum$reps)
  header <- if (two) c("& & & \\multicolumn{5}{c}{No rule on $A$} & \\multicolumn{2}{c}{$m = 10$} \\\\",
                       "\\cmidrule(lr){4-8} \\cmidrule(lr){9-10}") else NULL
  write_latex_table(do.call(rbind, rows), file.path(tab_dir, "inference_size.tex"), source = src,
    size = "footnotesize", header = header,
    caption = sprintf(paste(
      "Size under the global null ($y$ independent of $x$, $P(y = 1) = \\pi$, %d replicates per row):",
      "mean number of tested terms per replicate, rejection rate per term at level 0.05 (LRT term) and",
      "family-wise error rate after Holm's adjustment (FWER), in percent, for the penalised",
      "likelihood-ratio test (LRT), the model-based Wald test and the HC0 sandwich Wald test.%s",
      "Monte Carlo standard error of a FWER of 5\\%%: about %.1f percentage points."),
      max(reps), if (two) paste(" No rule on $A$: selection without the information-count rule, so",
                                "that many terms are tested; $m = 10$: the procedure as recommended.") else "",
      100 * sqrt(0.05 * 0.95 / max(reps))),
    label = "tab:inference_size")

  if (!is.null(cov$eff_b)) cov <- cov[cov$eff_b >= 1, ]   # not estimable on B (Section 5.2)
  cov_cells <- aggregate(cbind(n_terms, cover_model, cover_hc2, cover_hc3, cover_sandwich) ~ n_b + p + ir,
                         data = cov, FUN = mean)
  cov_cells <- cov_cells[order(cov_cells$p, cov_cells$ir, cov_cells$n_b), ]
  tab <- data.frame(`$p$` = cov_cells$p, IR = cov_cells$ir, `$n_B$` = cov_cells$n_b,
                    Terms = sprintf("%.1f", cov_cells$n_terms),
                    Model = pct(cov_cells$cover_model), HC2 = pct(cov_cells$cover_hc2),
                    HC3 = pct(cov_cells$cover_hc3), HC0 = pct(cov_cells$cover_sandwich), check.names = FALSE)
  write_latex_table(tab, file.path(tab_dir, "inference_coverage.tex"), source = src,
    caption = sprintf(paste(
      "Coverage (\\%%) of nominal 95\\%% Wald intervals for the projection parameter $\\beta^*$ under a",
      "non-logistic truth (minority class: three Gaussian clusters; IR: imbalance ratio). Part $A$",
      "($n_A = 1000$) is drawn twice per row; for each draw, coverage is averaged over all selected",
      "terms and %d part-$B$ samples (information-count rule on $A$ with $m = 10$; terms not",
      "estimable on a part-$B$ sample are left out). Terms: mean number of selected terms. Overall: model-based",
      "%.1f, HC2 %.1f, HC3 %.1f, HC0 %.1f."),
      max(cov$rep), 100 * mean(cov$cover_model), 100 * mean(cov$cover_hc2),
      100 * mean(cov$cover_hc3), 100 * mean(cov$cover_sandwich)),
    label = "tab:inference_coverage")
  invisible(NULL)
}

# Check 2 for one setting: fixed part A, beta* from a large sample, coverage over part-B samples.
# As in the main procedure: information-count rule on A (min_eff_a, P-CCCD default 10), and terms
# with effective count sum_B psi < 1 on a part-B sample are not estimable there (eff_b is recorded
# and such terms are left out of the coverage summaries).
sim_coverage_setting <- function(n_a, n_b, p, ir, reps = 300, n_big = 2e5, seed = 1, level = 0.95,
                                 min_eff_a = 10) {
  seed_rng(seed)
  da <- sim_cluster_data(n_a, p, ir)
  fit_a <- cccd_basis_fit(da$x, da$y, "pcccd", "rbf", minority = "min", min_eff = min_eff_a)
  if (!length(fit_a$selected)) return(NULL)
  big <- sim_cluster_data(n_big, p, ir)
  star <- logit_fit(split_features(fit_a, big$x), as.integer(big$y == "min"), firth = FALSE)
  beta_star <- star$coef
  zq <- stats::qnorm(1 - (1 - level) / 2)
  out <- lapply(seq_len(reps), function(r) {
    db <- sim_cluster_data(n_b, p, ir)
    X <- split_features(fit_a, db$x)
    yb <- as.integer(db$y == "min")
    if (qr(X)$rank < ncol(X) || sum(yb) < 2) return(NULL)
    f <- logit_fit(X, yb, firth = TRUE)
    mu <- stats::plogis(drop(X %*% f$coef))
    V_s <- sandwich_vcov(X, yb, mu, f$vcov, "HC0")
    V_2 <- sandwich_vcov(X, yb, mu, f$vcov, "HC2")
    V_3 <- sandwich_vcov(X, yb, mu, f$vcov, "HC3")
    se_m <- sqrt(pmax(diag(f$vcov), 0))
    se_s <- sqrt(pmax(diag(V_s), 0))
    se_2 <- sqrt(pmax(diag(V_2), 0))
    se_3 <- sqrt(pmax(diag(V_3), 0))
    k <- -1                                   # coefficients of the selected terms only
    data.frame(rep = r, term = seq_along(beta_star)[k], n_min_b = sum(yb), eff_b = colSums(X)[k],
               cover_sandwich = abs(f$coef[k] - beta_star[k]) <= zq * se_s[k],
               cover_hc2      = abs(f$coef[k] - beta_star[k]) <= zq * se_2[k],
               cover_hc3      = abs(f$coef[k] - beta_star[k]) <= zq * se_3[k],
               cover_model    = abs(f$coef[k] - beta_star[k]) <= zq * se_m[k],
               ratio_se = se_s[k] / se_m[k])
  })
  out <- do.call(rbind, out)
  if (is.null(out)) return(NULL)
  cbind(data.frame(n_a = n_a, n_b = n_b, p = p, ir = ir, seed = seed,
                   n_terms = length(fit_a$selected), star_converged = star$converged), out)
}
