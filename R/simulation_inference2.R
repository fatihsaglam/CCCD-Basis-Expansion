# Second simulation study of the inference procedure (manuscript Section 5.5): balls of interest
# with a known logistic truth (A3 holds) for size, power and coverage; near-duplicate balls (A4);
# small balls with few minority cases (A6); and the power of the full split procedure with balls
# selected on part A.

# Inputs x ~ N(0, I_p). True log-odds b0 + sum_k beta_k exp(-||x - c_k||^2 / (2 r_k^2)), so with the
# standardisation fixed at (0, 1) the tested features equal the true ones and A3 holds exactly.
# Centres are given in the first coordinates and padded with zeros up to p.
pad_centers <- function(centers, p) {
  centers <- as.matrix(centers)
  cbind(centers, matrix(0, nrow(centers), p - ncol(centers)))
}

truth_features <- function(x, centers, radii) exp(-scaled_distance(x, pad_centers(centers, ncol(x)), radii)^2 / 2)

sim_truth_data <- function(n, p, centers, radii, beta, b0) {
  x <- matrix(stats::rnorm(n * p), n, p, dimnames = list(NULL, paste0("V", seq_len(p))))
  eta <- b0 + drop(truth_features(x, centers, radii) %*% beta)
  y01 <- as.integer(stats::runif(n) < stats::plogis(eta))
  list(x = x, y = factor(ifelse(y01 == 1, "min", "maj"), levels = c("maj", "min")))
}

# Intercept that gives a minority rate pi (Monte Carlo over x).
intercept_for_rate <- function(pi, p, centers, radii, beta, n_mc = 2e5, seed = 1) {
  seed_rng(seed)
  x <- matrix(stats::rnorm(n_mc * p), n_mc, p)
  s <- drop(truth_features(x, centers, radii) %*% beta)
  stats::uniroot(function(b0) mean(stats::plogis(b0 + s)) - pi, c(-30, 30))$root
}

# One replicate with given balls of interest (no split: the balls do not depend on the data).
# One row per ball: estimate, model-based and HC2 standard errors, LRT and Wald p-values, coverage
# of the true coefficient, effective minority count and VIF.
sim_fixed_balls_once <- function(n, p, centers, radii, beta, b0, seed, level = 0.95) {
  seed_rng(seed)
  d <- sim_truth_data(n, p, centers, radii, beta, b0)
  if (sum(d$y == "min") < 2) return(NULL)
  bi <- tryCatch(ball_inference(d$x, d$y, ball_set(pad_centers(centers, p), radii), minority = "min",
                                split = FALSE, sandwich_type = "HC2", level = level,
                                standardization = list(center = rep(0, p), scale = rep(1, p))),
                 error = function(e) NULL)
  if (is.null(bi)) return(NULL)
  t <- bi$table; dg <- bi$diagnostics
  zq <- stats::qnorm(1 - (1 - level) / 2)
  data.frame(seed = seed, ball = seq_along(radii), beta_true = beta, estimable = dg$estimable,
             beta = t$beta, se = t$se, se_hc2 = t$se_sandwich, p_lrt = t$p_lrt, p_wald = t$p_wald,
             cover_model = abs(t$beta - beta) <= zq * t$se,
             cover_hc2 = abs(t$beta - beta) <= zq * t$se_sandwich,
             eff_minority = dg$eff_minority, vif = dg$vif, n_minority = bi$model$n_minority)
}

# Several replicates of one setting (one task of the simulation script).
sim_fixed_balls_block <- function(n, p, centers, radii, beta, b0, seeds) {
  do.call(rbind, lapply(seeds, function(s) sim_fixed_balls_once(n, p, centers, radii, beta, b0, s)))
}

# One replicate of the full procedure: balls and selection on part A, tests on part B.
sim_selected_once <- function(n, p, centers, radii, beta, b0, ball_source, seed, min_eff_a = 0) {
  seed_rng(seed)
  d <- sim_truth_data(n, p, centers, radii, beta, b0)
  inf <- tryCatch(cccd_split_inference(d$x, d$y, ball_source, "rbf", minority = "min", seed = seed,
                                       min_eff_a = min_eff_a),
                  error = function(e) NULL)
  if (is.null(inf)) return(data.frame(seed = seed, terms = 0, estimable = 0, rejected = 0, any_rejected = 0))
  tb <- inf$table
  data.frame(seed = seed, terms = nrow(tb), estimable = sum(!is.na(tb$p_lrt)),
             rejected = sum(tb$p_adj < 0.05, na.rm = TRUE),
             any_rejected = as.numeric(any(tb$p_adj < 0.05, na.rm = TRUE)))
}

# Manuscript tables of the second simulation (rates in percent), from the summaries written by
# run_inference_sim2.R.
inference_sim2_tables <- function(sum_fixed, sum_sel, tab_dir) {
  src <- "run_inference_sim2.R from results/inference_sim2"
  pct <- function(x) ifelse(is.na(x), "--", sprintf("%.1f", 100 * x))
  reps <- max(sum_fixed$reps)
  mcse <- 100 * sqrt(0.05 * 0.95 / reps)

  s1 <- sum_fixed[sum_fixed$scen == "S1", ]
  s1 <- s1[order(s1$b, s1$n, s1$pi), ]
  write_latex_table(data.frame(
    `$b$` = sprintf("%.1f", s1$b), `$n$` = s1$n, `$\\pi$` = sprintf("%.1f", s1$pi),
    `Size` = pct(s1$size_lrt), FWER = pct(s1$fwer_lrt), Power = pct(s1$power_lrt),
    `Cov.\\ model` = pct(s1$cover_model), `Cov.\\ HC2` = pct(s1$cover_hc2), check.names = FALSE),
    file.path(tab_dir, "inference_fixed.tex"), source = src, size = "footnotesize",
    caption = sprintf(paste(
      "Balls of interest under a correct logistic model (%d replicates per row): four fixed balls,",
      "two with log odds factor $b$ and two null. Size: rejection rate of the null balls (penalised LRT,",
      "level 0.05); FWER: Holm family-wise error over the null balls; Power: rejection rate of the",
      "balls with effect; coverage of 95\\%% model-based and HC2 Wald intervals for all four",
      "coefficients. In percent; Monte Carlo standard error of a 5\\%% rate: %.1f points."), reps, mcse),
    label = "tab:inference_fixed")

  v <- sum_fixed[sum_fixed$scen %in% c("S2", "S3"), ]
  v$par_num <- as.numeric(v$par)
  v <- v[order(v$scen, -v$par_num, v$n), ]
  write_latex_table(data.frame(
    Violation = ifelse(v$scen == "S2", "(A4)", "(A6)"),
    Setting = ifelse(v$scen == "S2", sprintf("$\\delta = %g$", v$par_num), sprintf("$r = %g$", v$par_num)),
    `$n$` = v$n, VIF = sprintf("%.1f", v$vif_mean), `Eff.\\ min.` = sprintf("%.1f", v$eff_min_alt),
    Size = pct(v$size_lrt), Power = pct(v$power_lrt), `Cov.\\ model` = pct(v$cover_model),
    `Cov.\\ HC2` = pct(v$cover_hc2), check.names = FALSE),
    file.path(tab_dir, "inference_violations.tex"), source = src, size = "footnotesize",
    align = "llrrrrrrr",
    caption = sprintf(paste(
      "Violations of (A4) and (A6) (%d replicates per row). (A4): a ball with log odds factor 1 and a",
      "null copy whose centre is shifted by $\\delta$. (A6): a ball with log odds factor 1 and a null ball,",
      "both of radius $r$ (minority rate 0.1). VIF: mean variance inflation factor; Eff.\\ min.: mean",
      "effective number of minority observations in the ball with effect; other columns as in",
      "Table~\\ref{tab:inference_fixed}."), reps),
    label = "tab:inference_violations")

  # One row per (balls, b, n); one group of columns per effective-count threshold on A.
  thr <- sort(unique(sum_sel$min_eff_a))
  key <- unique(sum_sel[, c("par", "b", "n")])
  key <- key[order(key$par, key$b, key$n), ]
  s4 <- data.frame(Balls = ifelse(key$par == "pcccd", "\\pcccd", "\\rwcccd"), `$b$` = sprintf("%.0f", key$b),
                   `$n$` = key$n, check.names = FALSE)
  for (m in thr) {
    s <- sum_sel[sum_sel$min_eff_a == m, ]
    s <- s[match(paste(key$par, key$b, key$n), paste(s$par, s$b, s$n)), ]
    s4[[sprintf("Sel.%g", m)]] <- sprintf("%.1f", s$terms)
    s4[[sprintf("Est.%g", m)]] <- sprintf("%.1f", s$estimable)
    s4[[sprintf("Rej.%g", m)]] <- pct(s$any_rejected)
  }
  names(s4)[-(1:3)] <- rep(c("Sel.", "Est.", "Rej."), length(thr))
  grp <- 3 + 3 * (seq_along(thr) - 1)
  header <- c(paste0(" & & & ", paste(sprintf("\\multicolumn{3}{c}{Min.\\ count on $A$: %g}", thr),
                                       collapse = " & "), " \\\\"),
              paste(sprintf("\\cmidrule(lr){%d-%d}", grp + 1, grp + 3), collapse = " "))
  write_latex_table(s4, header = header,
    file.path(tab_dir, "inference_selected.tex"), source = src, size = "footnotesize",
    caption = sprintf(paste(
      "The full procedure (selection with Gaussian bases on $A$, tests on $B$; %d replicates per row,",
      "the same data for every threshold) under the truth of Table~\\ref{tab:inference_fixed} with",
      "minority rate 0.1. Min.\\ count on $A$: candidate balls with a smaller information count",
      "$\\sum_{i \\in A} \\psi_k(x_i)^2$ are not offered to the selection (0: no restriction). Sel., Est.: mean numbers of selected and estimable terms; Rej.: percentage",
      "of replicates with at least one Holm-adjusted rejection (the family-wise error when $b = 0$)."),
      max(sum_sel$reps)),
    label = "tab:inference_selected")
  invisible(NULL)
}

# Holm family-wise rejection of the null balls of each replicate.
holm_null_fwer <- function(d, pcol) {
  per_rep <- lapply(split(d, d$seed), function(r) {
    adj <- stats::p.adjust(r[[pcol]], "holm")
    any(adj[r$beta_true == 0] < 0.05, na.rm = TRUE)
  })
  mean(unlist(per_rep))
}
