# Inference for balls chosen by the analyst ("balls of interest", Section 5.2 of the manuscript):
# CCCD cover balls of part A or user-defined balls, tested on data not used to define them, with
# the diagnostics of Table "diagnostics" (assumptions A3-A6).

# A set of balls: centres (one row per ball, on the original scale of x), radii in standard-deviation
# units of the standardisation used for inference, optional class labels and names.
ball_set <- function(centers, radii, label = NA_character_, name = NULL, source = "user") {
  centers <- as.matrix(centers)
  if (length(radii) == 1) radii <- rep(radii, nrow(centers))
  stopifnot(length(radii) == nrow(centers), all(is.finite(radii)), all(radii > 0))
  if (is.null(name)) name <- paste0("ball", seq_len(nrow(centers)))
  structure(list(centers = centers, radii = as.numeric(radii),
                 label = rep_len(as.character(label), nrow(centers)), name = as.character(name),
                 source = source),
            class = "ball_set")
}

subset_ball_set <- function(bs, keep) {
  if (is.logical(keep)) keep <- which(keep)
  ball_set(bs$centers[keep, , drop = FALSE], bs$radii[keep], bs$label[keep], bs$name[keep], bs$source)
}

# CCCD cover balls of (x, y) with both classes: centres on the original scale, radii in SD units of
# the standardisation of x (the units in which the method measures distances). Uses the labels.
cccd_cover_balls <- function(x, y, source = c("rwcccd", "pcccd"), cccd_args = list()) {
  source <- match.arg(source)
  x <- as.matrix(x)
  st <- standardize_fit(x)
  b <- get_cccd_balls(standardize_apply(x, st), factor(y), source, cccd_args)
  ctr <- sweep(sweep(b$centers, 2, st$scale, "*"), 2, st$center, "+")
  colnames(ctr) <- colnames(x)
  ball_set(ctr, b$radii, label = b$class, name = paste0(source, "_", seq_along(b$radii)),
           source = source)
}

# Hosmer-Lemeshow goodness-of-fit test with g groups of fitted probabilities (df = groups - 2).
hosmer_lemeshow <- function(y, p, g = 10) {
  br <- unique(stats::quantile(p, seq(0, 1, length.out = g + 1)))
  if (length(br) < 4) return(c(statistic = NA_real_, df = NA_real_, p = NA_real_))
  grp <- cut(p, br, include.lowest = TRUE)
  o <- tapply(y, grp, sum); e <- tapply(p, grp, sum); n <- tapply(p, grp, length)
  stat <- sum((o - e)^2 / (e * (1 - e / n)))
  df <- nlevels(grp) - 2
  c(statistic = stat, df = df, p = stats::pchisq(stat, df, lower.tail = FALSE))
}

# Variance inflation factor of each column of Psi (NA for a single or constant column).
basis_vif <- function(Psi) {
  Psi <- as.matrix(Psi)
  out <- rep(NA_real_, ncol(Psi))
  ok <- apply(Psi, 2, stats::sd) > 0
  if (sum(ok) >= 2) {
    v <- tryCatch(diag(solve(stats::cor(Psi[, ok, drop = FALSE]))), error = function(e) rep(Inf, sum(ok)))
    out[ok] <- v
  }
  out
}

# Tests and intervals for the odds factors exp(beta_k) of q given balls.
#   balls: "pcccd" / "rwcccd" (cover balls of part A; needs split = TRUE because they use the
#          labels), or a ball_set (e.g. from ball_set() or cccd_cover_balls() on other data).
#   split: TRUE = stratified split; balls (if CCCD) and the standardisation come from part A and
#          the tests use part B. FALSE = everything on the full sample; valid only if the balls were
#          defined without the labels of this sample (assumption A1).
#   select: optional function(ball_set) returning the indices of the balls to keep, applied to the
#          part-A balls before part B is looked at (e.g. the largest balls).
#   basis: "rbf" exp(-rho^2/2) or "inner" max(0, 1 - rho), the features of Theorem 1.
#   standardization: optional list(center, scale) fixing the units of the radii (e.g. known
#          scales); by default estimated on part A (split) or on the whole sample.
# Main test: profile penalised LRT after a Firth refit, model-based Wald intervals, Holm.
ball_inference <- function(x, y, balls, minority = NULL, split = TRUE, frac_a = 0.5, seed = 1,
                           select = NULL, basis = c("rbf", "inner"), level = 0.95, p_adjust = "holm",
                           refit = c("firth", "ml"), test = c("lrt", "wald", "sandwich"),
                           sandwich_type = c("HC2", "HC0", "HC3"), min_eff = 1, cccd_args = list(),
                           standardization = NULL, eps_support = 0.05) {
  basis <- match.arg(basis); test <- match.arg(test); sandwich_type <- match.arg(sandwich_type)
  firth <- match.arg(refit) == "firth"
  x <- as.matrix(x)
  if (is.null(colnames(x))) colnames(x) <- paste0("V", seq_len(ncol(x)))
  y <- factor(y)
  if (is.null(minority)) minority <- minority_label(y)
  cover <- is.character(balls)
  if (cover) {
    balls <- match.arg(balls, c("rwcccd", "pcccd"))
    if (!split) stop("CCCD cover balls use the class labels: split = TRUE is required (A1).")
  }

  if (split) {
    idx_a <- stratified_split(y, frac_a, seed)
    idx_d <- setdiff(seq_along(y), idx_a)
  } else {
    idx_a <- integer(0)
    idx_d <- seq_along(y)
  }
  st <- if (!is.null(standardization)) standardization else
    standardize_fit(if (split) x[idx_a, , drop = FALSE] else x)
  if (cover && !is.null(standardization)) stop("CCCD cover balls are built in estimated SD units.")
  bs <- if (cover) cccd_cover_balls(x[idx_a, , drop = FALSE], y[idx_a], balls, cccd_args) else balls
  if (!inherits(bs, "ball_set")) bs <- ball_set(bs$centers, bs$radii, bs$label, bs$name)
  if (!is.null(select)) bs <- subset_ball_set(bs, if (is.function(select)) select(bs) else select)
  if (length(bs$radii) == 0) stop("No balls to test.")
  if (ncol(bs$centers) != ncol(x)) stop("Ball centres must have one column per input.")
  if (is.null(colnames(bs$centers))) colnames(bs$centers) <- colnames(x)

  # Features on the inference data (part B, or the whole sample without split)
  z_d <- standardize_apply(x[idx_d, , drop = FALSE], st)
  rho <- scaled_distance(z_d, standardize_apply(bs$centers, st), bs$radii)
  Psi <- if (basis == "rbf") exp(-rho^2 / 2) else pmax(1 - rho, 0)
  colnames(Psi) <- bs$name
  y_d <- as_y01(y[idx_d], minority)

  r <- refit_terms(Psi, y_d, firth = firth, min_eff = min_eff, sandwich_type = sandwich_type)
  zq <- stats::qnorm(1 - (1 - level) / 2)
  se_ci <- if (test == "sandwich") r$se_sand else r$se
  p_use <- switch(test, sandwich = r$p_sand, wald = r$p_wald, lrt = r$p_lrt)

  tab <- data.frame(ball = bs$name, label = bs$label, radius_sd = bs$radii, bs$centers,
                    beta = r$beta, se = r$se, se_sandwich = r$se_sand,
                    OR = exp(r$beta), OR_lo = exp(r$beta - zq * se_ci), OR_hi = exp(r$beta + zq * se_ci),
                    p_lrt = r$p_lrt, p_wald = r$p_wald, p_sandwich = r$p_sand, check.names = FALSE)
  zc <- standardize_apply(bs$centers, st)
  rho_c <- scaled_distance(zc, zc, bs$radii)
  Bc <- if (basis == "rbf") exp(-rho_c^2 / 2) else pmax(1 - rho_c, 0)
  tab <- cbind(tab, centre_probability(Bc, r, level, V = if (test == "sandwich") r$V_sand else r$full$vcov))
  tab$p <- p_use
  tab$p_adj <- stats::p.adjust(p_use, method = p_adjust)   # non-estimable balls (NA) not counted
  rownames(tab) <- NULL

  # Diagnostics (Table "diagnostics"): A6 effective and crude class counts, A4 VIF, A5 Firth vs ML.
  est <- r$est
  Xk <- cbind(1, Psi)[, r$keep_cols, drop = FALSE]
  ml <- if (firth) logit_fit(Xk, y_d, firth = FALSE, maxit = 100) else r$full
  beta_ml <- rep(NA_real_, ncol(Psi)); beta_ml[est] <- ml$coef[-1]
  vif <- rep(NA_real_, ncol(Psi)); vif[est] <- basis_vif(Psi[, est, drop = FALSE])
  inside <- rho <= 1
  diag_tab <- data.frame(
    ball = bs$name, estimable = seq_len(ncol(Psi)) %in% est,
    n_in_minority = colSums(inside & y_d == 1), n_in_majority = colSums(inside & y_d == 0),
    eff_minority = colSums(Psi * y_d), eff_majority = colSums(Psi * (1 - y_d)),
    vif = vif, beta = r$beta, beta_ml = beta_ml, row.names = NULL)
  sc <- Xk / rep(sqrt(colSums(Xk^2)), each = nrow(Xk))     # column-scaled design
  hl <- hosmer_lemeshow(y_d, r$mu)
  m <- length(est)
  model_diag <- list(
    n = length(y_d), n_minority = sum(y_d), n_majority = sum(1 - y_d), balls = ncol(Psi),
    estimable = m, events_per_term = if (m > 0) min(sum(y_d), sum(1 - y_d)) / m else NA_real_,
    condition_number = kappa(sc, exact = TRUE), hl_statistic = hl[["statistic"]], hl_df = hl[["df"]],
    hl_p = hl[["p"]], firth_converged = r$full$converged,
    ml_converged = ml$converged, ml_max_abs_beta = max(abs(ml$coef[-1]), 0),
    baseline_prob = stats::plogis(r$full$coef[1]),
    support = support_summary(Psi[, est, drop = FALSE], eps_support, level))

  coef <- rep(0, ncol(Psi) + 1); coef[r$keep_cols] <- r$full$coef
  structure(list(table = tab, diagnostics = diag_tab, model = model_diag, balls = bs,
                 standardization = st, coef = coef, basis = basis, split = split,
                 idx_a = idx_a, idx_d = idx_d, minority = minority, level = level,
                 p_adjust = p_adjust, test = test, sandwich_type = sandwich_type,
                 refit = if (firth) "firth" else "ml"),
            class = "ball_inference")
}

print.ball_inference <- function(x, digits = 3, ...) {
  md <- x$model
  cat(sprintf("Inference for %d balls (%s) | basis: %s | %s | n = %d (minority %d) | refit: %s\n",
              md$balls, x$balls$source, x$basis,
              if (x$split) sprintf("split: n_A = %d, tests on part B", length(x$idx_a)) else "no split",
              md$n, md$n_minority, x$refit))
  cat(sprintf("Estimable: %d of %d | test: %s | %s-adjusted p < 0.05: %d\n", md$estimable, md$balls,
              x$test, x$p_adjust, sum(x$table$p_adj < 0.05, na.rm = TRUE)))
  show <- x$table[, c("ball", "label", "radius_sd", "beta", "OR", "OR_lo", "OR_hi", "prob_centre",
                      "prob_centre_lo", "prob_centre_hi", "p_adj")]
  num <- vapply(show, is.numeric, logical(1))
  show[num] <- lapply(show[num], signif, digits)
  print(show, row.names = FALSE)
  cat(sprintf(paste("Diagnostics: events per term %.1f | condition number %.3g | Hosmer-Lemeshow p = %.3g",
                    "| ML converged: %s (max |beta| %.3g)\n"),
              md$events_per_term, md$condition_number, md$hl_p, md$ml_converged, md$ml_max_abs_beta))
  s <- md$support
  cat(sprintf("Baseline probability %.3g | support (max psi >= %g): %d of %d outside, P(outside) <= %.3g\n",
              md$baseline_prob, s$eps, s$n_outside, s$n, s$upper))
  invisible(x)
}

predict.ball_inference <- function(object, newdata, ...) {
  z <- standardize_apply(as.matrix(newdata), object$standardization)
  rho <- scaled_distance(z, standardize_apply(object$balls$centers, object$standardization),
                         object$balls$radii)
  Psi <- if (object$basis == "rbf") exp(-rho^2 / 2) else pmax(1 - rho, 0)
  stats::plogis(drop(cbind(1, Psi) %*% object$coef))
}
