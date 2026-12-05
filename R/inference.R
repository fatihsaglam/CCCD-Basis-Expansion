# Split-sample inference for the CCCD basis expansion model.
#
# Part A (stratified, fraction frac_a): standardization, CCCD balls and MARS-type selection.
# Part B: the selected bases, built with part-A balls and standardization, are refitted by a
# logistic regression (Firth's bias-reduced estimator by default, ordinary ML with refit = "ml").
# Part B played no role in the selection, so inference on part B is conditional on a fixed model.
# Default (test = "lrt"): Firth refit with penalized likelihood-ratio tests and model-based Wald
# intervals, valid when the logistic model with the selected bases is adequate.
# Optional robustness check (test = "sandwich"): if the model is only an approximation, the
# coefficients estimate the projection parameter (White 1982, Buja et al. 2019) and sandwich
# (HC0 or HC3) Wald tests and intervals target it. Not part of the main procedure.
#
# Interpretation (multiplicative decomposition of the odds):
#   odds(x) = exp(b0) * prod_k exp(b_k * phi_k(x)),
# so ball k multiplies the minority odds by exp(b_k) at its centre (phi_k = 1); the factor fades
# towards the boundary (RBF: exp(0.61 b_k) at rho = 1) and is exactly 1 outside the ball for the
# inner ball-hinge.

# Logistic regression by (penalized) maximum likelihood with a Newton / step-halving algorithm.
# firth = TRUE: Firth's bias-reduced estimator (Heinze & Schemper 2002, Stat. Med. 21, 2409-2419),
# maximizing loglik + 0.5 log det I(beta); estimates stay finite under (quasi-)separation.
# X includes the intercept column. Returns coefficients, covariance I^{-1} and the (penalized)
# log-likelihood, which gives (penalized) likelihood-ratio tests. Converged when the Newton
# decrement score' I^{-1} score (twice the predicted gain of a full step) is below tol.
logit_fit <- function(X, y, firth = TRUE, maxit = 500, tol = 1e-6, fixed = integer(0)) {
  # fixed: columns of X whose coefficients are held at 0. With firth = TRUE the penalty is always
  # computed from the information matrix of the FULL design X (profile penalized likelihood,
  # Heinze & Schemper 2002), which is what makes the penalized likelihood-ratio test valid.
  # Refitting the reduced design with its own penalty adds about log(n) to the statistic.
  X <- as.matrix(X)
  p <- ncol(X)
  free <- setdiff(seq_len(p), fixed)
  pl <- function(b) {
    eta <- drop(X %*% b)
    ll <- sum(y * eta - log1p(exp(-abs(eta))) - pmax(eta, 0))
    if (!firth) return(ll)
    mu <- stats::plogis(eta)
    I <- crossprod(X, X * (mu * (1 - mu)))
    ld <- determinant(I, logarithm = TRUE)
    ll + 0.5 * as.numeric(ld$modulus)
  }
  beta <- rep(0, p)
  beta[free[1]] <- if (1 %in% free) stats::qlogis(min(max(mean(y), 1e-3), 1 - 1e-3)) else 0
  if (!(1 %in% free)) beta[free[1]] <- 0
  cur <- pl(beta)
  converged <- FALSE
  for (it in seq_len(maxit)) {
    mu <- stats::plogis(drop(X %*% beta))
    w <- pmax(mu * (1 - mu), 1e-12)
    U <- y - mu
    if (firth) {
      I <- crossprod(X, X * w)
      Iinv <- tryCatch(solve(I), error = function(e) MASS_ginv(I))
      U <- U + rowSums((X %*% Iinv) * X) * w * (0.5 - mu)   # hat values of the full design
    }
    Xf <- X[, free, drop = FALSE]
    If <- crossprod(Xf, Xf * w)
    Ifinv <- tryCatch(solve(If), error = function(e) MASS_ginv(If))
    score <- drop(crossprod(Xf, U))
    step_f <- drop(Ifinv %*% score)
    decrement <- sum(score * step_f)            # Newton decrement: predicted gain x 2
    if (decrement < tol) { converged <- TRUE; break }
    step <- rep(0, p); step[free] <- step_f
    new <- beta + step
    val <- pl(new)
    h <- 0
    while ((!is.finite(val) || val < cur - 1e-10) && h < 40) {
      step <- step / 2; new <- beta + step; val <- pl(new); h <- h + 1
    }
    beta <- new
    cur <- val
  }
  mu <- stats::plogis(drop(X %*% beta))
  I <- crossprod(X, X * pmax(mu * (1 - mu), 1e-12))
  list(coef = beta, vcov = tryCatch(solve(I), error = function(e) MASS_ginv(I)),
       loglik = cur, converged = converged, iter = it, firth = firth)
}

# Sandwich covariance of a logistic fit: Ib %*% J %*% Ib with Ib = I^{-1} (bread) and
# J = sum_i x_i x_i' (y_i - mu_i)^2 / (1 - h_i)^k, k = 0 (HC0, White 1982), 1 (HC2) or 2 (HC3);
# HC2 and HC3 are small-sample corrections that inflate the residuals of high-leverage points.
# h_i = w_i x_i' I^{-1} x_i are the diagonal elements of the weighted hat matrix, w_i = mu_i (1 - mu_i).
# Used only for sensitivity analyses, not by the main inference procedure.
sandwich_vcov <- function(X, y, mu, Ib, type = c("HC0", "HC2", "HC3")) {
  type <- match.arg(type)
  r2 <- (y - mu)^2
  if (type != "HC0") {
    h <- rowSums((X %*% Ib) * X) * mu * (1 - mu)
    r2 <- r2 / pmax(1 - h, 1e-8)^switch(type, HC2 = 1, HC3 = 2)
  }
  Ib %*% crossprod(X, X * r2) %*% Ib
}

MASS_ginv <- function(A) {
  s <- svd(A)
  d <- ifelse(s$d > max(dim(A)) * max(s$d) * .Machine$double.eps, 1 / s$d, 0)
  s$v %*% (d * t(s$u))
}

stratified_split <- function(y, frac_a = 0.5, seed = 1) {
  seed_rng(seed)
  a <- unlist(lapply(split(seq_along(y), y), function(i) i[sample.int(length(i), round(frac_a * length(i)))]))
  sort(a)
}

# Refit of fixed terms (columns of B, no intercept) on data that played no role in choosing them:
# Firth (or ML) logistic fit, profile penalized likelihood-ratio test per term, model-based and
# sandwich standard errors. Shared by cccd_split_inference() and ball_inference().
# Terms that cannot be estimated are reported as NA and are left out of the fit:
# (i) (near-)empty columns: a ball that no observation of these data comes near. Its effective
#     count sum_i psi_k(x_i) is below min_eff (default: less than one observation's worth of basis
#     mass); the coefficient is then not identified in practice, qr()'s relative tolerance does not
#     flag it, and the Wald statistic degenerates (huge beta, tiny or zero se),
# (ii) terms that are exactly collinear with the others.
refit_terms <- function(B, y01, firth = TRUE, min_eff = 1, sandwich_type = "HC0") {
  B <- as.matrix(B)
  X <- cbind(1, B)
  empty <- colSums(abs(B)) < min_eff
  cand <- c(1, 1 + which(!empty))
  q <- qr(X[, cand, drop = FALSE])
  keep_cols <- sort(cand[q$pivot[seq_len(q$rank)]])
  if (!1 %in% keep_cols) keep_cols <- sort(c(1, keep_cols[-length(keep_cols)]))
  est <- keep_cols[-1] - 1                       # estimable terms (indices into the columns of B)
  Xk <- X[, keep_cols, drop = FALSE]
  full <- logit_fit(Xk, y01, firth = firth)

  # (Penalized) likelihood-ratio test for each estimable term: constrained fit with the full penalty.
  lr <- vapply(seq_along(est), function(j) {
    red <- logit_fit(Xk, y01, firth = firth, fixed = j + 1)
    max(2 * (full$loglik - red$loglik), 0)
  }, numeric(1))

  mu <- stats::plogis(drop(Xk %*% full$coef))
  V_sand <- sandwich_vcov(Xk, y01, mu, full$vcov, sandwich_type)

  m <- ncol(B)
  beta <- se <- se_sand <- p_wald <- p_sand <- p_lrt <- rep(NA_real_, m)
  beta[est] <- full$coef[-1]
  # A non-positive variance is a numerical failure, not a zero standard error: report NA.
  safe_se <- function(v) ifelse(is.finite(v) & v > 0, sqrt(pmax(v, 0)), NA_real_)
  se[est] <- safe_se(diag(full$vcov)[-1])
  se_sand[est] <- safe_se(diag(V_sand)[-1])
  p_wald[est] <- 2 * stats::pnorm(-abs(beta[est] / se[est]))
  p_sand[est] <- 2 * stats::pnorm(-abs(beta[est] / se_sand[est]))
  p_lrt[est] <- stats::pchisq(lr, df = 1, lower.tail = FALSE)
  list(est = est, keep_cols = keep_cols, empty = empty, full = full, mu = mu, V_sand = V_sand,
       beta = beta, se = se, se_sand = se_sand, p_wald = p_wald, p_sand = p_sand, p_lrt = p_lrt)
}

# Support of a model (manuscript Section 4): S_eps = {x : max_k psi_k(x) >= eps}. Outside S_eps the
# linear predictor is within eps * sum|beta_k| of the intercept, so the model says nothing specific
# about x there. B: basis values (no intercept) on data independent of the balls (part B), so the
# number of points outside S_eps is Binomial(n, q) and the one-sided Clopper-Pearson bound is an
# exact upper confidence bound for the population mass q = P(X outside S_eps).
support_summary <- function(B, eps = 0.05, level = 0.95) {
  B <- as.matrix(B)
  mx <- if (ncol(B)) apply(B, 1, max) else rep(0, nrow(B))
  n <- length(mx); k <- sum(mx < eps)
  list(eps = eps, n = n, n_outside = k, frac_outside = k / n, level = level,
       upper = if (k < n) stats::qbeta(level, k + 1, n - k) else 1)
}

# Held-out (test-set) bound for a classifier that does not depend on the evaluation data (manuscript
# Section 4): with p >= threshold predicting the minority class, the error counts of each class are
# binomial, and one-sided Clopper-Pearson bounds at level 1 - alpha/2 per class give, by the union
# bound, an upper confidence bound of level 1 - alpha for the balanced error (1 - BACC).
heldout_error_bound <- function(prob, y01, threshold = 0.5, level = 0.95) {
  a <- 1 - level
  cp_up <- function(k, n, lev) if (n == 0) 1 else if (k < n) stats::qbeta(lev, k + 1, n - k) else 1
  n1 <- sum(y01 == 1); n0 <- sum(y01 == 0)
  k1 <- sum(prob < threshold & y01 == 1); k0 <- sum(prob >= threshold & y01 == 0)
  list(threshold = threshold, level = level, n_minority = n1, n_majority = n0,
       err_minority = k1 / n1, err_majority = k0 / n0, ber = (k1 / n1 + k0 / n0) / 2,
       ber_upper = (cp_up(k1, n1, 1 - a / 2) + cp_up(k0, n0, 1 - a / 2)) / 2,
       err = (k0 + k1) / (n0 + n1), err_upper = cp_up(k0 + k1, n0 + n1, level))
}

# Smallest information count sum_i psi_k(x_i)^2 with which a term can reach power `power` for a
# log odds effect log(odds_factor) at two-sided level alpha in the best case (w_i = 1/4, no other
# terms): se(beta_k) >= 2 / sqrt(sum psi_k^2), so the count must be >= 4 (z_{1-a/2} + z_power)^2 / delta^2.
min_eff_bound <- function(odds_factor, power = 0.5, alpha = 0.05) {
  4 * (stats::qnorm(1 - alpha / 2) + stats::qnorm(power))^2 / log(odds_factor)^2
}

# Fitted minority probability at given points (rows of Bc: the basis values there, no intercept)
# with a Wald interval on the logit scale, from a refit_terms() result. V: covariance of the
# estimable coefficients (model-based by default). Used at the ball centres: the probability that
# the whole model gives at the centre of each ball, a more readable summary than exp(beta_k),
# which is relative to the far-away baseline exp(b0).
centre_probability <- function(Bc, r, level = 0.95, V = r$full$vcov) {
  Xc <- cbind(1, as.matrix(Bc))[, r$keep_cols, drop = FALSE]
  eta <- drop(Xc %*% r$full$coef)
  se <- sqrt(pmax(rowSums((Xc %*% V) * Xc), 0))
  zq <- stats::qnorm(1 - (1 - level) / 2)
  data.frame(prob_centre = stats::plogis(eta), prob_centre_lo = stats::plogis(eta - zq * se),
             prob_centre_hi = stats::plogis(eta + zq * se))
}

cccd_split_inference <- function(x, y, ball_source = c("rwcccd", "pcccd"), basis = c("rbf", "hinge"),
                                 minority = NULL, frac_a = 0.5, seed = 1, level = 0.95,
                                 p_adjust = "holm", refit = c("firth", "ml"),
                                 test = c("lrt", "wald", "sandwich"), sandwich_type = c("HC0", "HC2", "HC3"),
                                 min_eff = 1, min_eff_a = NULL, eps_support = 0.05, ...) {
  # min_eff: terms with effective count below min_eff on B are not estimable (NA, no test).
  # min_eff_a: candidates with information count sum_A psi_k^2 below min_eff_a are not offered to
  #   the selection (uses the inputs of A only). min_eff_bound() gives the value for a target
  #   effect and power; 10 = odds factor 3.47 ("medium"), power 0.5, alpha 0.05.
  #   Default (NULL): 10 for P-CCCD balls, 0 for RW-CCCD balls (where it costs power, Section 5.5).
  ball_source <- match.arg(ball_source)
  if (is.null(min_eff_a)) min_eff_a <- if (ball_source == "pcccd") 10 else 0
  test <- match.arg(test)
  sandwich_type <- match.arg(sandwich_type)
  basis <- match.arg(basis)
  x <- as.matrix(x)
  y <- factor(y)
  if (is.null(minority)) minority <- minority_label(y)
  idx_a <- stratified_split(y, frac_a, seed)
  idx_b <- setdiff(seq_along(y), idx_a)

  fit_a <- cccd_basis_fit(x[idx_a, , drop = FALSE], y[idx_a], ball_source = ball_source,
                          basis = basis, minority = minority, min_eff = min_eff_a, ...)
  sel <- fit_a$selected
  if (length(sel) == 0) stop("No term selected on part A.")

  z_b <- standardize_apply(x[idx_b, , drop = FALSE], fit_a$standardization)
  B_b <- build_basis(z_b, fit_a$balls, basis)[, sel, drop = FALSE]
  info <- attr(build_basis(z_b[1, , drop = FALSE], fit_a$balls, basis), "info")[sel, ]
  y_b <- as_y01(y[idx_b], minority)
  firth <- match.arg(refit) == "firth"

  r <- refit_terms(B_b, y_b, firth = firth, min_eff = min_eff, sandwich_type = sandwich_type)
  est <- r$est; keep_cols <- r$keep_cols; full <- r$full
  beta <- r$beta; se <- r$se; se_sand <- r$se_sand
  p_wald <- r$p_wald; p_sand <- r$p_sand; p_lrt <- r$p_lrt
  zq <- stats::qnorm(1 - (1 - level) / 2)
  se_ci <- if (test == "sandwich") se_sand else se          # intervals follow the chosen test
  p_use <- switch(test, sandwich = p_sand, wald = p_wald, lrt = p_lrt)

  # Ball centres on the original scale
  st <- fit_a$standardization
  ctr <- sweep(sweep(fit_a$balls$centers[info$ball, , drop = FALSE], 2, st$scale, "*"), 2, st$center, "+")

  tab <- data.frame(
    term = info$term, ball = info$ball,
    ball_class = ifelse(info$class == minority, "minority", "majority"),
    kind = info$kind, radius_std = info$radius,
    ctr, check.names = FALSE,
    beta_A = fit_a$coef[-1],
    beta = beta, se = se, se_sandwich = se_sand,
    OR = exp(beta), OR_lo = exp(beta - zq * se_ci), OR_hi = exp(beta + zq * se_ci),
    p_wald = p_wald, p_sandwich = p_sand, p_lrt = p_lrt
  )
  # Probability of the minority class at each ball centre (all terms of the model, interval from
  # the covariance of the chosen test)
  Bc <- build_basis(fit_a$balls$centers[info$ball, , drop = FALSE], fit_a$balls, basis)[, sel, drop = FALSE]
  tab <- cbind(tab, centre_probability(Bc, r, level, V = if (test == "sandwich") r$V_sand else full$vcov))
  tab$p <- p_use
  tab$p_adj <- stats::p.adjust(p_use, method = p_adjust)
  rownames(tab) <- NULL

  coef_b <- rep(0, length(sel) + 1)
  coef_b[keep_cols] <- full$coef
  structure(list(table = tab, coef_b = coef_b, refit = if (firth) "firth" else "ml",
                 converged = full$converged, fit_a = fit_a, idx_a = idx_a, idx_b = idx_b,
                 minority = minority, basis = basis, ball_source = ball_source,
                 level = level, p_adjust = p_adjust, test = test, sandwich_type = sandwich_type,
                 n_aliased = length(sel) - length(est), min_eff = min_eff, min_eff_a = min_eff_a,
                 baseline_prob = stats::plogis(coef_b[1]),
                 support = support_summary(B_b[, est, drop = FALSE], eps_support, level),
                 # the classifier fitted on A (selection and coefficients) evaluated on B
                 heldout = heldout_error_bound(stats::plogis(drop(cbind(1, B_b) %*% fit_a$coef)), y_b,
                                               level = level)),
            class = "cccd_split_inference")
}

print.cccd_split_inference <- function(x, digits = 3, ...) {
  cat(sprintf("Split-sample inference | balls: %s | basis: %s | refit on B: %s | n_A = %d, n_B = %d\n",
              x$ball_source, x$basis, x$refit, length(x$idx_a), length(x$idx_b)))
  cat(sprintf("Terms selected on A: %d (not estimable on B: %d) | test: %s | %s-adjusted p < 0.05 on B: %d\n",
              nrow(x$table), x$n_aliased, x$test, x$p_adjust, sum(x$table$p_adj < 0.05, na.rm = TRUE)))
  cat(sprintf("Minority probability far from all balls (baseline): %.3g | prob_centre: at each ball centre\n",
              x$baseline_prob))
  s <- x$support
  cat(sprintf("Support (max psi >= %g): %d of %d part-B points outside; P(outside) <= %.3g (%g%% upper bound)\n",
              s$eps, s$n_outside, s$n, s$upper, 100 * s$level))
  h <- x$heldout
  cat(sprintf("Classifier fitted on A, evaluated on B: balanced error %.3f (upper %g%% bound %.3f) | error %.3f (bound %.3f)\n",
              h$ber, 100 * h$level, h$ber_upper, h$err, h$err_upper))
  show <- x$table[, c("term", "ball_class", "radius_std", "beta", "OR", "prob_centre", "prob_centre_lo",
                      "prob_centre_hi", "p_adj")]
  num <- vapply(show, is.numeric, logical(1))
  show[num] <- lapply(show[num], signif, digits)
  print(show[order(-abs(show$beta)), ], row.names = FALSE)
  invisible(x)
}

# Predicted P(minority) of the part-B refit. With eps, the attribute "in_support" flags the points
# where some selected ball has psi >= eps (outside, the prediction is about plogis(intercept)).
predict.cccd_split_inference <- function(object, newdata, eps = NULL, ...) {
  z <- standardize_apply(newdata, object$fit_a$standardization)
  B <- build_basis(z, object$fit_a$balls, object$basis)[, object$fit_a$selected, drop = FALSE]
  out <- stats::plogis(drop(cbind(1, B) %*% object$coef_b))
  if (!is.null(eps)) attr(out, "in_support") <- if (ncol(B)) apply(B, 1, max) >= eps else rep(FALSE, nrow(B))
  out
}

# 2-D figure: selected balls coloured by the part-B odds ratio exp(beta) (log scale), solid when
# the adjusted p-value (of the chosen test) is below alpha; black line = p = 0.5 of the part-B refit.
# Outer-hinge terms act outside their ball, so they are not drawn by default (kinds).
# colour_by = "prob": fitted minority probability at the ball centre (default); "or": exp(beta).
plot_split_inference <- function(inf, x, y, alpha = 0.05, grid_n = 200, title = NULL, or_limit = NULL,
                                 kinds = c("rbf", "inner"), colour_by = c("prob", "or"),
                                 status_levels = NULL) {
  colour_by <- match.arg(colour_by)
  tab <- inf$table[inf$table$kind %in% kinds, , drop = FALSE]
  st <- inf$fit_a$standardization
  th <- seq(0, 2 * pi, length.out = 80)
  status <- function(p) factor(ifelse(is.na(p), "not estimable on B",
                                      ifelse(p < alpha, "significant", "not significant")),
                               levels = c("significant", "not significant", "not estimable on B"))
  circ <- do.call(rbind, lapply(seq_len(nrow(tab)), function(i) {
    k <- tab$ball[i]
    c0 <- inf$fit_a$balls$centers[k, 1:2] * st$scale[1:2] + st$center[1:2]
    r <- tab$radius_std[i]
    data.frame(id = i, v1 = c0[1] + r * st$scale[1] * cos(th), v2 = c0[2] + r * st$scale[2] * sin(th),
               val = if (colour_by == "prob") tab$prob_centre[i] else log2(tab$OR[i]),
               signif = status(tab$p_adj[i]),
               ball_class = tab$ball_class[i])
  }))
  ctr <- data.frame(v1 = tab[[colnames(x)[1]]], v2 = tab[[colnames(x)[2]]],
                    val = if (colour_by == "prob") tab$prob_centre else log2(tab$OR),
                    signif = status(tab$p_adj))
  g <- make_grid(x, grid_n)
  surf <- data.frame(v1 = g[[1]], v2 = g[[2]], prob = predict(inf, as.matrix(g)))
  pts <- data.frame(v1 = x[inf$idx_b, 1], v2 = x[inf$idx_b, 2],
                    cls = factor(ifelse(as.character(y[inf$idx_b]) == inf$minority, "minority", "majority"),
                                 levels = c("majority", "minority")))
  if (colour_by == "or") {
    lim <- if (is.null(or_limit)) max(abs(circ$val), na.rm = TRUE) else log2(or_limit)
    circ$val <- pmax(pmin(circ$val, lim), -lim)
    ctr$val <- pmax(pmin(ctr$val, lim), -lim)
    brk <- log2(10^pretty(c(-lim, lim) * log10(2), 4))   # powers of ten on the odds-ratio scale
    brk <- brk[abs(brk) <= lim + 1e-8]
    col_scale <- ggplot2::scale_colour_gradient2(
      low = "#2166ac", mid = "grey85", high = "#b2182b", midpoint = 0, limits = c(-lim, lim),
      breaks = brk, na.value = "grey55", labels = function(b) sprintf("%g", signif(2^b, 2)),
      name = "Odds ratio at\nball centre")
  } else {
    col_scale <- ggplot2::scale_colour_gradient2(
      low = "#2166ac", mid = "grey85", high = "#b2182b", midpoint = 0.5, limits = c(0, 1),
      breaks = seq(0, 1, 0.25), na.value = "grey55", name = "Minority probability\nat ball centre")
  }

  ggplot2::ggplot() +
    ggplot2::geom_point(data = pts[pts$cls == "majority", ], ggplot2::aes(v1, v2, shape = cls),
                        colour = "grey70", size = 0.8) +
    ggplot2::geom_point(data = pts[pts$cls == "minority", ], ggplot2::aes(v1, v2, shape = cls),
                        colour = "grey15", size = 1.1) +
    ggplot2::scale_shape_manual(values = c(majority = 1, minority = 17), name = "Class (part B)") +
    ggplot2::geom_path(data = circ, ggplot2::aes(v1, v2, group = id, colour = val, linetype = signif),
                       linewidth = 0.8) +
    ggplot2::geom_point(data = ctr, ggplot2::aes(v1, v2, colour = val), size = 1.6) +
    ggplot2::geom_contour(data = surf, ggplot2::aes(v1, v2, z = prob), breaks = 0.5,
                          colour = "black", linewidth = 0.7) +
    col_scale +
    ggplot2::scale_linetype_manual(values = c(significant = "solid", "not significant" = "22",
                                              "not estimable on B" = "13"),
                                   limits = if (is.null(status_levels)) levels(circ$signif)[
                                     levels(circ$signif) %in% circ$signif] else status_levels,
                                   name = sprintf("%s-adj. LRT p < %.2f", tools::toTitleCase(inf$p_adjust), alpha)) +
    ggplot2::coord_fixed(ratio = 1, xlim = range(surf$v1), ylim = range(surf$v2), expand = FALSE) +
    ggplot2::labs(x = colnames(x)[1], y = colnames(x)[2], title = title) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(legend.position = "right")
}

# Side-by-side panels of plot_split_inference() (e.g. P-CCCD vs RW-CCCD balls on the same data and
# split), with a common colour scale and one shared legend. Panel titles count the balls.
plot_split_inference_panels <- function(infs, labels, x, y, alpha = 0.05, or_limit = 1e4, ...) {
  all_p <- unlist(lapply(infs, function(inf) inf$table$p_adj))
  lev <- c(if (any(all_p < alpha, na.rm = TRUE)) "significant",
           if (any(all_p >= alpha, na.rm = TRUE)) "not significant",
           if (anyNA(all_p)) "not estimable on B")
  ps <- Map(function(inf, lab) {
    tb <- inf$table
    plot_split_inference(inf, x, y, alpha = alpha, or_limit = or_limit, status_levels = lev, ...,
                         title = sprintf("%s: %d selected, %d not estimable on B, %d significant", lab,
                                         nrow(tb), sum(is.na(tb$p_adj)), sum(tb$p_adj < alpha, na.rm = TRUE))) +
      ggplot2::theme(plot.title = ggplot2::element_text(size = 10))
  }, infs, labels)
  # patchwork merges only identical legends, and a panel without some line type draws empty keys,
  # so the line-type legend is kept only on the panel with the most statuses.
  n_status <- vapply(infs, function(inf) { p <- inf$table$p_adj
    any(p < alpha, na.rm = TRUE) + any(p >= alpha, na.rm = TRUE) + anyNA(p) }, numeric(1))
  keep <- which.max(n_status)
  for (i in seq_along(ps)[-keep]) ps[[i]] <- ps[[i]] + ggplot2::guides(linetype = "none")
  patchwork::wrap_plots(ps, nrow = 1) + patchwork::plot_layout(guides = "collect") &
    ggplot2::theme(legend.position = "right")
}
