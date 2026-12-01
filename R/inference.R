# Split-sample inference for the CCCD basis expansion model.
#
# Part A (stratified, fraction frac_a): standardization, CCCD balls and MARS-type selection.
# Part B: the selected bases, built with part-A balls and standardization, are refitted by a
# logistic regression (Firth's bias-reduced estimator by default, ordinary ML with refit = "ml").
# Wald confidence intervals and (penalized) likelihood-ratio tests on part B are valid conditional
# on the model selected in part A, because part B played no role in it.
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
logit_fit <- function(X, y, firth = TRUE, maxit = 500, tol = 1e-6) {
  X <- as.matrix(X)
  p <- ncol(X)
  pl <- function(b) {
    eta <- drop(X %*% b)
    ll <- sum(y * eta - log1p(exp(-abs(eta))) - pmax(eta, 0))
    if (!firth) return(ll)
    mu <- stats::plogis(eta)
    I <- crossprod(X, X * (mu * (1 - mu)))
    ld <- determinant(I, logarithm = TRUE)
    ll + 0.5 * as.numeric(ld$modulus)
  }
  beta <- c(stats::qlogis(min(max(mean(y), 1e-3), 1 - 1e-3)), rep(0, p - 1))
  cur <- pl(beta)
  converged <- FALSE
  for (it in seq_len(maxit)) {
    mu <- stats::plogis(drop(X %*% beta))
    w <- pmax(mu * (1 - mu), 1e-12)
    I <- crossprod(X, X * w)
    Iinv <- tryCatch(solve(I), error = function(e) MASS_ginv(I))
    U <- y - mu
    if (firth) U <- U + rowSums((X %*% Iinv) * X) * w * (0.5 - mu)
    score <- drop(crossprod(X, U))
    step <- drop(Iinv %*% score)
    decrement <- sum(score * step)              # Newton decrement: predicted gain x 2
    if (decrement < tol) { converged <- TRUE; break }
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

cccd_split_inference <- function(x, y, ball_source = c("rwcccd", "pcccd"), basis = c("rbf", "hinge"),
                                 minority = NULL, frac_a = 0.5, seed = 1, level = 0.95,
                                 p_adjust = "holm", refit = c("firth", "ml"), ...) {
  ball_source <- match.arg(ball_source)
  basis <- match.arg(basis)
  x <- as.matrix(x)
  y <- factor(y)
  if (is.null(minority)) minority <- minority_label(y)
  idx_a <- stratified_split(y, frac_a, seed)
  idx_b <- setdiff(seq_along(y), idx_a)

  fit_a <- cccd_basis_fit(x[idx_a, , drop = FALSE], y[idx_a], ball_source = ball_source,
                          basis = basis, minority = minority, ...)
  sel <- fit_a$selected
  if (length(sel) == 0) stop("No term selected on part A.")

  z_b <- standardize_apply(x[idx_b, , drop = FALSE], fit_a$standardization)
  B_b <- build_basis(z_b, fit_a$balls, basis)[, sel, drop = FALSE]
  info <- attr(build_basis(z_b[1, , drop = FALSE], fit_a$balls, basis), "info")[sel, ]
  y_b <- as_y01(y[idx_b], minority)
  firth <- match.arg(refit) == "firth"

  # Terms that are exactly collinear on part B cannot be estimated there: reported as NA.
  Xb <- cbind(1, B_b)
  q <- qr(Xb)
  keep_cols <- sort(q$pivot[seq_len(q$rank)])
  if (!1 %in% keep_cols) keep_cols <- sort(c(1, keep_cols[-length(keep_cols)]))
  est <- keep_cols[-1] - 1                       # estimable terms (indices into sel)
  full <- logit_fit(Xb[, keep_cols, drop = FALSE], y_b, firth = firth)

  # (Penalized) likelihood-ratio test for each estimable term: refit without it.
  lr <- vapply(seq_along(est), function(j) {
    red <- logit_fit(Xb[, keep_cols[-(j + 1)], drop = FALSE], y_b, firth = firth)
    max(2 * (full$loglik - red$loglik), 0)
  }, numeric(1))

  zq <- stats::qnorm(1 - (1 - level) / 2)
  beta <- se <- p_wald <- p_lrt <- rep(NA_real_, length(sel))
  beta[est] <- full$coef[-1]
  se[est] <- sqrt(pmax(diag(full$vcov)[-1], 0))
  p_wald[est] <- 2 * stats::pnorm(-abs(beta[est] / se[est]))
  p_lrt[est] <- stats::pchisq(lr, df = 1, lower.tail = FALSE)

  # Ball centres on the original scale
  st <- fit_a$standardization
  ctr <- sweep(sweep(fit_a$balls$centers[info$ball, , drop = FALSE], 2, st$scale, "*"), 2, st$center, "+")

  tab <- data.frame(
    term = info$term, ball = info$ball,
    ball_class = ifelse(info$class == minority, "minority", "majority"),
    kind = info$kind, radius_std = info$radius,
    ctr, check.names = FALSE,
    beta_A = fit_a$coef[-1],
    beta = beta, se = se,
    OR = exp(beta), OR_lo = exp(beta - zq * se), OR_hi = exp(beta + zq * se),
    p_wald = p_wald, p_lrt = p_lrt
  )
  tab$p_lrt_adj <- stats::p.adjust(tab$p_lrt, method = p_adjust)
  rownames(tab) <- NULL

  coef_b <- rep(0, length(sel) + 1)
  coef_b[keep_cols] <- full$coef
  structure(list(table = tab, coef_b = coef_b, refit = if (firth) "firth" else "ml",
                 converged = full$converged, fit_a = fit_a, idx_a = idx_a, idx_b = idx_b,
                 minority = minority, basis = basis, ball_source = ball_source,
                 level = level, p_adjust = p_adjust, n_aliased = length(sel) - length(est)),
            class = "cccd_split_inference")
}

print.cccd_split_inference <- function(x, digits = 3, ...) {
  cat(sprintf("Split-sample inference | balls: %s | basis: %s | refit on B: %s | n_A = %d, n_B = %d\n",
              x$ball_source, x$basis, x$refit, length(x$idx_a), length(x$idx_b)))
  cat(sprintf("Terms selected on A: %d (not estimable on B: %d) | %s-adjusted LRT p < 0.05 on B: %d\n",
              nrow(x$table), x$n_aliased, x$p_adjust, sum(x$table$p_lrt_adj < 0.05, na.rm = TRUE)))
  show <- x$table[, c("term", "ball_class", "radius_std", "beta_A", "beta", "OR", "OR_lo", "OR_hi", "p_lrt_adj")]
  num <- vapply(show, is.numeric, logical(1))
  show[num] <- lapply(show[num], signif, digits)
  print(show[order(-abs(show$beta)), ], row.names = FALSE)
  invisible(x)
}

# Predicted P(minority) of the part-B refit.
predict.cccd_split_inference <- function(object, newdata, ...) {
  z <- standardize_apply(newdata, object$fit_a$standardization)
  B <- build_basis(z, object$fit_a$balls, object$basis)[, object$fit_a$selected, drop = FALSE]
  stats::plogis(drop(cbind(1, B) %*% object$coef_b))
}

# 2-D figure: selected balls coloured by the part-B odds ratio exp(beta) (log scale), solid when
# the adjusted LRT p-value is below alpha; black line = p = 0.5 of the part-B refit.
# Outer-hinge terms act outside their ball, so they are not drawn by default (kinds).
plot_split_inference <- function(inf, x, y, alpha = 0.05, grid_n = 200, title = NULL, or_limit = NULL,
                                 kinds = c("rbf", "inner")) {
  tab <- inf$table[inf$table$kind %in% kinds, , drop = FALSE]
  st <- inf$fit_a$standardization
  th <- seq(0, 2 * pi, length.out = 80)
  circ <- do.call(rbind, lapply(seq_len(nrow(tab)), function(i) {
    k <- tab$ball[i]
    c0 <- inf$fit_a$balls$centers[k, 1:2] * st$scale[1:2] + st$center[1:2]
    r <- tab$radius_std[i]
    data.frame(id = i, v1 = c0[1] + r * st$scale[1] * cos(th), v2 = c0[2] + r * st$scale[2] * sin(th),
               log2OR = log2(tab$OR[i]),
               signif = ifelse(tab$p_lrt_adj[i] < alpha, "significant", "not significant"),
               ball_class = tab$ball_class[i])
  }))
  ctr <- data.frame(v1 = tab[[colnames(x)[1]]], v2 = tab[[colnames(x)[2]]], log2OR = log2(tab$OR),
                    signif = ifelse(tab$p_lrt_adj < alpha, "significant", "not significant"))
  g <- make_grid(x, grid_n)
  surf <- data.frame(v1 = g[[1]], v2 = g[[2]], prob = predict(inf, as.matrix(g)))
  pts <- data.frame(v1 = x[inf$idx_b, 1], v2 = x[inf$idx_b, 2],
                    cls = factor(ifelse(as.character(y[inf$idx_b]) == inf$minority, "minority", "majority"),
                                 levels = c("majority", "minority")))
  lim <- if (is.null(or_limit)) max(abs(circ$log2OR)) else log2(or_limit)
  circ$log2OR <- pmax(pmin(circ$log2OR, lim), -lim)
  ctr$log2OR <- pmax(pmin(ctr$log2OR, lim), -lim)
  brk <- pretty(c(-lim, lim), 5)

  ggplot2::ggplot() +
    ggplot2::geom_point(data = pts[pts$cls == "majority", ], ggplot2::aes(v1, v2, shape = cls),
                        colour = "grey70", size = 0.8) +
    ggplot2::geom_point(data = pts[pts$cls == "minority", ], ggplot2::aes(v1, v2, shape = cls),
                        colour = "grey15", size = 1.1) +
    ggplot2::scale_shape_manual(values = c(majority = 1, minority = 17), name = "Class (part B)") +
    ggplot2::geom_path(data = circ, ggplot2::aes(v1, v2, group = id, colour = log2OR, linetype = signif),
                       linewidth = 0.8) +
    ggplot2::geom_point(data = ctr, ggplot2::aes(v1, v2, colour = log2OR), size = 1.6) +
    ggplot2::geom_contour(data = surf, ggplot2::aes(v1, v2, z = prob), breaks = 0.5,
                          colour = "black", linewidth = 0.7) +
    ggplot2::scale_colour_gradient2(low = "#2166ac", mid = "grey85", high = "#b2182b", midpoint = 0,
                                    limits = c(-lim, lim), breaks = brk,
                                    labels = function(b) format(signif(2^b, 2), trim = TRUE),
                                    name = "Odds ratio at\nball centre") +
    ggplot2::scale_linetype_manual(values = c(significant = "solid", "not significant" = "22"),
                                   name = sprintf("%s-adj. LRT p < %.2f", tools::toTitleCase(inf$p_adjust), alpha)) +
    ggplot2::coord_cartesian(xlim = range(surf$v1), ylim = range(surf$v2), expand = FALSE) +
    ggplot2::labs(x = colnames(x)[1], y = colnames(x)[2], title = title) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(legend.position = "right")
}
