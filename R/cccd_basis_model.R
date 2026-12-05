# CCCD basis expansion model: CCCD balls -> basis dictionary -> MARS-type selection -> logistic fit.

# x: numeric matrix, y: factor (two classes). The minority class is coded 1.
# ball_source: "rwcccd" or "pcccd"; basis: "rbf" or "hinge".
cccd_basis_fit <- function(x, y, ball_source = c("rwcccd", "pcccd"), basis = c("rbf", "hinge"),
                           minority = NULL, max_terms = 40, d = 3, lambda = 1e-6,
                           cccd_args = list(), balls = NULL,
                           class_weight = c("none", "balanced"), min_eff = 0) {
  # min_eff: candidates whose information count sum_i psi_k(x_i)^2 on these data is below min_eff
  # are not offered to the selection. 0 (default, benchmark) = no restriction. Used by the inference
  # procedure on part A (uses x only): since se(beta_k) >= 2 / sqrt(sum psi_k^2) (manuscript
  # Section 5.2), a term below the bound cannot reach the target power even in the best case.
  class_weight <- match.arg(class_weight)
  ball_source <- match.arg(ball_source)
  basis <- match.arg(basis)
  y <- factor(y)
  if (nlevels(y) != 2) stop("Two-class response required.")
  if (is.null(minority)) minority <- names(which.min(table(y)))
  if (!minority %in% levels(y))
    stop(sprintf("Minority label '%s' not found in y (levels: %s).", minority,
                 paste(levels(y), collapse = ", ")))
  y01 <- as.integer(as.character(y) == minority)

  st <- standardize_fit(x)
  z <- standardize_apply(x, st)
  # Pre-computed balls (on z standardized as above) can be passed to reuse one CCCD fit.
  if (is.null(balls)) balls <- get_cccd_balls(z, y, ball_source, cccd_args)
  if (!is.null(balls$source)) ball_source <- balls$source
  if (length(balls$radii) == 0)
    warning("No cover ball with positive radius: intercept-only model.", call. = FALSE)

  B <- build_basis(z, balls, basis)
  wt <- class_weights(y01, class_weight)
  excl <- if (min_eff > 0) colSums(B^2) < min_eff else NULL
  fwd <- forward_select(B, y01, max_terms = max_terms, lambda = lambda, wt = wt, exclude = excl)
  bwd <- backward_prune(B, y01, fwd$selected, d = d, lambda = lambda, wt = wt)

  model <- structure(list(
    ball_source = ball_source, basis = basis, minority = minority, levels = levels(y),
    standardization = st, balls = balls[c("centers", "radii", "class", "source")],
    n_candidates = ncol(B), forward_path = fwd$path, backward_path = bwd$path,
    backward_subsets = bwd$subsets,
    n_excluded = sum(excl), settings = list(max_terms = max_terms, d = d, lambda = lambda,
                                            class_weight = class_weight, min_eff = min_eff)
  ), class = "cccd_basis")
  finalize_model(model, B, y01, bwd$selected, wt)
}

# Final logistic fit on the chosen subset and the term table.
finalize_model <- function(model, B, y01, sel, wt = NULL) {
  final <- fit_logistic_ridge(cbind(1, B[, sel, drop = FALSE]), y01, model$settings$lambda, wt = wt)
  info <- attr(B, "info")
  terms <- data.frame(term = "(Intercept)", ball = NA_integer_, class = NA_character_,
                      kind = "intercept", radius = NA_real_, coef = final$coef[1])
  if (length(sel) > 0) terms <- rbind(terms, cbind(info[sel, ], coef = final$coef[-1]))
  rownames(terms) <- NULL
  model$selected <- sel
  model$coef <- final$coef
  model$terms <- terms
  model$deviance <- final$deviance
  model$converged <- final$converged
  model
}

# Re-choose the model size with another GCV cost d. The forward and backward paths do not
# depend on d, so only the GCV choice and the final fit are redone (no new selection).
cccd_basis_reselect <- function(model, x, y, d) {
  y01 <- as.integer(as.character(y) == model$minority)
  z <- standardize_apply(x, model$standardization)
  B <- build_basis(z, model$balls, model$basis)
  bp <- model$backward_path
  bp$gcv <- gcv_criterion(bp$deviance, nrow(z), bp$M, d)
  best <- which.min(bp$gcv)
  model$backward_path <- bp
  model$settings$d <- d
  cw <- if (is.null(model$settings$class_weight)) "none" else model$settings$class_weight
  finalize_model(model, B, y01, model$backward_subsets[[best]], class_weights(y01, cw))
}

# Health checks for a fitted model: IRLS convergence, monotone forward deviance,
# size of the largest coefficient and the sign of the intercept. far_field_p is the prediction
# far from the data when every selected basis vanishes there (RBF, inner hinge; not outer hinge).
selection_diagnostics <- function(model) {
  fd <- model$forward_path$deviance
  data.frame(
    converged         = model$converged,
    forward_monotone  = all(diff(fd) <= 1e-6 * abs(fd[-1])),
    forward_terms     = length(fd) - 1,
    selected          = length(model$selected),
    deviance          = round(model$deviance, 2),
    max_abs_coef      = round(max(abs(model$coef[-1]), 0), 2),
    intercept         = round(model$coef[1], 3),
    far_field_p       = round(stats::plogis(model$coef[1]), 4)
  )
}

predict.cccd_basis <- function(object, newdata, type = c("prob", "class"), ...) {
  type <- match.arg(type)
  z <- standardize_apply(newdata, object$standardization)
  B <- build_basis(z, object$balls, object$basis)
  X <- cbind(1, B[, object$selected, drop = FALSE])
  p <- stats::plogis(drop(X %*% object$coef))
  if (type == "prob") return(p)
  other <- setdiff(object$levels, object$minority)
  factor(ifelse(p >= 0.5, object$minority, other), levels = object$levels)
}

print.cccd_basis <- function(x, ...) {
  nb <- table(x$balls$class)
  cat(sprintf("CCCD basis expansion | balls: %s | basis: %s\n", x$ball_source, x$basis))
  cat("Balls per class:", paste(names(nb), nb, sep = "=", collapse = ", "), "\n")
  cat(sprintf("Candidates: %d | forward terms: %d | selected after GCV: %d\n",
              x$n_candidates, nrow(x$forward_path) - 1, length(x$selected)))
  cat(sprintf("Deviance: %.2f | converged: %s | max |coef|: %.2f\n",
              x$deviance, x$converged, max(abs(x$coef[-1]), 0)))
  invisible(x)
}

# Selected terms with coefficients, sorted by |coef|.
terms_table <- function(object) {
  tt <- object$terms
  tt[order(tt$kind == "intercept", abs(tt$coef), decreasing = TRUE), ]
}
