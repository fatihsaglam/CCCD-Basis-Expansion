# Competitor: POLYCLASS (polspline package).
# Kooperberg, Bose & Stone (1997), JASA 92(437), 117-127. Linear splines and their tensor
# products in a logistic model; terms are added by Rao (score) statistics and removed by Wald
# statistics, and the final size is chosen by an information criterion with penalty log(n)
# per parameter (BIC-type; the package default). polspline defaults otherwise.

# polyclass() can fail internally when a covariate is constant in the training data (it then
# errors while reducing the model size). Only in that case the fit is repeated without the
# constant columns, so all fits that succeed directly are unchanged.
fit_polyclass <- function(x, y, minority, ...) {
  d <- check_xy(x, y, minority)
  X <- as.matrix(d$x)
  keep <- seq_len(ncol(X))
  fit <- tryCatch(polspline::polyclass(data = d$y01, cov = X, silent = TRUE, ...),
                  error = function(e) NULL)
  if (is.null(fit)) {
    keep <- which(apply(X, 2, function(v) length(unique(v)) > 1))
    if (!length(keep)) stop("POLYCLASS: all covariates are constant.")
    fit <- polspline::polyclass(data = d$y01, cov = X[, keep, drop = FALSE], silent = TRUE, ...)
  }
  new_competitor("polyclass", fit = fit, keep = keep, minority = minority, levels = levels(d$y))
}

predict.polyclass_fit <- function(object, newdata, ...) {
  X <- as.matrix(newdata)
  keep <- if (is.null(object$keep)) seq_len(ncol(X)) else object$keep
  pr <- polspline::ppolyclass(cov = X[, keep, drop = FALSE], fit = object$fit)
  as.numeric(pr[, 2])   # columns are the classes 0 and 1
}
