# Competitor: POLYCLASS (polspline package).
# Kooperberg, Bose & Stone (1997), JASA 92(437), 117-127. Linear splines and their tensor
# products in a logistic model; terms are added by Rao (score) statistics and removed by Wald
# statistics, and the final size is chosen by an information criterion with penalty log(n)
# per parameter (BIC-type; the package default). polspline defaults otherwise.

fit_polyclass <- function(x, y, minority, ...) {
  d <- check_xy(x, y, minority)
  fit <- polspline::polyclass(data = d$y01, cov = d$x, silent = TRUE, ...)
  new_competitor("polyclass", fit = fit, minority = minority, levels = levels(d$y))
}

predict.polyclass_fit <- function(object, newdata, ...) {
  pr <- polspline::ppolyclass(cov = as.matrix(newdata), fit = object$fit)
  as.numeric(pr[, 2])   # columns are the classes 0 and 1
}
