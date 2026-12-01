# Competitor: RW-CCCD classifier (random walk class cover catch digraph; rcccd package).
# Manukyan & Ceyhan (2016), JMLR 17(189); DeVinney et al. random walk CCCD.
# Fitted on standardized data with rcccd defaults; probabilities from predict(type = "prob").

fit_rwcccd <- function(x, y, minority, ...) {
  d <- check_xy(x, y, minority)
  st <- standardize_fit(d$x)
  fit <- rcccd::rwcccd_classifier(x = standardize_apply(d$x, st), y = d$y, ...)
  new_competitor("rwcccd", fit = fit, standardization = st,
                 minority = minority, levels = levels(d$y))
}

predict.rwcccd_fit <- function(object, newdata, ...) {
  p <- predict(object$fit, standardize_apply(newdata, object$standardization), type = "prob")
  unname(p[, object$minority])
}
