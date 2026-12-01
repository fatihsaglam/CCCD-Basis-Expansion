# Competitor: P-CCCD classifier (pure and proper class cover catch digraph; rcccd package).
# Priebe, Marchette, DeVinney & Socolinsky (2003), J. Classification 20(1), 3-23.
# Fitted on standardized data, like the balls of the proposed method; probabilities from
# rcccd's predict(type = "prob").

fit_pcccd <- function(x, y, minority, proportion = 1) {
  d <- check_xy(x, y, minority)
  st <- standardize_fit(d$x)
  fit <- rcccd::pcccd_classifier(x = standardize_apply(d$x, st), y = d$y, proportion = proportion)
  new_competitor("pcccd", fit = fit, standardization = st,
                 minority = minority, levels = levels(d$y))
}

predict.pcccd_fit <- function(object, newdata, ...) {
  p <- predict(object$fit, standardize_apply(newdata, object$standardization), type = "prob")
  unname(p[, object$minority])
}
